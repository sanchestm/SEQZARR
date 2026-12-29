"""Paired FASTQ in, paired FASTQ or BAM out. Read names carry the true position of both mates."""
import gzip
import json
import os

import numpy as np
import pysam
import pytest
import xarray as xr

import seqzarr

LENGTH, PAIRS, SAMPLES = 100, 400, ("a", "b", "c")
FLIP = str.maketrans("ACGTN", "TGCAN")


def reverse(s):
    return s.translate(FLIP)[::-1]


def simulate(rng, genome, where, pairs):
    """[(name, (seq, qual) of mate 1, (seq, qual) of mate 2)], with a few sequencing errors, Ns and foreign pairs."""
    out = []
    for i in range(pairs):
        contig = where[i % len(where)]
        text = genome[contig]
        size = int(rng.integers(LENGTH + 20, 400))
        p = int(rng.integers(50, len(text) - size - 100))
        left, right = text[p:p + LENGTH], reverse(text[p + size - LENGTH:p + size])
        first_is_left = rng.random() < 0.5
        at = (p, p + size - LENGTH)
        if i % 50 == 49:  # not from this genome
            left, right = ("".join(rng.choice(list("ACGT"), LENGTH)) for _ in range(2))
            contig, at = "none", (0, 0)
        mates = []
        for s in (left, right) if first_is_left else (right, left):
            s, q = list(s), rng.choice([25, 37], LENGTH, p=[0.1, 0.9])
            for k in rng.integers(0, LENGTH, int(rng.integers(0, 3))):
                s[k], q[k] = str(rng.choice(list("ACGT"))), 11
            if i % 20 == 3:
                s[5], q[5] = "N", 2
            mates.append(("".join(s), "".join(chr(33 + x) for x in q)))
        at = at if first_is_left else at[::-1]
        out.append((f"RUN:1:FC:1:{1101 + i % 5}:{i + 1000}:{contig}_{at[0]}_{at[1]}", *mates))
    return out


def write(path, pairs, mate, comment=""):
    text = "".join(f"@{p[0]}{comment}\n{p[mate][0]}\n+\n{p[mate][1]}\n" for p in pairs)
    path.write_bytes(gzip.compress(text.encode()) if path.suffix == ".gz" else text.encode())


def read(path):
    lines = path.read_text().splitlines()
    assert len(lines) % 4 == 0 and set(lines[2::4]) <= {"+"}
    return [(n[1:], s, q) for n, s, q in zip(lines[::4], lines[1::4], lines[3::4])]


def pairs_of(r1, r2):
    a, b = read(r1), read(r2)
    assert [x[0] for x in a] == [x[0] for x in b]  # mates stay on the same line of both files
    return [(x[0], x[1:], y[1:]) for x, y in zip(a, b)]


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    d = tmp_path_factory.mktemp("fastq")
    rng = np.random.default_rng(11)
    genome = {"chr1": "".join(rng.choice(list("ACGT"), 60_000)), "chr2": "".join(rng.choice(list("ACGT"), 30_000))}
    fasta = d / "ref.fa"
    fasta.write_text("".join(f">{n}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for n, s in genome.items()))
    pairs = {s: simulate(rng, genome, ["chr1", "chr2"], PAIRS) for s in SAMPLES}
    files = {}
    for s, p in pairs.items():
        files[s] = (d / f"{s}_1.fq", d / f"{s}_2.fq")
        for mate in (1, 2):
            write(files[s][mate - 1], p, mate)
    return {"fasta": fasta, "pairs": pairs, "files": files}


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_exact_store_returns_every_pair(data, tmp_path, profile):
    store = tmp_path / "x.zarr"
    seqzarr.ingest(store, data["fasta"], data["files"], mode="exact", profile=profile)
    seqzarr.check(store)
    for s in SAMPLES:
        seqzarr.to_fastq(store, s, tmp_path / "1.fq", tmp_path / "2.fq")
        assert sorted(pairs_of(tmp_path / "1.fq", tmp_path / "2.fq")) == sorted(data["pairs"][s])


def test_lossless_store_loses_only_names(data, tmp_path):
    store = tmp_path / "x.zarr"
    seqzarr.ingest(store, data["fasta"], data["files"], mode="lossless")
    seqzarr.to_fastq(store, "b", tmp_path / "1.fq", tmp_path / "2.fq")
    got = pairs_of(tmp_path / "1.fq", tmp_path / "2.fq")
    assert sorted(p[1:] for p in got) == sorted(p[1:] for p in data["pairs"]["b"])
    assert len({p[0] for p in got}) == PAIRS


def test_default_store_keeps_every_pair(data, tmp_path):
    store = tmp_path / "x.zarr"
    seqzarr.ingest(store, data["fasta"], data["files"])
    seqzarr.to_fastq(store, "a", tmp_path / "1.fq", tmp_path / "2.fq")
    got = pairs_of(tmp_path / "1.fq", tmp_path / "2.fq")
    assert len(got) == PAIRS and all(len(s) == len(q) == LENGTH for p in got for s, q in p[1:])


def check_places(bam, contigs, pairs):
    """Every read is where its name says; pairs from elsewhere have no position."""
    with pysam.AlignmentFile(str(bam)) as f:
        assert list(f.references) == contigs
        reads = list(f)
    assert len(reads) == 2 * pairs
    for r in reads:
        contig, one, two = r.query_name.split(":")[-1].split("_")
        if contig == "none":
            assert r.is_unmapped
            continue
        me, mate = (int(one), int(two)) if r.is_read1 else (int(two), int(one))
        assert (r.reference_name, r.reference_start, r.next_reference_start) == (contig, me, mate)
        assert r.is_proper_pair and r.is_reverse == (me > mate) and r.mapping_quality == 60
    placed = [(r.reference_id, r.reference_start) for r in reads if not r.is_unmapped]
    assert placed == sorted(placed)


def test_reads_are_placed_where_they_came_from(data, tmp_path):
    seqzarr.ingest(tmp_path / "x.zarr", data["fasta"], data["files"], mode="exact")
    seqzarr.export(tmp_path / "x.zarr", tmp_path / "all")
    for s in SAMPLES:
        check_places(tmp_path / "all" / f"{s}.bam", ["chr1", "chr2"], PAIRS)


def test_gzip_and_name_suffixes(data, tmp_path):
    pairs, files = data["pairs"]["a"], (tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz")
    write(files[0], pairs, 1, "/1")
    write(files[1], pairs, 2, "/2")
    seqzarr.ingest(tmp_path / "x.zarr", data["fasta"], {"a": files}, mode="exact")
    seqzarr.to_fastq(tmp_path / "x.zarr", "a", tmp_path / "1.fq", tmp_path / "2.fq")
    assert sorted(pairs_of(tmp_path / "1.fq", tmp_path / "2.fq")) == sorted(pairs)


def test_sorting_on_disk_changes_nothing(data, tmp_path):
    """Samples that do not fit in the sorting memory give the same store, and nothing stays behind."""
    rng, text = np.random.default_rng(3), data["fasta"].read_text().split(">chr2\n")[0].split("\n", 1)[1].replace("\n", "")
    pairs = simulate(rng, {"chr1": text}, ["chr1"], 5000)
    pairs = [(p[0], *pairs[i // 3 * 3][1:]) for i, p in enumerate(pairs)]  # equal positions, whose order must not change either
    files = {s: (tmp_path / f"{s}_1.fq", tmp_path / f"{s}_2.fq.gz") for s in "ab"}
    for r1, r2 in files.values():
        write(r1, pairs, 1)
        write(r2, pairs, 2)
    r1 = files["a"][0]
    r1.write_text(r1.read_text().rstrip("\n"))  # the last line may lack its line break
    ids, scratch = set(), tmp_path / "scratch"
    for name, options in (("one", {}), ("many", {"sort_mb": 1, "temp": scratch})):
        out = tmp_path / name / "x.zarr"
        seqzarr.ingest(out, data["fasta"], files, mode="exact", **options)
        assert [p.name for p in out.parent.iterdir()] == ["x.zarr"]
        ids.add(json.loads((out / "zarr.json").read_text())["attributes"]["seqzarr"]["integrity"]["content_id"])
    assert len(ids) == 1 and not list(scratch.iterdir())
    bad = tmp_path / "bad.fq"
    bad.write_text(r1.read_text().replace("A", "J"))
    with pytest.raises(RuntimeError, match="is not a base"):
        seqzarr.ingest(tmp_path / "bad" / "x.zarr", data["fasta"], {"a": (bad, files["a"][1])})
    assert not list((tmp_path / "bad").iterdir())


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_reads_without_mates(data, tmp_path, profile):
    """One file per sample, as for ddGBS, in a new store and appended to one with pairs."""
    single, r1 = data["pairs"]["a"], data["files"]["a"][0]
    store = tmp_path / "x.zarr"
    seqzarr.ingest(store, data["fasta"], {"a": r1}, mode="exact", profile=profile)
    seqzarr.append(store, {"b": data["files"]["b"], "c": (data["files"]["c"][1],)})
    seqzarr.check(store)
    seqzarr.to_fastq(store, "a", tmp_path / "1.fq")
    assert sorted(read(tmp_path / "1.fq")) == sorted((p[0], *p[1]) for p in single)
    seqzarr.export(store, tmp_path / "a.bam", "a")
    with pysam.AlignmentFile(str(tmp_path / "a.bam")) as f:
        for r in f:
            contig, one, _ = r.query_name.split(":")[-1].split("_")
            assert not r.is_paired and r.is_unmapped == (contig == "none")
            if contig != "none":
                assert (r.reference_name, r.reference_start) == (contig, int(one)) and r.mapping_quality >= 20
    with pytest.raises(RuntimeError, match="have no mates: give one file"):
        seqzarr.to_fastq(store, "a", tmp_path / "1.fq", tmp_path / "2.fq")
    with pytest.raises(RuntimeError, match="has read pairs: give two files"):
        seqzarr.to_fastq(store, "b", tmp_path / "1.fq")
    with pytest.raises(ValueError, match="sample a: give one FASTQ file, or two"):
        seqzarr.ingest(tmp_path / "y.zarr", data["fasta"], {"a": (r1, r1, r1)})


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_ends_that_do_not_fit_are_clipped(data, tmp_path, profile):
    """Adapters and reads made of two places: the longer part is placed, the rest is kept as soft clip."""
    rng = np.random.default_rng(8)
    chrom = data["fasta"].read_text().split(">chr2\n")[0].split("\n", 1)[1].replace("\n", "")
    pairs = []
    for i in range(300):
        p, foreign = int(rng.integers(1000, 50_000)), "".join(rng.choice(list("ACGT"), LENGTH))
        left, right, n = chrom[p:p + LENGTH], reverse(chrom[p + 200:p + 200 + LENGTH]), int(rng.integers(12, 60))
        left = left[:-n] + foreign[:n] if i % 2 else foreign[:n] + left[n:]
        q = "".join(chr(33 + x) for x in rng.choice([11, 25, 37], LENGTH))
        pairs.append((f"R:1:F:1:1:{i}:{p + (0 if i % 2 else n)}_{n}_{i % 2}", (left, q), (right, q[::-1])))
    files = (tmp_path / "r1.fq", tmp_path / "r2.fq")
    for mate in (1, 2):
        write(files[mate - 1], pairs, mate)
    store = tmp_path / "x.zarr"
    seqzarr.ingest(store, data["fasta"], {"a": files, "alone": files[0]}, mode="exact", profile=profile)
    seqzarr.to_fastq(store, "a", tmp_path / "1.fq", tmp_path / "2.fq")
    assert sorted(pairs_of(tmp_path / "1.fq", tmp_path / "2.fq")) == sorted(pairs)
    seqzarr.to_fastq(store, "alone", tmp_path / "1.fq")
    assert sorted(read(tmp_path / "1.fq")) == sorted((p[0], *p[1]) for p in pairs)
    for sample in ("a", "alone"):
        seqzarr.export(store, tmp_path / "a.bam", sample)
        with pysam.AlignmentFile(str(tmp_path / "a.bam")) as f:
            for r in (r for r in f if sample == "alone" or r.is_read1):
                at, n, tail = map(int, r.query_name.split(":")[-1].split("_"))
                cigar = r.cigartuples[::-1] if tail else r.cigartuples
                # chance matches next to the border may move it by a few bases
                assert r.mapping_quality >= min(20, r.query_alignment_length - 40) and cigar[0][0] == 4 and abs(cigar[0][1] - n) < 8
                assert abs(r.reference_start - at) < 8 and [c[0] for c in cigar[1:]] == [0]


@pytest.mark.parametrize("top", [30, 40])
def test_reduced_qualities_keep_the_machines_own_value(data, tmp_path, top):
    """Sample a comes from a machine whose usual quality is `top`, the others from one with 37."""
    files = dict(data["files"])
    files["a"] = (tmp_path / "a_1.fq", tmp_path / "a_2.fq")
    for mate in (1, 2):
        changed = [(p[0], *((s, q.replace(chr(33 + 37), chr(33 + top))) for s, q in p[1:])) for p in data["pairs"]["a"]]
        write(files["a"][mate - 1], changed, mate)
    seqzarr.ingest(tmp_path / "x.zarr", data["fasta"], files, qual="auto", correct=False)
    ds = xr.open_dataset(tmp_path / "x.zarr")
    seen = {s: set(np.unique(ds.sel(sample=s).qual.values)) for s in SAMPLES}
    assert top in seen["a"] and 37 not in seen["a"] and 37 in seen["b"] and top not in seen["b"]
    assert (ds.qual.values == 25).mean() < 0.02  # it was 10%: unremarkable qualities are reduced
    assert ds.qual.attrs["note"].startswith(f"{min(top, 37)} or {max(top, 37)} stands for")


def test_bad_fastq_is_a_python_exception(data, tmp_path):
    r1, r2 = data["files"]["a"]
    short, cut = tmp_path / "short.fq", tmp_path / "cut.fq"
    lines = r2.read_text().splitlines(keepends=True)
    short.write_text("".join(lines[:-4]))
    cut.write_text("".join(lines[:-1]))
    for bad, why in ((short, "mates differ"), (cut, "4 lines per read"), (tmp_path / "missing.fq", "No such file")):
        with pytest.raises(RuntimeError, match=why):
            seqzarr.ingest(tmp_path / "x.zarr", data["fasta"], {"a": (r1, bad)})
    seqzarr.ingest(tmp_path / "y.zarr", data["fasta"], {"a": (r1, r2)})
    with pytest.raises(RuntimeError, match="no sample z in this store"):
        seqzarr.to_fastq(tmp_path / "y.zarr", "z", tmp_path / "1.fq", tmp_path / "2.fq")


@pytest.mark.skipif("SEQZARR_BIG_TESTS" not in os.environ, reason="needs 10 GB of memory; set SEQZARR_BIG_TESTS=1")
def test_rat_sized_genome(tmp_path):
    """2.65 Gb in contigs of rat size, mostly N, with bases on both sides of 2^31 and in the last contig."""
    rng = np.random.default_rng(5)
    sizes = [260_000_000] * 10 + [50_000_000]
    offset, m = 2**31 - 8 * 260_000_000, 100_000
    spots = {"c1": 1_000_000, "c9": offset - m // 2, "c11": sizes[-1] - m}
    genome, fasta = {}, tmp_path / "ref.fa"
    with open(fasta, "wb") as f:
        for i, n in enumerate(sizes):
            text = np.full(n, ord("N"), "u1")
            if f"c{i + 1}" in spots:
                a = spots[f"c{i + 1}"]
                bases = rng.choice(np.frombuffer(b"ACGT", "u1"), m)
                text[a:a + m] = bases
                genome[f"c{i + 1}"] = bases.tobytes().decode()
            f.write(f">c{i + 1}\n".encode() + text.tobytes() + b"\n")
    pairs = []
    for name, *mates in simulate(rng, genome, list(genome), 600):
        head, _, truth = name.rpartition(":")
        contig, one, two = truth.split("_")
        a = spots.get(contig, 0)
        pairs.append((f"{head}:{contig}_{int(one) + a}_{int(two) + a}", *mates))
    files = (tmp_path / "r1.fq", tmp_path / "r2.fq")
    for mate in (1, 2):
        write(files[mate - 1], pairs, mate)
    store = tmp_path / "x.zarr"
    seqzarr.ingest(store, fasta, {"a": files}, mode="exact")
    seqzarr.export(store, tmp_path / "a.bam", "a")
    check_places(tmp_path / "a.bam", [f"c{i + 1}" for i in range(len(sizes))], len(pairs))
    seqzarr.to_fastq(store, "a", tmp_path / "1.fq", tmp_path / "2.fq")
    assert sorted(pairs_of(tmp_path / "1.fq", tmp_path / "2.fq")) == sorted(pairs)
