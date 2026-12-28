"""Read groups, runs, lanes, repeated tags, XA and duplicate marks: stored once or as small numbers, and returned exactly."""
import hashlib
import json
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pysam
import pytest

import seqzarr
from seqzarr import codecs
from test_roundtrip import records
from webserver import Server

GENOME, READ = 40_000, 60
PROFILES = ["fast", "archive", "open"]
OLD = Path(__file__).parent / "data" / "format-0.2.zarr.zip"  # labelled() below, written by SeqZarr 0.5.1 with mode="exact"
OLD_RECORDS = "7229114bf71ecf85ba135eb196fda7b9572cadcdf920fc3d5fe7ab7f77e5a7da"


@contextmanager
def serving(folder):
    web = Server(folder)
    try:
        yield web
    finally:
        web.stop()


def labelled(path, fasta, groups, *, pairs=1500, odd=True, seed=3):
    """A BAM of proper pairs. `groups`: (run, lane, read group or None, share of the pairs)."""
    rng = np.random.default_rng(seed)
    genome = "".join(np.random.default_rng(1).choice(list("ACGT"), GENOME))
    Path(fasta).write_text(f">chr1\n{genome}\n>alt_1,x\n{genome[:500]}\n")
    ids = list(dict.fromkeys(g for _, _, g, _ in groups if g))
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"}, "RG": [{"ID": g, "SM": "a"} for g in ids],
        "SQ": [{"SN": "chr1", "LN": GENOME}, {"SN": "alt_1,x", "LN": 500}]})
    share = np.array([g[3] for g in groups]) / sum(g[3] for g in groups)
    reads = []
    for i in range(pairs):
        run, lane, group, _ = groups[rng.choice(len(groups), p=share)]
        a = int(rng.integers(0, GENOME - 600))
        b = a + int(rng.integers(0, 400))
        copies = 1 + 2 * (rng.random() < 0.08)
        for c in range(copies):
            name = f"{run}:{lane}:{1101 + i % 9}:{i * 3}:{c + 1}" if run else f"read{i}.{c}"
            second = int(rng.random() < 0.5)
            flags = [(163, 83), (99, 147)][second]
            marks = [0x400 if c else 0] * 2
            if odd and i % 97 == 0:
                marks[1] ^= 0x400  # only one of the two is marked
            for k, (pos, mate, flag) in enumerate(((a, b, flags[0]), (b, a, flags[1]))):
                tags = ["PG:Z:MarkDuplicates" if i % 50 or not odd else "PG:Z:other tool", f"UM:Z:{rng.integers(1 << 40):x}"]
                if group and not (odd and i % 61 == 0):
                    # a few reads disagree with their mate
                    tags.append("RG:Z:" + (ids[0] if odd and i % 71 == 0 and k else group))
                if i % 5 == 0:
                    hits = [f"chr1,{'+-'[j % 2]}{(pos + 700 * j) % GENOME + 1},{READ}M,{j}" for j in range(i % 4 + 1)]
                    tags.append("XA:Z:" + ";".join(hits) + ";")
                if odd and i % 40 == 1:
                    strange = ["", "chr1,+5,60M,1", "chr9,+5,60M,1;", "chr1,5,60M,1;", "chr1,+05,60M,1;", "chr1,+5,60M,70000;",
                               "alt_1,x,-7,10S50M,0;chr1,+9,,0;", "chr1,+5,60M,-1;", ";", "chr1,+99999999999,60M,1;"]
                    tags.append("XA:Z:" + strange[i // 40 % len(strange)])
                if odd and i % 33 == 0:
                    tags += ["ZB:B:c,0,1,0", "ZH:H:1AE3"]
                size = (b - a + READ) * (1 if not k else -1)
                reads.append(pysam.AlignedSegment.from_dict({
                    "name": name, "flag": str(flag | marks[k]), "ref_name": "chr1", "ref_pos": str(pos + 1), "map_quality": "60",
                    "cigar": f"{READ}M", "next_ref_name": "=", "next_ref_pos": str(mate + 1), "length": str(size),
                    "seq": genome[pos:pos + READ], "qual": "F" * READ, "tags": tags}, header))
    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=header) as f:
        for r in reads:
            f.write(r)
    return path


LANES = [("A1:7:FC", 1, "rg.1", 5), ("A1:7:FC", 2, "rg.2", 3), ("A1:7:FC", 2, "rg.2b", 1), ("B2:9:FD", 1, "rg.3", 1),
         ("B2:9:FD", 3, None, 1), (None, 0, "rg.4", 1)]


@pytest.fixture(scope="module")
def merged(tmp_path_factory):
    """Two samples: one merged from several runs, lanes and libraries, the other from a single lane."""
    d = tmp_path_factory.mktemp("labels")
    a = labelled(d / "deep.bam", d / "ref.fa", LANES)
    b = labelled(d / "one.bam", d / "ref.fa", [("A1:7:FC", 4, "only", 1)], pairs=300, seed=4)
    return d / "ref.fa", [a, b]


def arrays(store):
    return {str(p.parent.relative_to(store)) for p in Path(store).rglob("zarr.json") if (p.parent / "c").exists()}


@pytest.mark.parametrize("profile", PROFILES)
@pytest.mark.parametrize("window", [None, 1500])
def test_labels_return_exactly(merged, tmp_path, profile, window):
    fasta, bams = merged
    seqzarr.convert(tmp_path / "x.zarr", fasta, bams, mode="exact", profile=profile, window=window)
    seqzarr.verify(tmp_path / "x.zarr", bams)
    seqzarr.check(tmp_path / "x.zarr")


def test_content_id_is_the_same_in_every_profile(merged, tmp_path):
    ids = set()
    for p in PROFILES:
        seqzarr.convert(tmp_path / p, *merged, mode="lossless", profile=p)
        ids.add(json.loads((tmp_path / p / "zarr.json").read_text())["attributes"]["seqzarr"]["integrity"]["content_id"])
    assert len(ids) == 1


def test_a_single_label_takes_no_column(tmp_path):
    bams = [labelled(tmp_path / f"{x}.bam", tmp_path / "ref.fa", [("A1:7:FC", i + 1, f"rg {x}", 1)], odd=False, seed=i)
            for i, x in enumerate("ab")]
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, tmp_path / "ref.fa", bams, mode="lossless")
    here = arrays(store)
    assert "headers/sources" in here and "dict/tag_PG" in here
    assert not {x for x in here if x.startswith(("tags/RG", "tags/PG", "templates/"))}
    seqzarr.export(store, tmp_path / "back", None)
    for b in bams:
        tags = [x.split("\t", 11)[11] for x in records(b)]
        assert [x.split("\t", 11)[11] for x in records(tmp_path / "back" / b.name)] == tags


def test_the_commonest_label_is_number_zero(merged, tmp_path):
    import zarr
    seqzarr.convert(tmp_path / "x.zarr", *merged, mode="lossless", profile="open")
    z = zarr.open_group(str(tmp_path / "x.zarr"), mode="r")
    table = json.loads(bytes(z["headers/sources"][:]))
    assert table[0][0][1:] == [1, "rg.1"] and len(table[1]) == 1
    assert (z["templates/source"][:] == 0).mean() > 0.4


def test_parts_of_cells_and_downloads(merged, tmp_path):
    fasta, bams = merged
    seqzarr.convert(tmp_path / "x.zarr", fasta, bams, mode="exact")
    want = [r for r in records(bams[0]) if 10_000 <= int(r.split("\t")[3]) - 1 < 12_000]
    with serving(tmp_path) as web:
        for path in (tmp_path / "x.zarr", f"{web.url}/x.zarr"):
            part = seqzarr.open(path).sel(sample="deep", contig="chr1", pos=slice(10_000, 11_999))
            part.seqzarr.to_bam(tmp_path / "part.bam")
            assert records(tmp_path / "part.bam") == want
        part.seqzarr.download(tmp_path / "part.zarr", bam=True, progress=False)
    seqzarr.open(tmp_path / "part.zarr").seqzarr.to_bam(tmp_path / "again.bam")
    assert records(tmp_path / "again.bam") == want


def test_a_label_that_appears_late(tmp_path):
    """PG is absent, then all different, then always the same; the dictionary starts in a later window."""
    labelled(tmp_path / "a.bam", tmp_path / "ref.fa", LANES[:2], odd=False)
    with pysam.AlignmentFile(str(tmp_path / "a.bam")) as f, pysam.AlignmentFile(str(tmp_path / "b.bam"), "wb", template=f) as o:
        for i, r in enumerate(f):
            p = r.reference_start
            r.set_tag("PG", None if p < 8000 else f"tool {i}" if p < 16_000 else "x" if p < 30_000 or i % 100 else f"tool {i}")
            o.write(r)
    for profile in PROFILES:
        seqzarr.convert(tmp_path / "x.zarr", tmp_path / "ref.fa", tmp_path / "b.bam", mode="exact", window=4000, profile=profile)
        seqzarr.verify(tmp_path / "x.zarr", [tmp_path / "b.bam"])
    seqzarr.convert(tmp_path / "x.zarr", tmp_path / "ref.fa", tmp_path / "b.bam", mode="exact", window=4000)
    assert {"dict/tag_PG", "tags/PG_id", "tags/PG_bytes"} <= arrays(tmp_path / "x.zarr")


@pytest.mark.parametrize("sites", [0, 30])
def test_marked_duplicates_are_pairs_too(tmp_path, sites):
    """In both layouts of pairs, a marked pair is stored like any other, not read by read."""
    fasta, bam = tmp_path / "ref.fa", tmp_path / "a.bam"
    labelled(bam, fasta, LANES[:1], odd=False)
    if sites:  # the smaller layout is chosen: by fragment for these few start positions, by read for the plain example
        with pysam.AlignmentFile(str(bam)) as f:
            header, reads = f.header, [r.to_dict() for r in f]
        names = sorted({r["name"] for r in reads})
        shift = {n: i % sites * 1000 for i, n in enumerate(names)}
        out = []
        for r in reads:
            left, size = int(r["length"]) >= 0, abs(int(r["length"]))
            a = shift[r["name"]] + 1
            r["ref_pos"], r["next_ref_pos"] = str(a if left else a + size - READ), str(a + size - READ if left else a)
            out.append(pysam.AlignedSegment.from_dict(r, header))
        with pysam.AlignmentFile(str(bam), "wb", header=header) as o:
            for r in sorted(out, key=lambda r: r.reference_start):
                o.write(r)
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam, mode="exact")
    seqzarr.verify(tmp_path / "x.zarr", [bam])
    here = arrays(tmp_path / "x.zarr")
    assert ("fragments/start" if sites else "reads/pair_code") in here
    if sites:
        assert "singles/pos" not in here


def test_drop_duplicates(merged, tmp_path, capfd):
    fasta, bams = merged
    kept = []
    for b in bams:
        kept.append(tmp_path / b.name)
        with pysam.AlignmentFile(str(b)) as f, pysam.AlignmentFile(str(kept[-1]), "wb", template=f) as o:
            n = [o.write(r) for r in f if not r.is_duplicate]
        assert n
    seqzarr.convert(tmp_path / "x.zarr", fasta, bams, mode="lossless", drop_duplicates=True)
    assert "marked as duplicates" in capfd.readouterr().err
    seqzarr.convert(tmp_path / "y.zarr", fasta, kept, mode="lossless")
    for s in ("x", "y"):
        seqzarr.export(tmp_path / f"{s}.zarr", tmp_path / f"{s}.bam", "deep")
    assert records(tmp_path / "x.bam") == records(tmp_path / "y.bam")
    seqzarr.convert(tmp_path / "x.zarr", fasta, kept, drop_duplicates=True)
    assert "no read is marked" in capfd.readouterr().err
    with pytest.raises(RuntimeError):
        seqzarr.convert(tmp_path / "z.zarr", fasta, bams, mode="exact", drop_duplicates=True)


def test_a_store_of_the_previous_format(tmp_path):
    seqzarr.export(OLD, tmp_path / "a.bam", "deep")
    assert hashlib.sha256("\n".join(records(tmp_path / "a.bam")).encode()).hexdigest() == OLD_RECORDS
    ds = seqzarr.open(OLD)
    assert ds.sizes["read"] == len(records(tmp_path / "a.bam"))


def test_load_models(merged, tmp_path, monkeypatch):
    import xarray as xr
    fasta, bams = merged
    seqzarr.convert(tmp_path / "x.zarr", fasta, bams)
    seqzarr.convert(tmp_path / "open.zarr", fasta, bams, profile="open")
    monkeypatch.setattr(codecs, "_KEEP", 2)
    with pytest.raises(RuntimeError, match="cannot open the store"):
        seqzarr.load_models(tmp_path / "missing.zarr")
    seqzarr.load_models(tmp_path / "open.zarr")  # needs none
    codecs._MODELS.clear()
    with serving(tmp_path) as web:
        seqzarr.load_models(f"{web.url}/x.zarr")
    assert len(codecs._MODELS) == 1
    ds = xr.open_zarr(tmp_path / "x.zarr", group="reads", consolidated=False)
    assert ds.qual.values.shape[1] == READ
    for i in range(5):
        codecs._MODELS[str(i)] = None
    seqzarr.load_models(tmp_path / "x.zarr")
    assert len(codecs._MODELS) == 2 and next(reversed(codecs._MODELS)) not in "01234"
