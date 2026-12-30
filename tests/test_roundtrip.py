import json
import pathlib
import subprocess
import sys

import numpy as np
import pysam
import pytest
import xarray as xr

import seqzarr


def records(path):
    with pysam.AlignmentFile(str(path), check_sq=False) as f:
        return [r.to_string() for r in f.fetch(until_eof=True)]


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
@pytest.mark.parametrize("extra", [{}, {"correct": True}, {"window": 7000, "correct": True}])
def test_exact_store_returns_every_record(cohort, tmp_path, profile, extra):
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], cohort["bams"], mode="exact", profile=profile, **extra)
    seqzarr.verify(store, cohort["bams"])
    seqzarr.check(store)
    seqzarr.export(store, tmp_path / "s03.bam", "s03", original=True)
    assert records(tmp_path / "s03.bam") == records(cohort["bams"][3])


def test_deep_pile_after_an_ordinary_start(tmp_path):
    """33,000 fragments at one position, with a lone read before them, are further out of order than the short form allows."""
    genome = "".join(np.random.default_rng(1).choice(list("ACGT"), 60_000))
    (tmp_path / "ref.fa").write_text(f">chr1\n{genome}\n")
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 60_000}]})
    spread = [(f"s{i}", 10 * i) for i in range(2000)]
    pile = [(f"p{i}", 50_000) for i in range(33_000)]

    def read(name, flag, pos, mate, size):
        return pysam.AlignedSegment.from_dict({
            "name": name, "flag": str(flag), "ref_name": "chr1", "ref_pos": str(pos + 1), "map_quality": "60", "cigar": "40M",
            "next_ref_name": "=", "next_ref_pos": str(mate + 1), "length": str(size), "seq": genome[pos:pos + 40],
            "qual": "F" * 40, "tags": []}, header)
    left = lambda f: [read(n, 99, p, p + 105, 145) for n, p in f]
    right = lambda f: [read(n, 147, p + 105, p, -145) for n, p in f]
    reads = sorted(left(spread) + right(spread), key=lambda r: r.reference_start)
    reads += [read("lone", 73, 50_000, 50_000, 0)] + left(pile) + right(pile)
    with pysam.AlignmentFile(str(tmp_path / "a.bam"), "wb", header=header) as f:
        for r in reads:
            f.write(r)
    seqzarr.convert(tmp_path / "x.zarr", tmp_path / "ref.fa", tmp_path / "a.bam", mode="exact")
    seqzarr.verify(tmp_path / "x.zarr", [tmp_path / "a.bam"])


def test_stores_of_a_later_format_are_refused(cohort, tmp_path):
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], cohort["bams"][:2], mode="lossless")
    text = (store / "zarr.json").read_text()
    meta = json.loads(text)
    for version, fine in (("0.1", True), ("0.2", True), ("0.3", True), ("0.4", True), ("0.5", True), ("0.6", False), ("0.10", False), ("1.0", False)):
        meta["attributes"]["seqzarr"]["version"] = version
        (store / "zarr.json").write_text(json.dumps(meta))
        if fine:
            assert xr.open_dataset(store).sizes["read"] > 0
        else:
            for use in (xr.open_dataset, seqzarr.check, lambda p: seqzarr.export(p, tmp_path / "a.bam", "s00")):
                with pytest.raises(RuntimeError, match=f"format version {version}.*newer SeqZarr"):
                    use(store)


def test_content_id_does_not_depend_on_profile(cohort, tmp_path):
    ids = set()
    for p in ("fast", "archive", "open"):
        seqzarr.convert(tmp_path / f"{p}.zarr", cohort["fasta"], cohort["bams"], mode="exact", profile=p, correct=True)
        ids.add(seqzarr.open(tmp_path / f"{p}.zarr").attrs["content_id"])
    assert len(ids) == 1


def test_lossless_store_loses_only_names(cohort, tmp_path):
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], cohort["bams"], mode="lossless")
    seqzarr.export(store, tmp_path / "all")
    for b in cohort["bams"]:
        names = {}
        for x, y in zip(records(b), records(tmp_path / "all" / b.name), strict=True):
            (n, x), (m, y) = x.split("\t", 1), y.split("\t", 1)
            assert x == y and names.setdefault(n, m) == m
        assert len(set(names.values())) == len(names)


def test_default_store_corrects_and_marks_reads(cohort, tmp_path):
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], cohort["bams"])
    seqzarr.export(store, tmp_path / "s01.bam", "s01")
    seqzarr.export(store, tmp_path / "o.bam", "s01", original=True)
    fixed = 0
    f = lambda p: pysam.AlignmentFile(str(p), check_sq=False).fetch(until_eof=True)
    for x, y, z in zip(f(cohort["bams"][1]), f(tmp_path / "s01.bam"), f(tmp_path / "o.bam"), strict=True):
        n = sum(a != b for a, b in zip(x.query_sequence, y.query_sequence))
        assert n == (y.get_tag("ec") if y.has_tag("ec") else 0)
        assert x.query_sequence == z.query_sequence and x.reference_start == y.reference_start and x.flag == y.flag
        fixed += n
    assert fixed > 0


def test_xarray_view_agrees_with_pysam(cohort, tmp_path):
    a, b = tmp_path / "a.zarr", tmp_path / "b.zarr"
    seqzarr.convert(a, cohort["fasta"], cohort["bams"], mode="exact")
    seqzarr.convert(b, cohort["fasta"], cohort["bams"][:6], mode="exact")
    da, db = xr.open_dataset(a, engine="seqzarr"), seqzarr.open(b)  # two stores with different quality models
    for ds in (da, db):
        r = seqzarr.region(ds, 0, "s02").load()
        reads = [x for x in pysam.AlignmentFile(str(cohort["bams"][2]), check_sq=False).fetch(until_eof=True) if not x.is_unmapped]
        assert r.sizes["read"] == len(reads)
        letters = np.frombuffer(b"ACGTN", "u1")
        for i, x in enumerate(reads):
            s, q = r.seq.values[i], r.qual.values[i]
            if x.is_reverse:
                s, q = np.array([3, 2, 1, 0, 4])[s[::-1]], q[::-1]
            assert letters[s].tobytes().decode() == x.query_sequence and (q == np.array(x.query_qualities)).all()
            assert (r.pos.values[i], r.flag.values[i], r.tag_AS.values[i]) == (x.reference_start, x.flag, x.get_tag("AS"))


def test_open_profile_needs_no_plugin(cohort, tmp_path):
    seqzarr.convert(tmp_path / "x.zarr", cohort["fasta"], cohort["bams"], profile="open")
    seqzarr.counts(tmp_path / "x.zarr", tmp_path / "c.zarr", reads=True)
    code = ("import xarray as xr, sys\n"
            "d = xr.open_zarr(sys.argv[1], group='reads').load(); c = xr.open_zarr(sys.argv[2]).load()\n"
            "assert 'pos' in d and c.sizes['sample'] == 12 and 'seqzarr._core' not in sys.modules; print(c.sizes['site'])")
    r = subprocess.run([sys.executable, "-c", code, str(tmp_path / "x.zarr"), str(tmp_path / "c.zarr")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert 60 <= int(r.stdout) <= 110  # 100 true sites


def test_find(cohort, tmp_path):
    seqzarr.convert(tmp_path / "x.zarr", cohort["fasta"], cohort["bams"])
    text = pathlib.Path(cohort["fasta"]).read_text().split(">")[1].split("\n", 1)[1].replace("\n", "")
    r = seqzarr.find(tmp_path / "x.zarr", text[30_000:30_050])
    assert [(x["contig"], x["position"], x["reverse"]) for x in r] == [("chr1", 30_000, False)]


def test_errors_are_python_exceptions(cohort, tmp_path):
    with pytest.raises(RuntimeError):
        seqzarr.convert(tmp_path / "x.zarr", cohort["fasta"], [tmp_path / "missing.bam"])
    (tmp_path / "mine").mkdir()
    (tmp_path / "mine" / "thesis.txt").write_text("keep me")
    with pytest.raises(RuntimeError, match="not a SeqZarr store"):
        seqzarr.convert(tmp_path / "mine", cohort["fasta"], cohort["bams"])
    assert (tmp_path / "mine" / "thesis.txt").read_text() == "keep me"
    with pytest.raises(ValueError):
        seqzarr.convert(tmp_path / "x.zarr", cohort["fasta"], cohort["bams"], mode="losless")


def test_damage_is_found(cohort, tmp_path):
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], cohort["bams"])
    f = store / "reads/qual/c/0/0"
    b = bytearray(f.read_bytes())
    b[len(b) // 3] ^= 1
    f.write_bytes(b)
    with pytest.raises(RuntimeError):
        seqzarr.check(store)


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_reads_piled_up_at_restriction_sites(gbs_cohort, tmp_path, profile):
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, gbs_cohort["fasta"], gbs_cohort["bams"], mode="exact", profile=profile, correct=True)
    seqzarr.verify(store, gbs_cohort["bams"])
    ds = seqzarr.open(store).sel(sample="s05", contig="chr1", pos=slice(20_000, 40_000))
    want = [r for r in pysam.AlignmentFile(str(gbs_cohort["bams"][5]), check_sq=False).fetch(until_eof=True) if 20_000 <= r.reference_start <= 40_000]
    assert ds.pos.values.tolist() == [r.reference_start for r in want] and ds.flag.values.tolist() == [r.flag for r in want]
