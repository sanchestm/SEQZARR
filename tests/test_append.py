"""Adding samples to a store: the result behaves like one store, old files stay as they are, and inputs are never touched."""
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time

import numpy as np
import pysam
import pytest
import xarray as xr

import seqzarr
from test_labels import arrays
from test_roundtrip import records


MAIN = [sys.executable, "-c", "from seqzarr.api import main; main()"]


def files(d):
    return {p.relative_to(d).as_posix(): hashlib.md5(p.read_bytes()).hexdigest() for p in d.rglob("*") if p.is_file()}


def info(store):
    return json.loads((store / "zarr.json").read_text())["attributes"]["seqzarr"]


def by_sample(ds):
    """All columns of every sample, in the order of the BAM."""
    return {s: {k: v.values for k, v in ds.sel(sample=s).variables.items() if k not in ("cycle", "mate_fwd")} for s in ds.seqzarr.samples}


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_exact_records_and_untouched_files(cohort, tmp_path, profile):
    store, bams = tmp_path / "x.zarr", cohort["bams"]
    seqzarr.convert(store, cohort["fasta"], bams[:5], mode="exact", profile=profile, window=7000)
    old = files(store)
    first = seqzarr.open(store)
    seqzarr.append(store, bams[5:11])
    seqzarr.append(store, bams[11])  # one file, not in a list
    seqzarr.verify(store, bams)
    seqzarr.check(store)
    now = files(store)
    assert all(now[k] == v for k, v in old.items() if k != "zarr.json")
    assert info(store)["version"] == ("0.4" if profile == "open" else "0.5") and len(info(store)["batches"]) == 2
    ds = seqzarr.open(store)
    assert ds.seqzarr.samples == [b.stem for b in bams] and ds.seqzarr.info()["batches"] == 3
    # what was opened before still works, and its rows are the first rows now
    n = first.sizes["read"]
    assert (first.sequence.values == ds.sequence[:n].values).all()
    damaged = next(store.glob("batches/0001*/reads/qual/c/*/0"))
    damaged.write_bytes(damaged.read_bytes()[:-1] + b"x")
    with pytest.raises(RuntimeError):
        seqzarr.check(store)


@pytest.mark.parametrize("options", [{}, {"mode": "lossless"}, {"qual": "auto,below:20", "correct": 0.9, "undo_log": False}, {"profile": "open"}])
def test_same_reads_as_one_conversion(cohort, tmp_path, options):
    whole, grown, bams = tmp_path / "whole.zarr", tmp_path / "grown.zarr", cohort["bams"]
    seqzarr.convert(whole, cohort["fasta"], bams, **options)
    seqzarr.convert(grown, cohort["fasta"], bams[:7], **options)
    seqzarr.append(grown, bams[7:10])
    seqzarr.append(grown, bams[10:])
    a, b = seqzarr.open(whole), seqzarr.open(grown)
    assert set(a.variables) == set(b.variables) and dict(a.sizes) == dict(b.sizes)
    lossy = {"seq", "sequence", "qual", "corrected", "n_corrected", "tag_NM", "tag_AS"} if options.get("mode") != "lossless" else set()
    x, y = by_sample(a), by_sample(b)
    for s in x:
        for k in x[s]:
            if k not in lossy:
                assert (x[s][k] == y[s][k]).all(), (s, k)
    if lossy:  # both judge the reads with the whole cohort, so they agree on nearly every base
        p, q = (np.concatenate([z[s]["seq"] for s in z]) for z in (x, y))
        assert (p != q).mean() < 1e-4
        fixed = [sum(z[s]["n_corrected"].sum() for s in z) for z in (x, y)]
        assert 0.8 < fixed[0] / fixed[1] < 1.25
        # variants of the first samples are known to the later batches and keep their place and names
        first, second = seqzarr.open(whole, "alleles").load(), seqzarr.open(grown, "alleles").load()
        both = np.intersect1d(first.variant, second.variant)
        assert len(both) > 0.9 * first.sizes["variant"] and (np.diff(second.pos.values) > 0).all()
        p, q = first.sel(variant=both), second.sel(variant=both)
        same = (p.common == q.common) & (p.second == q.second)  # near a frequency of one half the names may be swapped
        assert same.mean() > 0.8
        p, q = (z.second_count.values[same.values].astype(int) for z in (p, q))
        assert abs(p - q).sum() < 0.05 * p.sum()
        seqzarr.counts(grown, tmp_path / "c.zarr")
        c = xr.open_zarr(tmp_path / "c.zarr")
        assert (c.common_count.values == second.common_count.values).all() and (c.position.values == second.pos.values).all()
    for sel in ({"sample": ["s11", "s02", "s08"], "contig": "chr1", "pos": slice(5000, 9000)}, {"contig": "*"}):
        p, q = a.sel(sel), b.sel(sel)
        assert sorted(zip(p.sample.values, p.pos.values, p.flag.values)) == sorted(zip(q.sample.values, q.pos.values, q.flag.values))
    assert a.seqzarr.region("chr1:20,000-21,000").sizes == b.seqzarr.region("chr1:20,000-21,000").sizes
    assert seqzarr.open(whole, "coverage").load().n_reads.equals(seqzarr.open(grown, "coverage").load().n_reads)
    seqzarr.export(grown, tmp_path / "one.bam", "s08")
    seqzarr.export(grown, tmp_path / "all")
    assert records(tmp_path / "one.bam") == records(tmp_path / "all" / "s08.bam")
    text = cohort["fasta"].read_text().split(">")[1].split("\n", 1)[1].replace("\n", "")[30_000:30_040]
    assert sum(map(sum, (f["reads_covering"] for f in seqzarr.find(grown, text)))) == sum(map(sum, (f["reads_covering"] for f in seqzarr.find(whole, text))))


def test_options_come_from_the_store(cohort, tmp_path):
    store, bams = tmp_path / "x.zarr", cohort["bams"]
    seqzarr.convert(store, cohort["fasta"], bams[:10], profile="archive", window=9000, keep_tags=True, correct=0.8, undo_log=False)
    seqzarr.append(store, bams[10:])
    meta = json.loads((store / "zarr.json").read_text())
    a, b = meta["attributes"]["seqzarr"], meta["consolidated_metadata"]["metadata"][meta["attributes"]["seqzarr"]["batches"][0]]["attributes"]["seqzarr"]
    for k in ("window", "quality_policy", "dropped_tags", "read_names", "base_differences", "contigs"):
        assert a[k] == b[k], k
    assert {**a["base_correction"], "measured_error_rate": 0} == {**b["base_correction"], "measured_error_rate": 0}
    here = meta["consolidated_metadata"]["metadata"]
    batch = a["batches"][0]
    assert here[f"{batch}/reads/qual"]["codecs"][0]["configuration"]["codecs"][0]["name"] == "seqzarr.qual"
    assert f"{batch}/reference/base" not in here and f"{batch}/corrections/base" not in here
    code = subprocess.run([*MAIN, "append", store, bams[0], "--lossless"], capture_output=True, text=True)
    assert code.returncode != 0 and "takes --lossless from the store" in code.stderr


def test_a_small_store_that_grows_gets_corrected(cohort, tmp_path, capfd):
    """Two samples are too few to judge reads. When enough others follow, those are judged and corrected."""
    store, bams = tmp_path / "x.zarr", cohort["bams"]
    seqzarr.convert(store, cohort["fasta"], bams[:2])
    assert "all qualities are kept" in capfd.readouterr().err
    assert "corrected" not in seqzarr.open(store)
    seqzarr.append(store, bams[2:])
    ds = seqzarr.open(store)
    assert not ds.sel(sample="s01").corrected.any() and ds.sel(sample="s08").corrected.any()
    assert (ds.sel(sample="s01").seq_original.values == ds.sel(sample="s01").seq.values).all()
    assert seqzarr.open(store, "alleles").sizes["variant"] > 50
    before = seqzarr.open(store).sel(sample="s05").seq_original
    seqzarr.export(store, tmp_path / "a.bam", "s05", original=True)
    with pysam.AlignmentFile(str(bams[5])) as f, pysam.AlignmentFile(str(tmp_path / "a.bam")) as g:
        assert [r.query_sequence for r in f] == [r.query_sequence for r in g]
    assert before.shape[0] == ds.sel(sample="s05").sizes["read"]


def test_other_read_lengths_and_tags(cohort, tmp_path):
    long = tmp_path / "long.bam"
    with pysam.AlignmentFile(str(cohort["bams"][0])) as f, pysam.AlignmentFile(str(long), "wb", template=f) as o:
        for r in f:
            q = r.query_qualities
            r.query_sequence, r.query_qualities = r.query_sequence + "ACGTACGTAC", list(q) + [30] * 10
            if r.cigartuples:
                r.cigartuples = [*r.cigartuples, (4, 10)]
            r.set_tag("XX", 7)
            o.write(r)
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], cohort["bams"][:3], mode="exact")
    seqzarr.append(store, long)
    seqzarr.verify(store, [*cohort["bams"][:3], long])
    ds = seqzarr.open(store).load()
    assert ds.sizes["cycle"] == 100 and set(np.unique(ds.length)) == {90, 100}
    a, b = ds.sel(sample="s01"), ds.sel(sample="long")
    assert (a.qual[:, 90:] == 255).all() and (a.seq[:, 90:] == 255).all() and (b.qual != 255).all()
    assert (a.tag_XX == a.tag_XX.attrs["missing_value"]).all() and (b.tag_XX == 7).all()
    assert all(c.endswith("10S") or f & 4 or f & 16 for c, f in zip(b.cigar.values, b.flag.values))
    assert (b.end.values - b.pos.values)[b.pos.values >= 0].min() >= 90


def test_fastq_batches(cohort, tmp_path):
    pairs = {}
    for b in cohort["bams"][:4]:
        seqzarr.convert(tmp_path / "t.zarr", cohort["fasta"], b, mode="exact")
        pairs[f"{b.stem}.v2"] = tmp_path / f"{b.stem}_1.fq", tmp_path / f"{b.stem}_2.fq"
        with pysam.AlignmentFile(str(b)) as f:
            got = {}
            for r in f:
                if r.is_paired:
                    got.setdefault(r.query_name, {})[r.is_read2] = (r.get_forward_sequence(), pysam.qualities_to_qualitystring(r.get_forward_qualities()))
        for k, p in enumerate(pairs[f"{b.stem}.v2"]):
            p.write_text("".join(f"@{n}\n{x[k][0]}\n+\n{x[k][1]}\n" for n, x in got.items()))
    names = list(pairs)
    seqzarr.ingest(tmp_path / "whole.zarr", cohort["fasta"], pairs, mode="lossless")
    seqzarr.ingest(tmp_path / "x.zarr", cohort["fasta"], {k: pairs[k] for k in names[:2]}, mode="lossless")
    seqzarr.append(tmp_path / "x.zarr", {k: pairs[k] for k in names[2:]})
    a, b = seqzarr.open(tmp_path / "whole.zarr"), seqzarr.open(tmp_path / "x.zarr")
    assert a.seqzarr.samples == b.seqzarr.samples == names
    for s in names:
        assert (a.sel(sample=s).sequence.values == b.sel(sample=s).sequence.values).all()
        assert (a.sel(sample=s).pos.values == b.sel(sample=s).pos.values).all()


def test_stores_without_the_genome(cohort, tmp_path):
    store, bams = tmp_path / "x.zarr", cohort["bams"]
    seqzarr.convert(store, cohort["fasta"], bams[:3], mode="exact", embed_reference=False)
    with pytest.raises(RuntimeError, match="external reference"):
        seqzarr.append(store, bams[3:6])
    seqzarr.append(store, bams[3:6], fasta=cohort["fasta"])
    seqzarr.export(store, tmp_path / "a.bam", "s04", reference=cohort["fasta"])
    assert records(tmp_path / "a.bam") == records(bams[4])


def test_refusals_leave_the_store_alone(cohort, tmp_path):
    store, bams = tmp_path / "x.zarr", cohort["bams"]
    seqzarr.convert(store, cohort["fasta"], bams[:3], mode="exact")
    before = files(store)
    other = tmp_path / "other.bam"
    with pysam.AlignmentFile(str(bams[5])) as f, pysam.AlignmentFile(str(other), "wb", header={"SQ": [{"SN": "chr1", "LN": 99_999}]}):
        pass
    (tmp_path / "twice").mkdir()
    shutil.copy(bams[7], tmp_path / "twice")
    broken = tmp_path / "broken.bam"
    broken.write_bytes(bams[8].read_bytes()[:40_000])
    for new, why in (([bams[1]], "has a sample s01 already"), ([other], "another genome"), ([bams[7], tmp_path / "twice" / bams[7].name], "called s07"),
                     ([tmp_path / "missing.bam"], "missing.bam"), ([bams[4], broken], "")):
        with pytest.raises(RuntimeError, match=why):
            seqzarr.append(store, new)
        assert files(store) == before
    seqzarr.pack(store, tmp_path / "x.zarr.zip")
    with pytest.raises(RuntimeError, match="packed store"):
        seqzarr.append(tmp_path / "x.zarr.zip", bams[3:])
    part = seqzarr.open(store).sel(sample="s01").seqzarr.download(tmp_path / "part.zarr", progress=False)
    with pytest.raises(RuntimeError, match="saved selection"):
        seqzarr.append(part.attrs["source"], bams[3:])
    # packed stores with batches open too
    seqzarr.append(store, bams[3:5])
    seqzarr.pack(store, tmp_path / "x.zarr.zip")
    assert seqzarr.open(tmp_path / "x.zarr.zip").load().drop_attrs().identical(seqzarr.open(store).load().drop_attrs())


@pytest.mark.skipif(not hasattr(signal, "SIGKILL"), reason="needs SIGKILL")
def test_a_killed_append_changes_nothing(cohort, tmp_path, capfd):
    store, bams = tmp_path / "x.zarr", cohort["bams"]
    seqzarr.convert(store, cohort["fasta"], bams[:3], mode="exact")
    before = files(store)
    for wait in (0.0, 0.02, 0.05, 0.1):
        p = subprocess.Popen([*MAIN, "append", store, *bams[3:]], env={**os.environ, "RAYON_NUM_THREADS": "1"})
        while p.poll() is None and not list(store.glob("batches/*")):
            time.sleep(0.002)
        time.sleep(wait)
        p.send_signal(signal.SIGKILL)
        p.wait()
        if "batches" in info(store):
            break  # it was faster
        seqzarr.verify(store, bams[:3])
        assert {k: v for k, v in files(store).items() if not k.startswith("batches")} == before
    if "batches" not in info(store):
        seqzarr.append(store, bams[3:])
        assert "did not finish" in capfd.readouterr().err
    seqzarr.verify(store, bams)


def test_inputs_are_never_destroyed(cohort, tmp_path):
    fasta, bams = tmp_path / "ref.fa", []
    shutil.copy(cohort["fasta"], fasta)
    for b in cohort["bams"][:3]:
        shutil.copy(b, tmp_path)
        bams.append(tmp_path / b.name)
    before = files(tmp_path)
    for out in (bams[1], fasta, tmp_path, tmp_path / "x" / ".." / bams[0].name):
        with pytest.raises(RuntimeError):
            seqzarr.convert(out, fasta, bams)
        assert files(tmp_path) == before
    # inputs in a folder that looks like a store
    inside = tmp_path / "old.zarr" / "reads"
    inside.mkdir(parents=True)
    shutil.copy(bams[0], inside)
    with pytest.raises(RuntimeError, match="is an input"):
        seqzarr.convert(tmp_path / "old.zarr", fasta, [inside / bams[0].name])
    assert (inside / bams[0].name).exists()
    shutil.rmtree(tmp_path / "old.zarr")
    # everything that reads and writes, on good paths
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, fasta, bams[:2])
    seqzarr.convert(store, fasta, bams[:2], mode="lossless")  # replaces the store
    seqzarr.append(store, bams[2:])
    seqzarr.counts(store, tmp_path / "c.zarr") if "variable" in str(arrays(store)) else None
    seqzarr.export(store, tmp_path / "out")
    now = files(tmp_path)
    assert all(now[k] == v for k, v in before.items())
    kept = files(store)
    for bad in (lambda: seqzarr.counts(store, store), lambda: seqzarr.export(store, store / "zarr.json", "s00"), lambda: seqzarr.export(store, store / "out"),
                lambda: seqzarr.to_fastq(store, "s00", store / "zarr.json", tmp_path / "2.fq"), lambda: seqzarr.to_fastq(store, "s00", tmp_path / "1.fq", tmp_path / "1.fq"),
                lambda: seqzarr.open(store).seqzarr.download(store / "part", progress=False)):
        with pytest.raises((RuntimeError, ValueError)):
            bad()
        assert files(store) == kept


def test_ingest_without_the_genome(cohort, tmp_path):
    fq = tmp_path / "1.fq", tmp_path / "2.fq"
    seqzarr.convert(tmp_path / "x.zarr", cohort["fasta"], cohort["bams"][0], mode="exact")
    with pysam.AlignmentFile(str(cohort["bams"][0])) as f:
        reads = {(r.query_name, r.is_read2): r for r in f if r.is_paired}
    for k, p in enumerate(fq):
        p.write_text("".join(f"@{n}\n{r.get_forward_sequence()}\n+\n{'F' * r.query_length}\n" for (n, second), r in sorted(reads.items()) if second == bool(k)))
    seqzarr.ingest(tmp_path / "y.zarr", cohort["fasta"], {"a": fq}, mode="lossless", embed_reference=False)
    assert info(tmp_path / "y.zarr")["reference"] == "external"
    assert seqzarr.open(tmp_path / "y.zarr", fasta=cohort["fasta"]).seq.shape[0] == len(reads)
