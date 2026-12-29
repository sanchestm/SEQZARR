"""Stores behind a link give the same values as local ones, download little, and can be saved in part."""
import pickle
import shutil

import numpy as np
import pysam
import pytest
import xarray as xr
from webserver import Server

import seqzarr
from seqzarr import _core

HERE = {"contig": "chr1", "pos": slice(20_000, 32_000)}


@pytest.fixture(scope="module")
def web(cohort, tmp_path_factory):
    d = tmp_path_factory.mktemp("web")
    for name, kw in {"default": {}, "exact": {"mode": "exact", "window": 7000}, "open": {"profile": "open", "mode": "lossless"},
                     "far": {"embed_reference": False, "mode": "exact"}}.items():
        seqzarr.convert(d / f"{name}.zarr", cohort["fasta"], cohort["bams"], **kw)
    for name, kw in {"grown": {}, "grown_exact": {"mode": "exact"}, "grown_far": {"embed_reference": False, "mode": "exact"}}.items():
        seqzarr.convert(d / f"{name}.zarr", cohort["fasta"], cohort["bams"][:4], **kw)
        for more in (cohort["bams"][4:9], cohort["bams"][9:]):
            seqzarr.append(d / f"{name}.zarr", more, fasta=cohort["fasta"] if name == "grown_far" else None)
    for b in cohort["bams"]:
        shutil.copy(b, d)
    server = Server(d)
    yield server
    server.stop()


@pytest.fixture(autouse=True)
def calm(web):
    web.log.clear()
    web.fail_next, web.cut_next, web.token, web.ranges = 0, 0, None, True


def same(a, b):
    """Equal values in every column and coordinate; the reads may come from different stores."""
    assert dict(a.sizes) == dict(b.sizes) and set(a.variables) == set(b.variables)
    for k in a.variables:
        x, y = a[k].values, b[k].values
        assert x.dtype == y.dtype and (x == y).all(), k


@pytest.mark.parametrize("name", ["default", "exact", "open", "grown", "grown_exact"])
def test_same_as_local(web, name):
    far, near = seqzarr.open(f"{web.url}/{name}.zarr"), seqzarr.open(f"{web.folder}/{name}.zarr")
    same(far, near)
    for sel in ({"sample": "s03"}, {**HERE, "sample": ["s09", "s01"]}, {"contig": "*"}, {"contig": "chrUn"}):
        same(seqzarr.open(f"{web.url}/{name}.zarr").sel(sel), near.sel(sel))
    same(far.isel(read=[5, 900, 17]), near.isel(read=[5, 900, 17]))
    for group in {"default": ("alleles", "coverage"), "grown": ("alleles", "coverage"), "exact": ("coverage",)}.get(name, ()):
        assert xr.open_dataset(f"{web.url}/{name}.zarr", engine="seqzarr", group=group).load().identical(
            seqzarr.open(f"{web.folder}/{name}.zarr", group).load().assign_attrs(source=f"{web.url}/{name}.zarr"))


def test_opening_and_printing_read_only_metadata(web):
    ds = seqzarr.open(f"{web.url}/default.zarr")
    assert "ReadIndex" in repr(ds) and ds._repr_html_()
    ds.seqzarr.info(), ds.sel(sample="s03")
    assert not any(p.split("/")[2] in ("reads", "fragments", "reference") for p, _, _ in web.log)
    assert ds.seqzarr.info()["samples"] == 12 and ds.seqzarr.traffic["requests"] == len(web.log)
    assert ds.seqzarr.header("s03").startswith("@HD")


def test_nothing_is_fetched_twice(web):
    ds = seqzarr.open(f"{web.url}/default.zarr").sel(HERE)
    ds.seqzarr.load()
    assert len(set(web.log)) == len(web.log)
    n = len(web.log)
    ds.seqzarr.load(), ds.seq.values
    assert len(web.log) == n
    # other columns are left alone
    web.log.clear()
    seqzarr.open(f"{web.url}/default.zarr").sel(HERE).mapq.values
    assert not any("/qual/" in p or "/cigar_id/" in p for p, _, _ in web.log)


def test_estimate_and_filter(web):
    ds = seqzarr.open(f"{web.url}/exact.zarr").sel(HERE)
    e = ds.seqzarr.estimate()
    assert list(e.index) == ["pos", *ds.data_vars, "TOTAL"] and (e.memory_MB > 0).all()
    assert e.download_MB["TOTAL"] <= web_size(web, "exact.zarr") / 1e6
    web.log.clear()
    ds[["mapq", "qual"]].seqzarr.load()
    q = ds.qual.values
    good = ds.seqzarr.filter(min_mapq=60, min_quality=35, mapped=True, primary=True, duplicates=False)
    assert 0 < good.sizes["read"] < ds.sizes["read"]
    want = ds.isel(read=np.flatnonzero((q.astype(float).mean(1) >= 35) & (ds.mapq.values >= 60)))
    same(good, want)
    same(xr.concat(list(good.seqzarr.batches(max_mb=0.1)), "read"), good)


def web_size(web, store):
    import pathlib
    return sum(f.stat().st_size for f in pathlib.Path(web.folder, store).rglob("*") if f.is_file())


@pytest.mark.parametrize("name", ["default", "exact", "open", "grown", "grown_exact"])
def test_download(web, tmp_path, name):
    far = seqzarr.open(f"{web.url}/{name}.zarr")
    part = far.sel(**HERE, sample=["s02", "s07", "s08"])
    got = part.seqzarr.download(tmp_path / "part.zarr", progress=False)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["part.zarr"]
    web.token = "offline"  # from here on the server refuses everything
    near = seqzarr.open(f"{web.folder}/{name}.zarr").sel(**HERE, sample=["s02", "s07", "s08"])
    same(got, near)
    same(seqzarr.open(tmp_path / "part.zarr").sel(sample="s07"), near.sel(sample="s07"))
    same(got.sel(contig="chr1", pos=slice(22_000, 25_000)), near.sel(contig="chr1", pos=slice(22_000, 25_000)))
    assert got.seqzarr.region("chr1:22,001-22,100").sizes == near.seqzarr.region("chr1:22,001-22,100").sizes
    assert got.sel(sample="s01").sizes["read"] == 0  # not saved
    assert got.seqzarr.info()["reads"] == near.sizes["read"]
    xr.open_zarr(tmp_path / "part.zarr", group="reads", consolidated=True)  # still valid Zarr
    with pytest.raises(FileExistsError):
        near.seqzarr.download(tmp_path / "part.zarr")
    # part of a part, and scattered reads
    twice = got.sel(sample="s07").isel(read=slice(3, None, 5)).seqzarr.download(tmp_path / "again.zarr", progress=False)
    same(twice, near.sel(sample="s07").isel(read=slice(3, None, 5)))


def test_download_some_columns(web, tmp_path):
    ds = seqzarr.open(f"{web.url}/default.zarr").sel(sample="s04")
    got = ds[["mapq", "qual"]].seqzarr.download(tmp_path / "q.zarr", progress=False)
    assert not any("/reference/" in p for p, _, _ in web.log)
    same(got, seqzarr.open(f"{web.folder}/default.zarr").sel(sample="s04")[["mapq", "qual"]])
    with pytest.raises(ValueError, match="without BAM"):
        got.seqzarr.to_bam(tmp_path / "x.bam")
    with pytest.raises(RuntimeError, match="not part of this saved selection"):
        got.xindexes["sample"].store.core.seq(got.seqzarr._ranges(), 90)


def test_download_continues(web, tmp_path):
    web.log.clear()
    seqzarr.open(f"{web.url}/exact.zarr").seqzarr.download(tmp_path / "whole.zarr", progress=False)
    whole = web.bytes()
    web.log.clear()
    calls = []

    def stop(done, total):
        calls.append(done)
        raise KeyboardInterrupt

    ds = seqzarr.open(f"{web.url}/exact.zarr")
    s = ds.xindexes["sample"].store
    with pytest.raises(RuntimeError):
        _core.save_rows(s.path, None, s.options, ds.seqzarr._ranges(), list(ds.data_vars), False, str(tmp_path / "x.zarr"), stop)
    assert (tmp_path / "x.zarr.part").exists() and not (tmp_path / "x.zarr").exists()
    web.log.clear()
    got = ds.seqzarr.download(tmp_path / "x.zarr", progress=False)
    assert web.bytes() < whole and not (tmp_path / "x.zarr.part").exists()
    same(got, seqzarr.open(f"{web.folder}/exact.zarr"))


@pytest.mark.parametrize("name", ["exact", "far", "grown_exact", "grown_far"])
def test_bam_of_a_selection(web, cohort, tmp_path, name):
    kw = {"fasta": cohort["fasta"]} if name.endswith("far") else {}
    ds = seqzarr.open(f"{web.url}/{name}.zarr", **kw).sel(**HERE, sample=["s02", "s05"])
    ds.seqzarr.to_bam(tmp_path / "direct")
    saved = ds.seqzarr.download(tmp_path / "part.zarr", bam=True, progress=False)
    web.token = "offline"
    saved.seqzarr.to_bam(tmp_path / "saved")
    for s in ("s02", "s05"):
        want = [r.to_string() for r in pysam.AlignmentFile(cohort["dir"] / f"{s}.bam") if 20_000 <= r.reference_start <= 32_000]
        for d in ("direct", "saved"):
            assert [r.to_string() for r in pysam.AlignmentFile(tmp_path / d / f"{s}.bam")] == want


def test_trouble(web, tmp_path):
    near = seqzarr.open(f"{web.folder}/default.zarr").sel(HERE)
    web.fail_next = 2  # busy server
    ds = seqzarr.open(f"{web.url}/default.zarr").sel(HERE)
    web.cut_next = 2  # lost connections
    same(ds, near)
    with pytest.raises(RuntimeError, match="not found"):
        seqzarr.open(f"{web.url}/nothing.zarr")
    web.ranges = False
    with pytest.raises(RuntimeError, match="does not support reading parts"):
        big = seqzarr.open(f"{web.url}/exact.zarr")
        big.qual.values
    web.ranges, web.token = True, "X-Amz-Signature=secret"
    with pytest.raises(RuntimeError, match="access denied") as e:
        seqzarr.open(f"{web.url}/default.zarr?X-Amz-Signature=wrong")
    assert "wrong" not in str(e.value) and "exactly one object" in str(e.value)
    ds = seqzarr.open(f"{web.url}/default.zarr?X-Amz-Signature=secret")
    assert "secret" not in repr(ds) + str(ds.seqzarr.info()) + str(ds.attrs)
    saved = ds.sel(HERE)[["mapq"]].seqzarr.download(tmp_path / "s.zarr", progress=False)
    assert "secret" not in (tmp_path / "s.zarr" / "zarr.json").read_text() + str(saved.attrs)


def test_private_and_cached(web, tmp_path):
    web.token = "Bearer abc"
    with pytest.raises(RuntimeError, match="access denied"):
        seqzarr.open(f"{web.url}/default.zarr")
    kw = {"storage_options": {"headers": {"Authorization": "Bearer abc"}}, "cache_dir": tmp_path / "cache"}
    a = seqzarr.open(f"{web.url}/default.zarr", **kw).sel(HERE).seqzarr.load()
    first = len(web.log)
    b = seqzarr.open(f"{web.url}/default.zarr", **kw).sel(HERE).seqzarr.load()
    assert len(web.log) == first + 1  # only the root metadata, to see whether the store changed
    same(a, b)
    lazy = seqzarr.open(f"{web.url}/default.zarr", **kw).sel(HERE)
    assert (pickle.loads(pickle.dumps(lazy)).seq.values == a.seq.values).all()
    with pytest.raises(ValueError, match="unknown storage_options"):
        seqzarr.open(f"{web.url}/default.zarr", storage_options={"kye": "x"})
    with pytest.raises(ValueError, match="local path"):
        seqzarr.open(f"{web.folder}/default.zarr", cache_dir=tmp_path)


def test_convert_bams_behind_links(web, cohort, tmp_path):
    links = [f"{web.url}/s{s:02}.bam?sig=1" for s in range(12)]
    web.cut_next = 1
    seqzarr.convert(tmp_path / "l.zarr", cohort["fasta"], links, mode="exact", window=7000)
    a, b = seqzarr.open(tmp_path / "l.zarr"), seqzarr.open(f"{web.folder}/exact.zarr")
    assert a.content_id == b.content_id and a.seqzarr.samples == b.seqzarr.samples


def test_too_big_for_memory(web, monkeypatch):
    monkeypatch.setattr("seqzarr.view._free_memory", lambda: 1000)
    with pytest.raises(MemoryError, match="download"):
        seqzarr.open(f"{web.url}/default.zarr").seqzarr.load()
