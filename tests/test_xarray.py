"""The store behaves like any other xarray dataset, and every selection matches a slow, obvious computation."""
import pickle

import numpy as np
import pysam
import pytest
import xarray as xr

import seqzarr


@pytest.fixture(scope="module")
def stores(cohort, tmp_path_factory):
    d = tmp_path_factory.mktemp("stores")
    for name, kw in {"default": {}, "exact": {"mode": "exact", "window": 7000}, "open": {"profile": "open"}}.items():
        seqzarr.convert(d / f"{name}.zarr", cohort["fasta"], cohort["bams"], **kw)
    return d


@pytest.fixture(scope="module", params=["default", "exact", "open"])
def ds(stores, request):
    return seqzarr.open(stores / f"{request.param}.zarr")


@pytest.fixture(scope="module")
def table(ds):
    """All coordinates in memory, to compute expected answers by brute force."""
    return {k: ds[k].values for k in ("sample", "contig", "pos", "end", "mapq")}


def test_opens_without_naming_the_engine(stores):
    ds = xr.open_dataset(stores / "default.zarr")
    assert dict(ds.sizes)["cycle"] == 90 and list(ds.xindexes) == ["sample", "contig", "pos", "cycle"]
    assert "'s00' ... 's11'" in repr(ds) and "ReadIndex" in repr(ds) and ds._repr_html_()


@pytest.mark.parametrize("sel", [
    {"sample": "s03"}, {"sample": ["s09", "s01"]}, {"sample": slice("s02", "s04")}, {"contig": "chr1"}, {"contig": "*"},
    {"contig": "chrUn"}, {"contig": "chr1", "pos": slice(10_000, 20_000)}, {"contig": "chr1", "pos": slice(None, 6_999)},
    {"sample": "s05", "contig": "chr1", "pos": slice(6_990, 7_010)}, {"sample": ["s00", "s11"], "contig": "chr1", "pos": slice(30_000, None)},
    {"pos": slice(500, 900)},
])
def test_sel(ds, table, sel):
    want = np.ones(ds.sizes["read"], bool)
    for k, v in sel.items():
        lo, hi = (v.start, v.stop) if isinstance(v, slice) else (None, None)
        if not isinstance(v, slice):
            want &= np.isin(table[k].astype(object), [v] if isinstance(v, str) else v)
        else:
            want &= (table[k] >= lo if lo is not None else True) & (table[k] <= hi if hi is not None else True)
            want &= (table["contig"] != "*") | (k != "pos")
    got = ds.sel(**sel)
    for k in table:
        assert (got[k].values == table[k][want]).all(), k
    # the same in steps, and on a shuffled selection
    step = ds
    for k, v in sel.items():
        step = step.sel(contig="chr1").sel({k: v}) if k == "pos" else step.sel({k: v})
    assert step.identical(got) or (step.pos.values == got.pos.values).all()
    mix = np.random.default_rng(0).permutation(ds.sizes["read"])[:2000]
    assert (ds.isel(read=mix).sel(**sel).pos.values == table["pos"][mix][want[mix]]).all()


def test_errors_say_what_is_wrong(ds):
    with pytest.raises(KeyError, match="no sample 'rat'"):
        ds.sel(sample="rat")
    with pytest.raises(KeyError, match="no contig"):
        ds.sel(contig="chr9")
    with pytest.raises(ValueError, match="group must be one of"):
        xr.open_dataset(ds.attrs["source"], engine="seqzarr", group="nope")


def test_region_matches_pysam_fetch(ds, cohort, tmp_path):
    bam = tmp_path / "s04.bam"
    bam.write_bytes(cohort["bams"][4].read_bytes())
    pysam.index(str(bam))
    f = pysam.AlignmentFile(str(bam))
    for a, b in [(1, 1), (5_000, 5_300), (6_995, 7_005), (29_000, 45_000), (59_900, 60_000)]:
        want = [(r.reference_start, r.reference_end, r.cigarstring) for r in f.fetch("chr1", a - 1, b)]
        got = ds.seqzarr.region(f"chr1:{a:,}-{b:,}", sample="s04")
        assert list(zip(got.pos.values, got.end.values, got.cigar.values)) == want


def test_ordinary_xarray_work(ds, table):
    r = ds[["mapq", "qual", "flag"]].sel(contig="chr1", pos=slice(1000, 30_000))
    m = (table["contig"] == "chr1") & (table["pos"] >= 1000) & (table["pos"] <= 30_000)
    n = r.mapq.groupby("sample").count()
    assert list(n.sample.values) == [f"s{i:02}" for i in range(12)] and n.sum() == m.sum()
    assert int(n.sel(sample="s07")) == (m & (table["sample"] == "s07")).sum()
    assert r.isel(read=(r.flag & 16 != 0).values).sizes["read"] == int((r.flag & 16 != 0).sum())
    assert r.isel(read=r.pos > 20_000).sizes["read"] == (m & (table["pos"] > 20_000)).sum()
    assert r.query(read="mapq > 30 and flag < 100").sizes["read"] == int(((r.mapq > 30) & (r.flag < 100)).sum())
    assert r.rename(pos="start", read="row").sel(start=slice(2000, 3000)).start.values.min() >= 2000
    assert r.qual.where(r.qual != 255).mean("read").dims == ("cycle",)
    assert r.qual.isel(read=slice(None, None, -7), cycle=[3, 1]).shape == (-(-m.sum() // 7), 2)
    assert (r.qual.isel(read=slice(None, None, -7)).values == r.qual.values[::-7]).all()
    assert (r.assign(good=r.mapq > 30).good.values == (r.mapq.values > 30)).all()
    one = ds.isel(read=5)
    assert one.seq.dims == ("cycle",) and str(one["sample"].values) == table["sample"][5]
    df = ds[["flag", "cigar", "tag_NM"]].isel(read=slice(0, 50)).seqzarr.to_dataframe()
    assert {"sample", "pos", "cigar"} <= set(df.columns) and len(df) == 50


def test_concat_and_save(ds, tmp_path):
    a, b = ds[["mapq", "seq"]].sel(sample="s01"), ds[["mapq", "seq"]].sel(sample="s08")
    both = xr.concat([a, b], "read")
    assert both.sizes["read"] == a.sizes["read"] + b.sizes["read"]
    assert (both.sel(sample="s08").seq.values == b.seq.values).all()
    a.to_netcdf(tmp_path / "a.nc")
    a.to_zarr(tmp_path / "a.zarr")
    for back in (xr.open_dataset(tmp_path / "a.nc"), xr.open_zarr(tmp_path / "a.zarr")):
        assert (back.seq.values == a.seq.values).all() and (back["sample"].values == "s01").all()


def test_dask_and_pickle(ds):
    pytest.importorskip("dask")
    lazy = xr.open_dataset(ds.attrs["source"], engine="seqzarr", chunks={"read": 1000})
    assert lazy.qual.chunks and float(lazy.mapq.mean()) == float(ds.mapq.mean())
    x = lazy.sel(sample=["s02", "s06"]).qual.sum("cycle").compute(scheduler="processes", num_workers=2)
    assert (x.values == ds.sel(sample=["s02", "s06"]).qual.sum("cycle").values).all()
    y = pickle.loads(pickle.dumps(ds.sel(sample="s03")))
    assert (y.seq.values == ds.sel(sample="s03").seq.values).all()


def test_tags_and_text_match_the_bam(stores, cohort):
    ds = seqzarr.open(stores / "exact.zarr").sel(sample="s06", contig="chr1")
    reads = [r for r in pysam.AlignmentFile(str(cohort["bams"][6]), check_sq=False).fetch(until_eof=True) if not r.is_unmapped]
    for t in ("NM", "AS", "XS"):
        assert ds[f"tag_{t}"].values.tolist() == [r.get_tag(t) for r in reads]
    assert ds.seqzarr.text().values.tolist() == [r.get_forward_sequence() for r in reads]


def test_alleles_match_the_counts_store_and_align_with_other_data(stores, tmp_path):
    a = seqzarr.open(stores / "default.zarr", group="alleles")
    seqzarr.counts(stores / "default.zarr", tmp_path / "c.zarr")
    c = xr.open_zarr(tmp_path / "c.zarr")
    assert (a.pos.values == c.position.values).all()
    assert (a.common_count.values == c.common_count.values).all()
    same = (a.second.values == np.array(list("ACGT"), dtype=object)[c.second.values])
    assert same.mean() > 0.95 and (a.second_count.values[same] == c.second_count.values[same]).all()
    part = a.seqzarr.region("chr1:10,001-40,001", sample=["s10", "s02"])
    i = np.flatnonzero((a.pos.values >= 10_000) & (a.pos.values <= 40_000))
    assert (part.second_count.values == a.second_count.values[i][:, [10, 2]]).all()
    assert a.sel(variant=a.variant.values[7]).pos == a.pos[7]
    # a genotype table with other samples and variants lines up by name
    g = xr.Dataset({"dosage": (("variant", "sample"), np.ones((3, 2)))}, {"variant": [*a.variant.values[[9, 4]], "chr1:1"], "sample": ["s05", "rat9"]})
    x, y = xr.align(a, g, join="inner")
    assert dict(x.sizes) == {"variant": 2, "sample": 1} and (x.variant.values == y.variant.values).all()


def test_groups(stores):
    t = xr.open_datatree(stores / "default.zarr")
    assert set(t.children) == {"reads", "alleles", "coverage"}
    n = t["coverage"].n_reads
    assert seqzarr.open(stores / "default.zarr", group="coverage").seqzarr.region("chr1:1-60,000").sizes["window"] == 1
    assert int(n.sel(sample="s03").sum()) == t["reads"].to_dataset().sel(sample="s03", contig="chr1").sizes["read"]


def test_bases_know_their_genome_position(stores, cohort):
    ds = seqzarr.open(stores / "exact.zarr").sel(sample="s02", contig="1", pos=slice(0, 3e4))  # "1" finds chr1, 3e4 is fine
    reads = [r for r in pysam.AlignmentFile(str(cohort["bams"][2]), check_sq=False).fetch(until_eof=True) if 0 <= r.reference_start <= 30_000]
    assert ds.sizes["read"] == len(reads)
    for i, r in enumerate(reads):
        want = np.array([-1 if p is None else p for p in r.get_reference_positions(full_length=True)])
        assert (ds.ref_pos.values[i] == (want[::-1] if r.is_reverse else want)).all()
    assert ds.sequence.values.tolist() == [r.get_forward_sequence() for r in reads] == ds.seqzarr.text().values.tolist()
    assert ds.reverse.values.tolist() == [r.is_reverse for r in reads]
    assert ds.qual.sel(cycle=slice(10, 19)).sizes["cycle"] == 10


def test_reduced_qualities_say_so(stores):
    assert "lossless" in seqzarr.open(stores / "default.zarr").qual.attrs["note"]
    table = seqzarr.open(stores / "default.zarr").seqzarr.describe()
    assert (table.meaning.str.len() > 5).all() and "lossless" in table.meaning["qual"]
    assert "note" not in seqzarr.open(stores / "exact.zarr").qual.attrs


def test_unsorted_and_mismatched_input(cohort, tmp_path):
    text = cohort["fasta"].read_text().split(">")
    other = tmp_path / "other_order.fa"
    other.write_text(">chrExtra\nACGTACGT\n>" + text[2].rstrip("\n") + "\n>" + text[1])
    ids = []
    for i, (f, kw) in enumerate([(cohort["fasta"], {}), (other, {}), (other, {"embed_reference": False})]):
        seqzarr.convert(tmp_path / f"{i}.zarr", f, cohort["bams"], mode="exact", **kw)
        ds = seqzarr.open(tmp_path / f"{i}.zarr", **({"fasta": str(f)} if kw else {}))
        ids.append(ds.sel(sample="s01").sequence.values.tolist())
    assert ids[0] == ids[1] == ids[2]
    bad = tmp_path / "bad.fa"
    bad.write_text(">chr1\nACGT\n>chrUn\nACGT\n")
    with pytest.raises(RuntimeError, match="another genome version"):
        seqzarr.convert(tmp_path / "x.zarr", bad, cohort["bams"])
    with pysam.AlignmentFile(str(cohort["bams"][0]), check_sq=False) as f:
        reads = list(f.fetch(until_eof=True))
        with pysam.AlignmentFile(str(tmp_path / "u.bam"), "wb", template=f) as o:
            for r in reads[::-1]:
                o.write(r)
    with pytest.raises(RuntimeError, match="not sorted"):
        seqzarr.convert(tmp_path / "x.zarr", cohort["fasta"], [tmp_path / "u.bam"], mode="exact")
