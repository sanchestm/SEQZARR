"""Protein FASTA in a store: the same text back, next to reads or alone, locally and behind a link."""
import gzip
import json
import pickle

import numpy as np
import pytest
import xarray as xr
from webserver import Server

import seqzarr

AMINO = np.array(list("ACDEFGHIKLMNPQRSTVWY"))


def simulate():
    """Families of similar proteins, with some small letters and every special letter: [(name, description, sequence)]."""
    rng = np.random.default_rng(3)
    out = []
    for f in range(60):
        base = rng.choice(AMINO, rng.integers(1, 900))
        for k in range(rng.integers(1, 12)):
            s = base.copy()
            change = rng.random(len(s)) < 0.04
            s[change] = rng.choice(AMINO, change.sum())
            a, b = np.sort(rng.integers(0, len(s) + 1, 2))
            text = "".join(s if k % 3 else np.delete(s, slice(a, min(b, a + 30))))
            if k % 4 == 1:
                text = text[:a] + text[a:b].lower() + text[b:]
            out.append((f"NP_{f}.{k}", "" if k == 2 else f"protein {f} isoform X{k} [Rattus norvegicus]", text))
    out += [("letters", "", "ACDEFGHIKLMNPQRSTVWYBZXUOJ*-"), ("empty", "nothing", ""), ("small", "", "mk"), ("last", "", "M")]
    return out


def write(path, recs, width=60, end="\n"):
    text = "".join(f">{n}{' ' + d if d else ''}{end}" + "".join(s[i:i + width] + end for i in range(0, len(s), width)) for n, d, s in recs)
    path.write_bytes(gzip.compress(text.encode()) if path.suffix == ".gz" else text.encode())
    return path


@pytest.fixture(scope="module")
def recs():
    return simulate()


@pytest.fixture(scope="module")
def fasta(recs, tmp_path_factory):
    return write(tmp_path_factory.mktemp("fa") / "p.fa", recs)


@pytest.fixture(scope="module")
def store(fasta, tmp_path_factory):
    p = tmp_path_factory.mktemp("proteins") / "p.zarr"
    seqzarr.add_proteins(p, fasta)
    return p


@pytest.fixture(scope="module")
def reads(cohort, tmp_path_factory):
    p = tmp_path_factory.mktemp("reads") / "r.zarr"
    seqzarr.convert(p, cohort["fasta"], cohort["bams"], mode="lossless")
    return p


def same(ds, recs):
    assert ds.protein.values.tolist() == [r[0] for r in recs]
    assert ds.description.values.tolist() == [r[1] for r in recs]
    assert ds.sequence.values.tolist() == [r[2] for r in recs]
    assert ds.length.values.tolist() == [len(r[2]) for r in recs]


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
@pytest.mark.parametrize("name", ["p.fa", "p.fa.gz"])
def test_same_text_back(recs, tmp_path, profile, name):
    fa = write(tmp_path / name, recs)
    seqzarr.add_proteins(tmp_path / "p.zarr", fa, profile=profile)
    seqzarr.export_proteins(tmp_path / "p.zarr", tmp_path / "back.fa")
    assert (tmp_path / "back.fa").read_bytes() == write(tmp_path / "plain.fa", recs).read_bytes()
    same(xr.open_dataset(tmp_path / "p.zarr"), recs)
    seqzarr.check(tmp_path / "p.zarr")


def test_windows_line_ends(recs, tmp_path):
    seqzarr.add_proteins(tmp_path / "p.zarr", write(tmp_path / "p.fa", recs, end="\r\n"))
    same(seqzarr.open(tmp_path / "p.zarr"), recs)


def test_selection(store, recs):
    ds = seqzarr.open(store)
    assert ds.sequence.sel(protein="NP_5.0").item() == next(r[2] for r in recs if r[0] == "NP_5.0")
    pick = [40, 3, 3, len(recs) - 1, 0]
    assert ds.sequence.isel(protein=pick).values.tolist() == [recs[i][2] for i in pick]
    assert ds.description.isel(protein=slice(1, 30, 7)).values.tolist() == [r[1] for r in recs[1:30:7]]
    long = ds.sel(protein=ds.length > 500)
    assert long.sequence.values.tolist() == [r[2] for r in recs if len(r[2]) > 500]
    assert ds.sequence.isel(protein=[]).values.tolist() == []
    assert ds.sequence.isel(protein=ds.description.str.contains("isoform X3").values).size == sum("isoform X3" in r[1] for r in recs)
    same(pickle.loads(pickle.dumps(ds)), recs)
    same(xr.open_dataset(store, chunks={}).compute(), recs)
    assert "amino acids" in ds.seqzarr.describe().loc["sequence", "meaning"]


def test_find_peptide(store, recs):
    for q in (recs[20][2][:9], recs[20][2][:9].lower(), "ZXUOJ", "M", "WWWWWWWWWW"):
        want = [(n, i) for n, _, s in recs for i in range(len(s)) if s.upper().startswith(q.upper(), i)]
        got = seqzarr.find_peptide(store, q)
        assert list(zip(got.id, got.position)) == want
    with pytest.raises(RuntimeError, match="not an amino acid"):
        seqzarr.find_peptide(store, "MK1")


def test_next_to_reads(reads, fasta, recs, tmp_path, cohort):
    """Adding proteins changes no file of the reads, and gives what converting both at once gives."""
    import shutil
    both = tmp_path / "both.zarr"
    shutil.copytree(reads, both)
    seqzarr.add_proteins(both, fasta)
    for f in reads.rglob("*"):
        if f.is_file() and f != reads / "zarr.json":
            assert (both / f.relative_to(reads)).read_bytes() == f.read_bytes()
    old, new = (json.loads((p / "zarr.json").read_text()) for p in (reads, both))
    assert old["attributes"]["seqzarr"]["integrity"]["content_id"] == new["attributes"]["seqzarr"]["integrity"]["content_id"]
    xr.testing.assert_identical(xr.open_dataset(reads).drop_attrs().load(), xr.open_dataset(both).drop_attrs().load())
    same(xr.open_dataset(both, group="proteins"), recs)
    assert set(xr.open_datatree(both).children) == {"reads", "coverage", "proteins"}
    seqzarr.check(both)
    at_once = tmp_path / "once.zarr"
    seqzarr.convert(at_once, cohort["fasta"], cohort["bams"], mode="lossless", proteins=fasta)
    files = {f.relative_to(both) for f in both.rglob("*") if f.is_file()}
    assert files == {f.relative_to(at_once) for f in at_once.rglob("*") if f.is_file()}
    assert all((both / f).read_bytes() == (at_once / f).read_bytes() for f in files)


def test_nothing_is_lost_on_errors(reads, store, fasta, tmp_path, cohort):
    import shutil
    both = tmp_path / "both.zarr"
    shutil.copytree(reads, both)
    before = (both / "zarr.json").read_bytes()
    bad = tmp_path / "bad.fa"
    bad.write_text(">a\nMK1\n")
    with pytest.raises(RuntimeError, match="a: '1' is not an amino acid"):
        seqzarr.add_proteins(both, bad)
    assert (both / "zarr.json").read_bytes() == before and not (both / "proteins").exists()
    with pytest.raises(RuntimeError, match="not an amino acid"):  # noticed before the reads are converted
        seqzarr.convert(tmp_path / "new.zarr", cohort["fasta"], cohort["bams"], proteins=bad)
    assert not (tmp_path / "new.zarr").exists()
    (both / "proteins").mkdir()  # somebody else's
    (both / "proteins" / "notes.txt").write_text("keep")
    with pytest.raises(RuntimeError, match="not part of the store"):
        seqzarr.add_proteins(both, fasta)
    assert (both / "proteins" / "notes.txt").read_text() == "keep"
    (both / "proteins" / "notes.txt").unlink()
    (both / "proteins" / "residue").mkdir()  # left by an interrupted run
    (both / "proteins" / "residue" / "half").write_text("x")
    seqzarr.add_proteins(both, fasta)
    assert not (both / "proteins" / "residue" / "half").exists()
    inside = both / "p.fa"
    shutil.copy(fasta, inside)
    with pytest.raises(RuntimeError, match="is an input"):
        seqzarr.add_proteins(both, inside)
    inside.unlink()
    with pytest.raises(RuntimeError, match="already holds proteins"):
        seqzarr.add_proteins(both, fasta)
    (tmp_path / "mine").mkdir()
    (tmp_path / "mine" / "notes.txt").write_text("keep")
    with pytest.raises(RuntimeError, match="not a SeqZarr store"):
        seqzarr.add_proteins(tmp_path / "mine", fasta)
    with pytest.raises(RuntimeError, match="holds no proteins"):
        seqzarr.open(reads, "proteins")
    with pytest.raises(ValueError, match="open the group 'proteins'"):
        seqzarr.open(store, "reads")


def test_with_appended_samples(cohort, fasta, recs, tmp_path):
    """Proteins and appended samples do not get in each other's way, whichever comes first."""
    import shutil
    bams = cohort["bams"]
    start, a, b = (tmp_path / f"{n}.zarr" for n in ("start", "a", "b"))
    seqzarr.convert(start, cohort["fasta"], bams[:5], mode="lossless")
    shutil.copytree(start, a)
    shutil.copytree(start, b)
    seqzarr.add_proteins(a, fasta)  # proteins, samples, samples
    seqzarr.append(a, bams[5:9])
    seqzarr.append(a, bams[9:])
    seqzarr.append(b, bams[5:9])  # samples, proteins, samples
    before = {f: f.read_bytes() for f in b.rglob("*") if f.is_file() and f != b / "zarr.json"}
    seqzarr.add_proteins(b, fasta)
    assert all(f.read_bytes() == x for f, x in before.items())
    seqzarr.append(b, bams[9:])
    shutil.copytree(start, tmp_path / "plain.zarr")
    seqzarr.append(tmp_path / "plain.zarr", bams[5:9])
    seqzarr.append(tmp_path / "plain.zarr", bams[9:])
    plain = seqzarr.open(tmp_path / "plain.zarr")
    for p in (a, b):
        same(seqzarr.open(p, "proteins"), recs)
        ds = seqzarr.open(p)
        assert ds.attrs["content_id"] == plain.attrs["content_id"]
        xr.testing.assert_identical(ds.drop_attrs().load(), plain.drop_attrs().load())
        assert set(xr.open_datatree(p).children) >= {"reads", "coverage", "proteins"}
        seqzarr.check(p)
        seqzarr.pack(p, p.with_suffix(".zarr.zip"))
        same(seqzarr.open(p.with_suffix(".zarr.zip"), "proteins"), recs)
        with pytest.raises(RuntimeError, match="already holds proteins"):
            seqzarr.add_proteins(p, fasta)
    files = {f.relative_to(a) for f in a.rglob("*") if f.is_file()}
    assert files == {f.relative_to(b) for f in b.rglob("*") if f.is_file()}
    assert all((a / f).read_bytes() == (b / f).read_bytes() for f in files if f.name != "zarr.json" or len(f.parts) > 1)
    server = Server(tmp_path)
    try:
        same(seqzarr.open(f"{server.url}/a.zarr", "proteins"), recs)
        assert seqzarr.open(f"{server.url}/a.zarr").sizes["read"] == plain.sizes["read"]
    finally:
        server.stop()
    # a saved selection of reads leaves the proteins out, and says so
    part = seqzarr.open(a).isel(read=slice(0, 50)).seqzarr.download(tmp_path / "part.zarr", progress=False)
    assert part.sizes["read"] == 50 and not (tmp_path / "part.zarr" / "proteins").exists()
    with pytest.raises(RuntimeError, match="holds no proteins"):
        seqzarr.open(tmp_path / "part.zarr", "proteins")
    with pytest.raises(RuntimeError, match="saved selection"):
        seqzarr.add_proteins(tmp_path / "part.zarr", fasta)
    # damage is found
    f = next((a / "proteins" / "residue" / "c").iterdir())
    f.write_bytes(f.read_bytes()[:-1] + b"x")
    with pytest.raises(RuntimeError):
        seqzarr.check(a)


def test_samples_need_reads(store, cohort):
    with pytest.raises(RuntimeError, match="holds only proteins"):
        seqzarr.append(store, cohort["bams"][0])


def test_over_a_link(store, recs, tmp_path):
    seqzarr.pack(store, store.parent / "p.zarr.zip")
    same(seqzarr.open(store.parent / "p.zarr.zip"), recs)
    server = Server(store.parent)
    try:
        for name in ("p.zarr", "p.zarr.zip"):
            ds = seqzarr.open(f"{server.url}/{name}")
            assert ds.sequence.isel(protein=[7, 200]).values.tolist() == [recs[7][2], recs[200][2]]
            same(ds, recs)
        assert len(seqzarr.find_peptide(f"{server.url}/p.zarr", "ZXUOJ")) == 1
    finally:
        server.stop()


def test_plain_zarr(store, recs):
    """The stored arrays open without the view."""
    z = xr.open_zarr(store, group="proteins")
    assert z.length.values.tolist() == [len(r[2]) for r in recs]
