"""Genomes that are kept under a name, and recognising them from reads."""
import gzip
import json

import numpy as np
import pytest
import xarray as xr

import seqzarr
from webserver import Server

FLIP = str.maketrans("ACGT", "TGCA")


@pytest.fixture(scope="module")
def species():
    """Two genomes that share a quarter of their sequence, and one that is related to neither."""
    rng = np.random.default_rng(4)
    text = lambda n: "".join(rng.choice(list("ACGT"), n))
    shared = text(500_000)
    return {"rat": shared + text(1_500_000), "mouse": shared + text(1_500_000), "frog": text(2_000_000)}


def fasta(path, seq):
    half = len(seq) // 2
    lines = lambda s: "\n".join(s[i:i + 80] for i in range(0, len(s), 80))
    # lower case marks repeats, and must not matter
    path.write_text(f">chr1 First contig\n{lines(seq[:half].lower())}\n>chr2\n{lines(seq[half:])}\n")
    return path


def fastq(path, seq, reads=20_000):
    rng = np.random.default_rng(len(path.name))
    out = []
    for i, p in enumerate(rng.integers(0, len(seq) - 100, reads)):
        s = seq[p:p + 100]
        s = s.translate(FLIP)[::-1] if i % 2 else s
        out.append(f"@r{i}\n{s}\n+\n{'F' * 100}\n")
    path.write_bytes(gzip.compress("".join(out).encode()))
    return path


@pytest.fixture
def home(species, tmp_path, monkeypatch):
    monkeypatch.setenv("SEQZARR_GENOMES", str(tmp_path / "genomes"))
    for name in ("rat", "mouse"):
        seqzarr.add_genome(name, fasta(tmp_path / f"{name}.fa", species[name]))
    return tmp_path


def facts(store):
    return json.loads((store / "zarr.json").read_text())["attributes"]["seqzarr"]


def test_names_work_like_files(home, species):
    g = seqzarr.genomes()
    assert list(g.index) == ["mouse", "rat"] and set(g.bases) == {2_000_000} and set(g.contigs) == {2}
    reads = {"a": fastq(home / "a.fq.gz", species["rat"])}
    seqzarr.ingest(home / "file.zarr", home / "rat.fa", reads, mode="exact")
    seqzarr.ingest(home / "name.zarr", "rat", reads, mode="exact")
    seqzarr.ingest(home / "auto.zarr", None, reads, mode="exact")
    ids = {facts(home / f"{x}.zarr")["integrity"]["content_id"] for x in ("file", "name", "auto")}
    assert len(ids) == 1
    assert facts(home / "file.zarr")["genome"] is None and facts(home / "name.zarr")["genome"]["chosen"] == "by name"
    found = facts(home / "auto.zarr")["genome"]
    assert found["name"] == "rat" and found["found"] > 0.95 and found["next"]["name"] == "mouse" and found["next"]["found"] < 0.4
    assert xr.open_dataset(home / "auto.zarr").seqzarr.info()["genome"] == "rat, from the reads"
    # a store without its genome accepts the name too
    seqzarr.ingest(home / "ext.zarr", "rat", reads, mode="exact", embed_reference=False)
    seqzarr.export(home / "ext.zarr", home / "a.bam", "a", reference="rat")


def test_only_clear_cases_are_chosen(home, species, capfd):
    rat, mouse, frog = (fastq(home / f"{x}.fq", species[x]) for x in ("rat", "mouse", "frog"))
    few = fastq(home / "few.fq", species["rat"], reads=3)
    share = seqzarr.guess_genome([rat, frog])
    assert share.loc[str(rat), "rat"] > 0.95 and share.loc[str(frog)].max() < 0.05
    for reads, why in (({"f": frog}, "cannot tell which genome the reads are from: f"), ({"x": few}, "x .too few reads"),
                       ({"r": rat, "m": mouse}, "sample r looks like rat and sample m like mouse")):
        with pytest.raises(RuntimeError, match=why):
            seqzarr.ingest(home / "x.zarr", "auto", reads)
        assert not (home / "x.zarr").exists()
    capfd.readouterr()
    seqzarr.ingest(home / "x.zarr", "auto", {"f": frog, "r": rat})  # one clear sample decides, and the other is named
    assert "warning: not clearly from rat: f (" in capfd.readouterr().err
    seqzarr.add_genome("rat_again", home / "rat.fa")
    with pytest.raises(RuntimeError, match="rat.* 100%, rat.* 100%"):
        seqzarr.ingest(home / "y.zarr", "auto", {"r": rat})


def test_adding_and_removing(home):
    with pytest.raises(RuntimeError, match="there is a genome rat already"):
        seqzarr.add_genome("rat", home / "mouse.fa")
    for name in ("auto", "a/b", "../x", ""):
        with pytest.raises(RuntimeError, match="cannot be the name of a genome"):
            seqzarr.add_genome(name, home / "rat.fa")
    (home / "bad.fa").write_text("no fasta")
    with pytest.raises(RuntimeError, match="is not a FASTA file"):
        seqzarr.add_genome("bad", home / "bad.fa")
    seqzarr.remove_genome("rat")
    assert list(seqzarr.genomes().index) == ["mouse"] and not list((home / "genomes").glob("rat*"))
    with pytest.raises(RuntimeError, match="rat is neither a file nor the name of a genome on this computer .mouse."):
        seqzarr.ingest(home / "x.zarr", "rat", {"a": home / "rat.fa"})
    seqzarr.remove_genome("mouse")
    with pytest.raises(RuntimeError, match="no genome is kept on this computer yet"):
        seqzarr.ingest(home / "x.zarr", "auto", {"a": home / "rat.fa"})
    assert seqzarr.genomes().empty


def test_gzip_and_links(home, species):
    (home / "web").mkdir()
    (home / "web" / "frog.fa.gz").write_bytes(gzip.compress(fasta(home / "frog.fa", species["frog"]).read_bytes()))
    web = Server(home / "web")
    seqzarr.add_genome("frog", f"{web.url}/frog.fa.gz")
    web.stop()
    assert seqzarr.genomes().loc["frog", "bases"] == 2_000_000
    assert seqzarr.guess_genome(fastq(home / "f.fq", species["frog"])).iloc[0].idxmax() == "frog"
