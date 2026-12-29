"""Input that older versions refused: ambiguous bases, unsorted BAMs and very long genomes."""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pysam
import pytest
import xarray as xr

import seqzarr
from test_labels import LANES, READ, arrays, labelled
from test_roundtrip import records

CODES = "RYSWKMBDHV"
OTHER_STRAND = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


@pytest.fixture(scope="module")
def unsure(tmp_path_factory):
    """A deep sample where some bases are ambiguous, and where each of them is."""
    d = tmp_path_factory.mktemp("unsure")
    labelled(d / "plain.bam", d / "ref.fa", LANES[:1], pairs=6000, odd=False)
    rng = np.random.default_rng(5)
    with pysam.AlignmentFile(str(d / "plain.bam")) as f, pysam.AlignmentFile(str(d / "a.bam"), "wb", template=f) as o:
        for i, r in enumerate(f):
            if i % 50 == 0:
                s, q = list(r.query_sequence), r.query_qualities
                for k in rng.choice(READ, 1 + i % 3, replace=False):
                    s[k] = CODES[rng.integers(len(CODES))] if rng.random() < 0.8 else "N"
                r.query_sequence, r.query_qualities = "".join(s), q
            o.write(r)
    return d / "ref.fa", d / "a.bam"


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_ambiguous_bases_return_exactly(unsure, tmp_path, profile):
    fasta, bam = unsure
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam, mode="exact", profile=profile, window=7000)
    seqzarr.verify(tmp_path / "x.zarr", [bam])
    assert "ambiguous/code" in arrays(tmp_path / "x.zarr")


def test_ambiguous_bases_in_the_default_store(unsure, tmp_path):
    fasta, bam = unsure
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam)
    ds = xr.open_dataset(tmp_path / "x.zarr")
    text = ds.sequence.values
    bits = dict(zip("ACGTRYSWKMBDHVN", (1, 2, 4, 8, 5, 10, 6, 9, 12, 3, 14, 13, 11, 7, 15)))
    genome = fasta.read_text().split("\n")[1]
    seqzarr.export(tmp_path / "x.zarr", tmp_path / "now.bam", "a")
    seqzarr.export(tmp_path / "x.zarr", tmp_path / "before.bam", "a", original=True)
    fixed = kept = 0
    with pysam.AlignmentFile(str(bam)) as f, pysam.AlignmentFile(str(tmp_path / "now.bam")) as g, pysam.AlignmentFile(str(tmp_path / "before.bam")) as h:
        for i, (a, b, c) in enumerate(zip(f, g, h)):
            assert c.query_sequence == a.query_sequence
            assert text[i] == (b.query_sequence.translate(OTHER_STRAND)[::-1] if b.is_reverse else b.query_sequence)
            for x, y, r in zip(a.query_sequence, b.query_sequence, genome[a.reference_start:]):
                if x != y:
                    assert y == r and bits[x] & bits[r]
                    fixed += 1
                elif x not in "ACGT":
                    kept += 1
                    assert x != "N" or i < 200 or i > 11_800
    assert fixed > 50 and kept > 20
    assert set(np.unique(ds.seq.values)) == {0, 1, 2, 3, 4}


def test_ambiguous_bases_in_part_of_a_store(unsure, tmp_path):
    fasta, bam = unsure
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam, mode="exact")
    part = seqzarr.open(tmp_path / "x.zarr").sel(sample="a", contig="chr1", pos=slice(10_000, 19_999))
    text = list(part.sequence.values)
    part.seqzarr.download(tmp_path / "part.zarr", bam=True, progress=False).seqzarr.to_bam(tmp_path / "part.bam")
    part[["sequence"]].seqzarr.download(tmp_path / "text.zarr", progress=False)
    assert list(seqzarr.open(tmp_path / "text.zarr").sequence.values) == text
    assert records(tmp_path / "part.bam") == [r for r in records(bam) if 10_000 < int(r.split("\t")[3]) <= 20_000]
    assert list(seqzarr.open(tmp_path / "part.zarr").sequence.values) == text and any(set(t) & set(CODES) for t in text)


def test_ambiguous_bases_in_fastq(unsure, tmp_path):
    fasta, bam = unsure
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam, mode="exact")
    seqzarr.to_fastq(tmp_path / "x.zarr", "a", tmp_path / "1.fq", tmp_path / "2.fq")
    lines = (tmp_path / "1.fq").read_text().split("\n")
    lines[1] = lines[1][:9] + "." + lines[1][10:]
    (tmp_path / "1.fq").write_text("\n".join(lines))
    seqzarr.ingest(tmp_path / "y.zarr", fasta, {"a": (tmp_path / "1.fq", tmp_path / "2.fq")}, mode="exact")
    seqzarr.to_fastq(tmp_path / "y.zarr", "a", tmp_path / "3.fq", tmp_path / "4.fq")
    reads = lambda p, skip=0: sorted((tmp_path / p).read_text().replace("\n@", "\n\n@").split("\n\n"))
    want = (tmp_path / "1.fq").read_text().replace(lines[1], lines[1].replace(".", "N"))
    (tmp_path / "1.fq").write_text(want)
    assert reads("1.fq") == reads("3.fq") and reads("2.fq") == reads("4.fq")
    lines[1] = "X" + lines[1][1:]
    (tmp_path / "1.fq").write_text("\n".join(lines))
    with pytest.raises(RuntimeError, match="'X' in a FASTQ file is not a base"):
        seqzarr.ingest(tmp_path / "y.zarr", fasta, {"a": (tmp_path / "1.fq", tmp_path / "2.fq")})


@pytest.mark.skipif("SEQZARR_BIG_TESTS" not in os.environ, reason="needs 10 GB of memory; set SEQZARR_BIG_TESTS=1")
def test_a_genome_of_more_than_32_bits(tmp_path):
    """Reads on a contig beyond 4.29 Gb: FASTQ import, variable sites, allele counts, export and conversion."""
    rng = np.random.default_rng(3)
    genome = "".join(rng.choice(list("ACGT"), 60_000))
    with open(tmp_path / "ref.fa", "w") as f:
        for i in range(3):
            f.write(f">empty{i}\n")
            for _ in range(150):
                f.write("N" * 10_000_000 + "\n")
        f.write(f">last\n{genome}\n")
    other = genome[:30_000] + ("A" if genome[30_000] != "A" else "C") + genome[30_001:]
    mate = lambda s: s.translate(OTHER_STRAND)[::-1]
    fastqs = {}
    for k, sample in enumerate("ab"):
        fastqs[sample] = tmp_path / f"{sample}1.fq", tmp_path / f"{sample}2.fq"
        with open(fastqs[sample][0], "w") as x, open(fastqs[sample][1], "w") as y:
            for i, p in enumerate(rng.integers(0, 59_600, 6000)):
                g = other if k and i % 2 else genome
                x.write(f"@r{i}\n{g[p:p + 100]}\n+\n{'F' * 100}\n")
                y.write(f"@r{i}\n{mate(g[p + 200:p + 300])}\n+\n{'F' * 100}\n")
    run = "import seqzarr, sys; a = sys.argv; "  # each step in a process of its own, to give the memory back
    step = lambda code, *a: subprocess.run([sys.executable, "-c", run + code, *map(str, a)], check=True)
    step("seqzarr.ingest(a[1], a[2], {'a': a[3:5], 'b': a[5:7]}, qual='auto', correct=True)", tmp_path / "x.zarr", tmp_path / "ref.fa", *fastqs["a"], *fastqs["b"])
    step("seqzarr.export(a[1], a[2])", tmp_path / "x.zarr", tmp_path / "bams")
    step("seqzarr.convert(a[1], a[2], [a[3], a[4]], qual='auto', correct=True, embed_reference=False)", tmp_path / "y.zarr", tmp_path / "ref.fa", tmp_path / "bams/a.bam", tmp_path / "bams/b.bam")
    ds = xr.open_dataset(tmp_path / "x.zarr")
    assert (ds.mapq.values == 60).mean() > 0.99
    r = ds.sel(contig="last", pos=slice(29_950, 29_980))
    assert r.sizes["read"] > 8 and all(s in (genome + other + mate(genome) + mate(other)) for s in r.sequence.values)
    n = xr.open_dataset(tmp_path / "x.zarr", group="alleles")
    assert list(n.variant.values) == ["last:30001"] and n.second_count.values[0, 0] == 0 and n.second_count.values[0, 1] > 5
    assert n.reference.item() == genome[30_000]


def shuffled(bam, out, order=None, seed=1):
    """The same reads in another order; those at one position keep theirs."""
    with pysam.AlignmentFile(str(bam)) as f:
        head, reads = f.header.to_dict(), list(f)
    head["HD"] = {"VN": "1.6", **({"SO": order} if order else {})}
    if order == "queryname":
        reads.sort(key=lambda r: r.query_name)
    else:
        by_position = {}
        for r in reads:
            by_position.setdefault(r.reference_start, []).append(r)
        keys = list(by_position)
        np.random.default_rng(seed).shuffle(keys)
        reads = [r for k in keys for r in by_position[k]]
    with pysam.AlignmentFile(str(out), "wb", header=head) as o:
        for r in reads:
            o.write(pysam.AlignedSegment.from_dict(r.to_dict(), o.header))
    return out


@pytest.mark.parametrize("sort_mb", [1, 512])
def test_unsorted_bams_are_sorted_and_named(tmp_path, capfd, sort_mb, monkeypatch):
    (tmp_path / "in two").mkdir()
    fasta, good = tmp_path / "ref.fa", labelled(tmp_path / "good.bam", tmp_path / "ref.fa", LANES)
    bad = labelled(tmp_path / "x.bam", fasta, LANES, seed=8)
    bad = [shuffled(bad, tmp_path / "in two" / "b.bam"), shuffled(bad, tmp_path / "c.bam", "queryname")]
    with pytest.raises(RuntimeError) as e:
        seqzarr.convert(tmp_path / "x.zarr", fasta, [good, *bad], mode="exact")
    assert not (tmp_path / "x.zarr").exists()
    message = str(e.value)
    capfd.readouterr()
    seqzarr.convert(tmp_path / "x.zarr", fasta, [good, *bad], mode="lossless", sort_mb=sort_mb)
    note = capfd.readouterr().err
    for t in (message, note):
        assert "2 of 3 BAM files are not sorted" in t and "good.bam" not in t
        assert f"samtools sort -@ 4 -o sorted/b.bam \"{bad[0]}\"" in t and f"samtools sort -@ 4 -o sorted/c.bam {bad[1]}" in t
    assert "extra time" in note
    assert not [p for p in tmp_path.iterdir() if ".tmp-" in p.name]
    seqzarr.convert(tmp_path / "y.zarr", fasta, tmp_path / "x.bam", mode="lossless")
    seqzarr.export(tmp_path / "y.zarr", tmp_path / "want.bam", "x")
    seqzarr.export(tmp_path / "x.zarr", tmp_path / "back")
    # everything but the row numbers, which stand in for the names here
    cut = lambda p: sorted(r.split("\t", 1)[1] for r in records(p))
    assert cut(tmp_path / "back" / "b.bam") == cut(tmp_path / "back" / "c.bam") == cut(tmp_path / "want.bam")
    with pysam.AlignmentFile(str(tmp_path / "back" / "c.bam")) as f:
        assert f.header["HD"]["SO"] == "coordinate"


def test_disorder_far_into_a_file_names_it(tmp_path):
    bam = labelled(tmp_path / "x.bam", tmp_path / "ref.fa", LANES[:1], pairs=3000)
    with pysam.AlignmentFile(str(bam)) as f, pysam.AlignmentFile(str(tmp_path / "late.bam"), "wb", template=f) as o:
        reads = list(f)
        for r in reads[:4000] + reads[4500:] + reads[4000:4500]:
            o.write(r)
    with pytest.raises(RuntimeError, match=r"late.bam looks sorted(.|\n)*samtools sort -@ 4 -o sorted/late.bam"):
        seqzarr.convert(tmp_path / "x.zarr", tmp_path / "ref.fa", tmp_path / "late.bam")
