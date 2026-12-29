"""Many reads without a position: they are handled in pieces, and nothing about the store shows it."""
import numpy as np
import pysam
import pytest

import seqzarr
from test_roundtrip import records

PIECE = 65536  # reads of one sample that are encoded together


def write(path, template, n, rng, mates_apart=False):
    """The reads of `template`, then n unplaced ones: pairs side by side, single reads, and mates far apart if asked."""
    with pysam.AlignmentFile(str(template)) as f, pysam.AlignmentFile(str(path), "wb", template=f) as o:
        for r in f:
            if r.reference_id >= 0:
                o.write(r)
        text = "".join(rng.choice(list("ACGT"), 4000))
        out, i = [], 0
        while len(out) < n:
            name = f"A00111:245:HGK:1:1101:{i}:{i % 977}"
            flags = [4] if i % 7 == 0 else [77, 141]
            for k in flags:
                a = pysam.AlignedSegment(f.header)
                at = (i * 31 + k) % 3900
                a.query_name, a.flag, a.query_sequence = name, k, text[at:at + 60]
                a.query_qualities = pysam.qualitystring_to_array("F" * 60)
                a.set_tags([("XY", i % 5)])
                out.append(a)
            i += 1
        if mates_apart:
            firsts, others = [r for r in out if r.flag == 77], [r for r in out if r.flag != 77]
            out = firsts + others
        for r in out:
            o.write(r)
    return path


@pytest.mark.parametrize("profile", ["fast", "archive", "open"])
def test_many_reads_without_a_position(cohort, tmp_path, profile):
    rng = np.random.default_rng(3)
    counts = [10, 2 * PIECE + 500, 0, PIECE, 300_000]
    bams = [write(tmp_path / f"u{i}.bam", cohort["bams"][i], n, rng) for i, n in enumerate(counts)]
    bams.append(write(tmp_path / "apart.bam", cohort["bams"][5], PIECE + 9000, rng, mates_apart=True))
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, cohort["fasta"], bams, mode="exact", profile=profile)
    seqzarr.verify(store, bams)
    ds = seqzarr.open(store)
    for i, n in enumerate(counts):
        there = ds.sel(sample=f"u{i}", contig="*").sizes["read"]
        assert n <= there <= n + 1
    if profile != "fast":
        return
    seqzarr.export(store, tmp_path / "u1.out.bam", "u1")
    assert records(tmp_path / "u1.out.bam") == records(bams[1])
    # the last reads of a piece and the first of the next one
    r = ds.sel(sample="u1", contig="*").isel(read=slice(PIECE - 3, PIECE + 3))
    with pysam.AlignmentFile(str(bams[1])) as f:
        want = [x.query_sequence for x in f if x.reference_id < 0][PIECE - 3:PIECE + 3]
    assert r.sequence.values.tolist() == want
    seqzarr.convert(tmp_path / "y.zarr", cohort["fasta"], bams[:2], mode="lossless")
    seqzarr.append(tmp_path / "y.zarr", bams[2:])
    a = seqzarr.open(tmp_path / "y.zarr")
    assert (a.sel(sample="u4").seq.values == ds.sel(sample="u4").seq.values).all()
