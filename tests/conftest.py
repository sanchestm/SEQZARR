"""A small simulated cohort: 12 samples at 1.5x over a 60 kb genome, with SNPs, small indels and sequencing errors."""
import numpy as np
import pysam
import pytest

GENOME, SAMPLES, LENGTH = 60_000, 12, 90


@pytest.fixture(scope="session")
def cohort(tmp_path_factory):
    return simulate(tmp_path_factory.mktemp("cohort"))


@pytest.fixture(scope="session", params=["paired", "single"])
def gbs_cohort(tmp_path_factory, request):
    """Like ddGBS: every read starts at one of 60 restriction sites, so reads pile up on equal positions."""
    return simulate(tmp_path_factory.mktemp("gbs"), cut_sites=60, single=request.param == "single")


def simulate(d, cut_sites=0, single=False):
    rng = np.random.default_rng(7)
    ref = rng.choice(list("ACGT"), GENOME)
    fasta = d / "ref.fa"
    text = "".join(ref)
    fasta.write_text(">chr1 test\n" + "\n".join(text[i:i + 70] for i in range(0, GENOME, 70)) + "\n>chrUn\n" + "ACGT" * 50 + "\n")
    sites = np.sort(rng.choice(np.arange(200, GENOME - 200), 100, replace=False))
    alt = {int(p): rng.choice([b for b in "ACGT" if b != ref[p]]) for p in sites}
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": GENOME}, {"SN": "chrUn", "LN": 200}]}
    cuts = np.sort(rng.integers(0, GENOME - 500, cut_sites))
    inserts = rng.integers(100, 390, max(cut_sites, 1))
    bams = []
    for s in range(SAMPLES):
        path = d / f"s{s:02}.bam"
        carried = {p: b for p, b in alt.items() if rng.random() < 0.4}
        reads = []
        for f in range(int(1.5 * GENOME / LENGTH / 2)):
            start = int(rng.integers(0, GENOME - 500))
            other = start + int(rng.integers(100, 390))
            if cut_sites:
                k = int(rng.integers(cut_sites))
                start, other = int(cuts[k]), int(cuts[k] + inserts[k])
            first_is_left = rng.random() < 0.5
            name = f"A00111:245:HGK:{s % 4 + 1}:{1101 + f % 7}:{f * 13 + 5}:{f * 7 + 1}"
            for left, pos in ((True, start), (False, other)):
                a = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(header))
                bases = [carried.get(pos + i, ref[pos + i]) for i in range(LENGTH + 2)]
                cigar, md, nm = [(0, LENGTH)], None, 0
                if rng.random() < 0.02:  # a 2-base deletion
                    bases = bases[:40] + bases[42:]
                    cigar = [(0, 40), (2, 2), (0, LENGTH - 40)]
                bases = bases[:LENGTH]
                qual = rng.choice([11, 25, 37], LENGTH, p=[0.03, 0.07, 0.9])
                for i in np.flatnonzero(rng.random(LENGTH) < 10 ** (-qual / 10.0)):
                    bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
                a.query_name, a.query_sequence, a.query_qualities = name, "".join(bases), pysam.qualitystring_to_array("".join(chr(q + 33) for q in qual))
                a.reference_id, a.reference_start, a.mapping_quality, a.cigartuples = 0, pos, 60, cigar
                a.next_reference_id, a.next_reference_start = 0, other if left else start
                a.flag = 1 | 2 | (32 if left else 16) | (64 if left == first_is_left else 128)
                end = other + LENGTH - start
                a.template_length = end if left else -end
                if single:
                    a.flag, a.template_length = 0 if left else 16, 0
                    a.next_reference_id = a.next_reference_start = -1
                    a.query_name = name + str(int(left))
                md, nm = _md(ref, pos, bases, cigar)
                a.set_tags([("NM", nm), ("MD", md), ("AS", LENGTH - 5 * nm), ("XS", int(rng.integers(0, 30)))])
                reads.append(a)
        reads.sort(key=lambda a: a.reference_start)
        lost = pysam.AlignedSegment(pysam.AlignmentHeader.from_dict(header))
        lost.query_name, lost.flag, lost.query_sequence = "A00111:245:HGK:1:1:1:1", 4, "ACGTN" * 18
        lost.query_qualities = pysam.qualitystring_to_array("F" * 90)
        with pysam.AlignmentFile(str(path), "wb", header=header) as o:
            for a in reads + [lost]:
                o.write(a)
        bams.append(path)
    return {"fasta": fasta, "bams": bams, "dir": d, "sites": sites}


def _md(ref, pos, bases, cigar):
    out, run, nm, r, q = [], 0, 0, pos, 0
    for op, n in cigar:
        if op == 2:
            out.append(f"{run}^{''.join(ref[r:r + n])}")
            run, r, nm = 0, r + n, nm + n
            continue
        for _ in range(n):
            if bases[q] == ref[r]:
                run += 1
            else:
                out.append(f"{run}{ref[r]}")
                run, nm = 0, nm + 1
            r, q = r + 1, q + 1
    return "".join(out) + str(run), nm
