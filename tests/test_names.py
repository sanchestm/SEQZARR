"""Read names of every kind come back exactly, take little space, and never hide the run and lane."""
import json

import numpy as np
import pysam
import pytest

import seqzarr

GENOME = 300_000
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
back = lambda s: s.translate(COMPLEMENT)[::-1]


@pytest.fixture(scope="module")
def genome(tmp_path_factory):
    text = "".join(np.random.default_rng(5).choice(list("ACGT"), GENOME))
    fasta = tmp_path_factory.mktemp("names") / "ref.fa"
    fasta.write_text(f">chr1\n{text}\n")
    return fasta, text


def write(path, text, name, pairs=1500, seed=0, unplaced=20, lone=20):
    """Pairs with the names that `name(rng, i, primer 1, primer 2)` gives. The primers are the genome just outside each pair."""
    rng = np.random.default_rng(seed)
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": GENOME}]})
    reads, lost = [], []
    def add(name, flag, pos, mate, size, cigar="60M", to=reads):
        placed = not flag & 4
        to.append(pysam.AlignedSegment.from_dict({
            "name": name, "flag": str(flag), "ref_name": "chr1" if placed else "*", "ref_pos": str(pos + 1), "map_quality": "60",
            "cigar": cigar if placed else "*", "next_ref_name": "=" if mate >= 0 else "*", "next_ref_pos": str(mate + 1),
            "length": str(size), "seq": text[pos:pos + 60] if placed else "ACGTN" * 12, "qual": "F" * 60, "tags": []}, header))
    for i in range(pairs):
        a = int(rng.integers(0, GENOME - 400)) if i > 3 else [0, 3, GENOME - 260, GENOME - 263][i]
        b = a + 200
        left, right = text[max(a - 12, 0):a].rjust(12, "A"), back(text[b + 60:b + 72].ljust(12, "A"))
        swap = i % 2  # read 1 is the right one of every other pair
        n = name(rng, i, right if swap else left, left if swap else right)
        clip = i % 10 == 0
        add(n, 163 if swap else 99, a + 5 * clip, b, 260 - 5 * clip, "5S55M" if clip else "60M")
        add(n, 83 if swap else 147, b, a + 5 * clip, 5 * clip - 260)
    for i in range(lone):
        a = int(rng.integers(0, GENOME - 400))
        add(name(rng, pairs + i, "ACGTACGTACGT", "ACGTACGTACGT"), 16 * (i % 2), a, -1, 0)
    reads.sort(key=lambda r: r.reference_start)
    for i in range(unplaced):
        add(name(rng, pairs + lone + i, "ACGTACGTACGT", "ACGTACGTACGT"), 4, -1, -1, 0, to=lost)
    with pysam.AlignmentFile(str(path), "wb", header=header) as f:
        for r in reads + lost:
            f.write(r)
    return path


def place(rng, run="A00953:161:HLGVKDSXY", lane=3):
    """Run, lane, tile, x and y of a NovaSeq, whose clusters sit on a hexagonal grid."""
    i, j = int(rng.integers(3536)), int(rng.integers(1152))
    tile = 1000 * rng.integers(1, 3) + 100 * rng.integers(1, 7) + rng.integers(1, 79)
    return f"{run}:{lane}:{tile}:{round(1009.03 + 9.04053 * i)}:{round(1000.11 + 15.65735 * (2 * j + i % 2))}"


dna = lambda rng, n: "".join(rng.choice(list("ACGT"), n))
number = lambda rng, n: int(rng.integers(n))
FORMATS = {
    "plain": lambda rng, i, p, q: place(rng),
    "umi": lambda rng, i, p, q: f"{place(rng)}:{dna(rng, 8)}+{dna(rng, 8)}",
    "umi_reversed": lambda rng, i, p, q: f"{place(rng)}:{dna(rng, 7)}+r{dna(rng, 7)}",
    "umi_tools": lambda rng, i, p, q: f"{place(rng)}_{dna(rng, 10)}",
    "fastp": lambda rng, i, p, q: f"{place(rng)}:UMI_{dna(rng, 6)}_{dna(rng, 6)}",
    "long_umi": lambda rng, i, p, q: f"{place(rng)}:{dna(rng, 28)}:{dna(rng, 40)}",
    "primers": lambda rng, i, p, q: f"{place(rng)}:CAAGCTTG:{p}-{q[-8:]}",
    "unknown_base": lambda rng, i, p, q: f"{place(rng)}:{'NAAGCTTG' if i % 9 == 0 else 'CAAGCTTG'}:{p[:5]}N{p[6:]}-{q[-8:]}",
    "slash": lambda rng, i, p, q: f"{place(rng)}/1",
    "old_illumina": lambda rng, i, p, q: f"HWUSI-EAS100R:6:{number(rng, 120)}:{number(rng, 2000)}:{number(rng, 2000)}#0",
    "sra": lambda rng, i, p, q: f"SRR12345678.{number(rng, 10**8)}",
    "mgi": lambda rng, i, p, q: f"V350012345L{i % 4 + 1}C{number(rng, 6) + 1:03}R{number(rng, 80):03}{number(rng, 10**7):07}",
    "nanopore": lambda rng, i, p, q: "-".join(rng.bytes(n).hex() for n in (4, 2, 2, 2, 6)),
    "cell_barcode": lambda rng, i, p, q: f"{place(rng)}_{dna(rng, 16)}_{dna(rng, 12)}",
    "no_pattern": lambda rng, i, p, q: "".join(rng.choice(list("abcxyz_:!~"), 12)) + str(i),
    "no_grid": lambda rng, i, p, q: f"M01234:55:000000000-ABCDE:1:{1101 + i % 9}:{number(rng, 28000)}:{number(rng, 28000)}",
    "big_tile": lambda rng, i, p, q: f"A1:1:F:255:{number(rng, 65536)}:{number(rng, 10**9)}:0",
    "nearly": lambda rng, i, p, q: ["A:1:F:300:1:1:{}", "A:1:F:1:70000:1:{}", "A:1:F:1:1:01:{}", "A:1:F:1:1:1:{}:", "{}", "x:{}", "0{}"][i % 7].format(i),
}
names = lambda bam: [r.query_name for r in pysam.AlignmentFile(str(bam), check_sq=False).fetch(until_eof=True)]
about = lambda store: json.loads((store / "zarr.json").read_text())["attributes"]["seqzarr"]
size = lambda store, what="templates": sum(p.stat().st_size for p in (store / what).glob("*/c/*"))


@pytest.mark.parametrize("kind", FORMATS)
def test_names_come_back(genome, tmp_path, kind):
    fasta, text = genome
    bam = write(tmp_path / "a.bam", text, FORMATS[kind])
    ids = set()
    for profile in ("fast", "archive", "open"):
        store = tmp_path / f"{profile}.zarr"
        seqzarr.convert(store, fasta, bam, mode="exact", profile=profile, window=70_000)
        seqzarr.verify(store, [bam])
        ids.add(about(store)["integrity"]["content_id"])
    assert len(ids) == 1
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam, mode="exact", embed_reference=False)
    seqzarr.export(tmp_path / "x.zarr", tmp_path / "b.bam", "a", reference=fasta)
    assert names(tmp_path / "b.bam") == names(bam)


def test_all_formats_in_one_store(genome, tmp_path):
    """Every sample with its own kind of name, one with all of them, and more samples appended."""
    fasta, text = genome
    kinds = list(FORMATS.values())
    bams = [write(tmp_path / f"{k}.bam", text, f, pairs=300, seed=n) for n, (k, f) in enumerate(FORMATS.items())]
    bams.append(write(tmp_path / "mixed.bam", text, lambda rng, i, p, q: kinds[i % len(kinds)](rng, i, p, q), pairs=2000))
    store = tmp_path / "x.zarr"
    seqzarr.convert(store, fasta, bams[:12], mode="exact")
    seqzarr.append(store, bams[12:])
    seqzarr.verify(store, bams)
    seqzarr.check(store)


def test_size(genome, tmp_path):
    """Bytes per fragment: close to what the random parts of a name need, and less when the genome tells the primers."""
    fasta, text = genome
    cost = {}
    for kind in ("plain", "umi", "primers", "sra"):
        bam = write(tmp_path / f"{kind}.bam", text, FORMATS[kind], pairs=30_000)
        seqzarr.convert(tmp_path / f"{kind}.zarr", fasta, bam, mode="exact")
        cost[kind] = size(tmp_path / f"{kind}.zarr") / 30_000
    # tile 9.9, x 11.8, y 10.2 bits; a UMI of 16 bases is 32 bits more
    assert 3.9 < cost["plain"] < 4.4 and 3.9 < cost["umi"] - cost["plain"] < 4.2
    assert cost["primers"] - cost["plain"] < 0.8  # 28 bases, all but the clipped ones as in the genome
    assert cost["sra"] < 3.7
    assert about(tmp_path / "primers.zarr")["names"]["bases_like"] == [0, 1, 2]
    assert about(tmp_path / "umi.zarr")["names"]["bases_like"] == [0, 0]


def test_many_samples_with_their_own_barcodes(genome, tmp_path):
    """Samples of a few reads share chunks. What is the same in all names of a sample is stored once."""
    fasta, text = genome
    rng = np.random.default_rng(1)
    kind = lambda code, n: lambda rng, i, p, q: f"{place(rng)}:{code}:{n}" if i % 50 else f"{place(rng)}:{code[:-1]}N:{n + 1}"
    bams = {}
    for more in ("", "barcode"):
        bams[more] = [write(tmp_path / f"s{n}{more}.bam", text, kind(dna(rng, 10), n + 70) if more else FORMATS["plain"], pairs=200, seed=n)
                      for n in range(24)]
        seqzarr.convert(tmp_path / f"{more}.zarr", fasta, bams[more], mode="exact")
        seqzarr.verify(tmp_path / f"{more}.zarr", bams[more])
    assert size(tmp_path / "barcode.zarr") < size(tmp_path / ".zarr") + 24 * 200 * 0.6
    seqzarr.append(tmp_path / "barcode.zarr", bams[""][:3])
    seqzarr.verify(tmp_path / "barcode.zarr", bams["barcode"] + bams[""][:3])


@pytest.mark.parametrize("mode", ["default", "lossless"])
def test_run_and_lane_of_names_with_more_fields(genome, tmp_path, mode):
    fasta, text = genome
    flow = lambda i: ("A00953:161:HLGVKDSXY", 3) if i % 3 else ("LH00320:45:22F25MLT3", 1 + i % 2)
    out = {}
    for kind, more in (("plain", ""), ("more", ":CAAGCTTG:TTTGTGTACCCT-ACAGTTAG")):
        bam = write(tmp_path / f"{kind}.bam", text, lambda rng, i, p, q: place(rng, *flow(i)) + more)
        seqzarr.convert(tmp_path / f"{kind}.zarr", fasta, bam, mode=mode)
        seqzarr.export(tmp_path / f"{kind}.zarr", tmp_path / "out.bam", kind)
        out[kind] = names(tmp_path / "out.bam")
        lanes = [":".join(n.split(":")[:4]) for n in names(bam)]
        assert [":".join(n.split(":")[:4]) for n in out[kind]] == lanes and len(set(lanes)) == 3
        assert about(tmp_path / f"{kind}.zarr")["version"] == "0.3"  # nothing new in these stores
    assert out["plain"] == out["more"]


def test_saved_selection_keeps_names(genome, tmp_path):
    fasta, text = genome
    bam = write(tmp_path / "a.bam", text, FORMATS["primers"])
    seqzarr.convert(tmp_path / "x.zarr", fasta, bam, mode="exact", window=50_000)
    part = seqzarr.open(tmp_path / "x.zarr").sel(contig="chr1", pos=slice(100_000, 160_000))
    part.seqzarr.download(tmp_path / "part.zarr", bam=True)
    seqzarr.open(tmp_path / "part.zarr").seqzarr.to_bam(tmp_path / "part.bam")
    want = [r.to_string() for r in pysam.AlignmentFile(str(bam)) if 100_000 <= r.reference_start < 160_000]
    assert [r.to_string() for r in pysam.AlignmentFile(str(tmp_path / "part.bam"))] == want
