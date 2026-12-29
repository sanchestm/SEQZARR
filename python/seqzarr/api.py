"""Functions for the whole pipeline. Each one runs the Rust core without holding the GIL."""
import os
import sys
from . import _core


def _run(*args):
    code = _core.run([os.fspath(a) for a in args])
    if code:
        raise RuntimeError(f"seqzarr {args[0]} failed, see the messages above")


def main():
    """The `seqzarr` command."""
    from .remote import pack
    try:
        if sys.argv[1:2] == ["pack"] and len(sys.argv) == 4:
            sys.exit(pack(*sys.argv[2:]))
        sys.exit(_core.run(sys.argv[1:]))
    except (RuntimeError, ValueError, OSError) as e:
        sys.exit(f"error: {e}")


def _options(mode, profile, qual, correct, undo_log, keep_tags, embed_reference, window, read_length, drop_duplicates=False):
    if mode not in ("default", "lossless", "exact"):
        raise ValueError("mode must be 'default', 'lossless' or 'exact'")
    if profile not in ("fast", "archive", "open"):
        raise ValueError("profile must be 'fast', 'archive' or 'open'")
    o = [] if mode == "default" else [f"--{mode}"]
    o += [] if profile == "fast" else [f"--{profile}"]
    o += [f"--qual={qual}"] if qual else []
    if correct is not None:
        o.append("--no-correct" if correct is False else "--correct" if correct is True else f"--correct={correct}")
    o += [] if undo_log else ["--no-undo"]
    o += ["--keep-tags"] if keep_tags else []
    o += [] if embed_reference else ["--ref-external"]
    o += [f"--window={window}"] if window else []
    o += [f"--read-length={read_length}"] if read_length else []
    o += ["--drop-duplicates"] if drop_duplicates else []
    return o


def _sorting(temp, sort_mb):
    return [f"--sort-mb={sort_mb}", *([f"--temp={os.fspath(temp)}"] if temp else [])]


def convert(store, reference, bams, *, mode="default", profile="fast", qual=None, correct=None, undo_log=True,
            keep_tags=False, embed_reference=True, window=None, read_length=None, drop_duplicates=False,
            temp=None, sort_mb=512):
    """Convert coordinate-sorted BAMs, one per sample, into one store.

    mode: "default" is lossy (qualities only where they can matter, likely errors corrected, XA/XS and names dropped);
          "lossless" keeps everything but the names; "exact" keeps byte-exact BAM records.
    profile: "fast", "archive" (smallest, slow to read) or "open" (stock Zarr codecs only).
    qual: "exact", "auto", "auto,below:20", "bins:10,20,30" or "sites:FILE". correct: True, False or a probability.
    drop_duplicates: leave out reads marked as duplicates (flag 0x400), for good. Not for ddGBS or amplicons, where many
          reads share a position without being copies.
    """
    bams = [bams] if isinstance(bams, (str, os.PathLike)) else list(bams)
    _run("convert", store, reference, *bams,
         *_options(mode, profile, qual, correct, undo_log, keep_tags, embed_reference, window, read_length, drop_duplicates),
         *_sorting(temp, sort_mb))


def ingest(store, reference, fastqs, *, mode="default", profile="fast", qual=None, correct=None, undo_log=True,
           embed_reference=True, window=None, read_length=None, temp=None, sort_mb=512):
    """Place paired FASTQ files on the genome and store them. fastqs: {sample: (R1, R2)}.

    Reads wait on disk, sorted and compressed, until all samples are placed: in the folder `temp`, or else next to the store.
    sort_mb: memory for sorting them.
    """
    a = [x for name, (r1, r2) in fastqs.items() for x in (name, r1, r2)]
    _run("ingest", store, reference, *a, *_options(mode, profile, qual, correct, undo_log, False, embed_reference, window, read_length),
         *_sorting(temp, sort_mb))


def append(store, samples, *, fasta=None, read_length=None, temp=None, sort_mb=512):
    """Add samples to a store: BAMs, or paired FASTQ files as {sample: (R1, R2)}.

    They are stored in the same way as the samples that are there: same mode, profile and options. Nothing that is stored
    already is changed or rewritten, so row numbers stay valid, and an interrupted append leaves the store as it was. New
    reads are judged together with stored ones, so even a few samples are corrected and compressed well.
    fasta: the genome, only for stores made with embed_reference=False.
    """
    pairs = isinstance(samples, dict)
    files = [x for name, (r1, r2) in samples.items() for x in (name, r1, r2)] if pairs else samples
    files = [files] if isinstance(files, (str, os.PathLike)) else list(files)
    _run("append", store, *files, *(["--fastq"] if pairs else []), *([f"--reference={os.fspath(fasta)}"] if fasta else []),
         *([f"--read-length={read_length}"] if read_length else []), *_sorting(temp, sort_mb))


def export(store, out, sample=None, *, reference=None, original=False):
    """Write one sample to a BAM file, or every sample to a folder when `sample` is None."""
    _run("export", store, sample if sample is not None else "all", out,
         *([reference] if reference else []), *(["--original"] if original else []))


def to_fastq(store, sample, r1, r2):
    """Write one sample as paired FASTQ."""
    _run("fastq", store, sample, r1, r2)


def counts(store, out, *, reads=False, min_quality=20, min_mapq=20):
    """Write allele counts per variable site and sample as a plain Zarr store that xr.open_zarr() reads."""
    _run("counts", store, out, f"--min-quality={min_quality}", f"--min-mapq={min_mapq}", *(["--reads"] if reads else []))


def find(store, sequence, *, mismatches=2, fasta=None):
    """Where a sequence occurs in the genome, and which samples cover it. Returns a list of dicts."""
    c = _core.Cohort(os.fspath(store), fasta)
    keys = ("contig", "position", "reverse", "mismatches", "reads_covering", "reads_matching")
    return [dict(zip(keys, x)) for x in c.find(sequence, mismatches)]


def verify(store, bams):
    """Compare every byte with the BAMs of a store made with mode="exact"."""
    _run("verify", store, *bams)


def check(store):
    """Check the hash of every file in a store."""
    _run("check", store)
