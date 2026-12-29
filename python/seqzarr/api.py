"""Functions for the whole pipeline. Each one runs the Rust core without holding the GIL."""
import json
import os
import sys
import pandas as pd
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


def _proteins(fasta):
    return [f"--proteins={os.fspath(fasta)}"] if fasta is not None else []


def convert(store, reference, bams, *, mode="default", profile="fast", qual=None, correct=None, undo_log=True,
            keep_tags=False, embed_reference=True, window=None, read_length=None, drop_duplicates=False,
            temp=None, sort_mb=512, proteins=None):
    """Convert coordinate-sorted BAMs, one per sample, into one store.

    mode: "default" is lossy (qualities only where they can matter, likely errors corrected, XA/XS and names dropped);
          "lossless" keeps everything but the names; "exact" keeps byte-exact BAM records.
    profile: "fast", "archive" (smallest, slow to read) or "open" (stock Zarr codecs only).
    qual: "exact", "auto", "auto,below:20", "bins:10,20,30" or "sites:FILE". correct: True, False or a probability.
    drop_duplicates: leave out reads marked as duplicates (flag 0x400), for good. Not for ddGBS or amplicons, where many
          reads share a position without being copies.
    proteins: a protein FASTA to keep in the same store; see add_proteins().
    """
    bams = [bams] if isinstance(bams, (str, os.PathLike)) else list(bams)
    _run("convert", store, reference, *bams,
         *_options(mode, profile, qual, correct, undo_log, keep_tags, embed_reference, window, read_length, drop_duplicates),
         *_sorting(temp, sort_mb), *_proteins(proteins))


def _files(fastqs):
    """NAME R1 R2 for each sample, as on the command line, where - stands for no second file."""
    out = []
    for name, files in fastqs.items():
        files = [files] if isinstance(files, (str, os.PathLike)) else list(files)
        if len(files) not in (1, 2):
            raise ValueError(f"sample {name}: give one FASTQ file, or two for read pairs, not {len(files)}")
        out += [name, *files, "-"][:3]
    return out


def ingest(store, reference, fastqs, *, mode="default", profile="fast", qual=None, correct=None, undo_log=True,
           embed_reference=True, window=None, read_length=None, temp=None, sort_mb=512, proteins=None):
    """Place the reads of FASTQ files on the genome and store them.

    fastqs: {sample: (R1, R2)}, or {sample: file} for reads without mates.
    reference: a FASTA file, the name of a genome added with add_genome(), or "auto" (or None) to recognise which of those
    the reads are from. It stops before any work when none fits clearly, or when samples are from different genomes.

    Reads wait on disk, sorted and compressed, until all samples are placed: in the folder `temp`, or else next to the store.
    sort_mb: memory for sorting them. proteins: a protein FASTA to keep in the same store; see add_proteins().
    """
    _run("ingest", store, "auto" if reference is None else reference, *_files(fastqs), *_options(mode, profile, qual, correct, undo_log, False, embed_reference, window, read_length),
         *_sorting(temp, sort_mb), *_proteins(proteins))


def add_genome(name, fasta):
    """Keep a genome on this computer under a name, such as "rat", to use in place of a FASTA file.

    fasta: a file or an https, s3 or gs link, plain or gzipped. A mammal takes about 850 MB of disk.
    The folder is seqzarr/genomes in your local application data; the variable SEQZARR_GENOMES names another one.
    """
    _run("genome", "add", name, fasta)


def remove_genome(name):
    """Delete a genome added with add_genome(). Stores made with it stay as they are."""
    _run("genome", "remove", name)


def genomes():
    """The genomes on this computer that can be used by name."""
    return pd.DataFrame(json.loads(_core.genomes()), columns=["name", "bases", "contigs", "source"]).set_index("name")


def guess_genome(fastqs):
    """How well the reads of FASTQ files fit each genome: the share of their distinct 21-mers it has, one row per file."""
    files = [fastqs] if isinstance(fastqs, (str, os.PathLike)) else list(fastqs)
    files = [os.fspath(f) for f in files]
    return pd.DataFrame([dict(r) for r in _core.guess_genome(files)], index=files)


def append(store, samples, *, fasta=None, read_length=None, temp=None, sort_mb=512):
    """Add samples to a store: BAMs, or FASTQ files as in `ingest`: {sample: (R1, R2)} or {sample: file}.

    They are stored in the same way as the samples that are there: same mode, profile and options. Nothing that is stored
    already is changed or rewritten, so row numbers stay valid, and an interrupted append leaves the store as it was. New
    reads are judged together with stored ones, so even a few samples are corrected and compressed well.
    fasta: the genome, only for stores made with embed_reference=False.
    """
    pairs = isinstance(samples, dict)
    files = _files(samples) if pairs else samples
    files = [files] if isinstance(files, (str, os.PathLike)) else list(files)
    _run("append", store, *files, *(["--fastq"] if pairs else []), *([f"--reference={os.fspath(fasta)}"] if fasta else []),
         *([f"--read-length={read_length}"] if read_length else []), *_sorting(temp, sort_mb))


def add_proteins(store, fasta, *, profile=None):
    """Put a protein FASTA, plain or gzipped, into a store: next to the reads of a finished one, or into a new store.

    Names, descriptions and residues come back exactly, small letters included. Open them with seqzarr.open(store, "proteins").
    profile: "fast", "archive" or "open", as in convert(). Left out, it is that of the store.
    """
    if profile not in (None, "fast", "archive", "open"):
        raise ValueError("profile must be 'fast', 'archive' or 'open'")
    _run("proteins", store, fasta, *([f"--{profile}"] if profile else []))


def export_proteins(store, fasta):
    """Write all proteins of a store as FASTA."""
    _run("fasta", store, fasta)


def find_peptide(store, peptide, *, storage_options=None):
    """Every protein that holds this stretch of amino acids, as a table: id, 0-based position, description."""
    import pandas as pd
    from .view import ProteinStore, _options
    s = ProteinStore(store, _options(store, storage_options, None, 256))
    hits = s.core.find(peptide)
    rows = sorted({i for i, _ in hits})
    text = dict(zip(rows, s.core.descriptions([(i, i + 1) for i in rows])))
    return pd.DataFrame([(s.ids[i], p, text[i]) for i, p in hits], columns=["id", "position", "description"])


def export(store, out, sample=None, *, reference=None, original=False):
    """Write one sample to a BAM file, or every sample to a folder when `sample` is None."""
    _run("export", store, sample if sample is not None else "all", out,
         *([reference] if reference else []), *(["--original"] if original else []))


def to_fastq(store, sample, r1, r2=None):
    """Write one sample as FASTQ: two files for read pairs, one for reads without mates."""
    _run("fastq", store, sample, r1, *([] if r2 is None else [r2]))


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
