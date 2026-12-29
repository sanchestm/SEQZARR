"""SeqZarr: sequencing reads of many samples as one Zarr v3 store."""
from importlib.metadata import version as _version
from ._core import Cohort
from .api import add_genome, add_proteins, append, check, convert, counts, export, export_proteins, find, find_peptide, genomes, guess_genome, ingest, remove_genome, to_fastq, verify
from .codecs import load_models
from .remote import pack
from .view import open, region

__version__ = _version("seqzarr")
__all__ = ["open", "region", "convert", "ingest", "append", "export", "to_fastq", "pack", "counts", "find", "add_proteins", "export_proteins", "find_peptide", "verify", "check", "load_models",
           "add_genome", "remove_genome", "genomes", "guess_genome", "Cohort"]
