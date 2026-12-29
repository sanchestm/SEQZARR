"""SeqZarr: sequencing reads of many samples as one Zarr v3 store."""
from importlib.metadata import version as _version
from ._core import Cohort
from .api import append, check, convert, counts, export, find, ingest, to_fastq, verify
from .codecs import load_models
from .remote import pack
from .view import open, region

__version__ = _version("seqzarr")
__all__ = ["open", "region", "convert", "ingest", "append", "export", "to_fastq", "pack", "counts", "find", "verify", "check", "load_models", "Cohort"]
