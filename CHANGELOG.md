# Changelog

## 0.3.0

- New columns: `sequence` (text), `ref_pos` (genome position of each base) and `reverse`; `cycle` has labels.
- Selecting a narrow region across all samples is about 7 times faster.
- BAMs and FASTA may list contigs in different orders; `contig="11"` also finds `chr11`.
- Opening is 3 times faster, and the genome is decoded only where needed: 0.17 s and 117 MB instead of 1.8 s and 1.5 GB with a
  610 Mb genome.
- `ds.seqzarr.describe()` explains every column.
- Reduced qualities carry a note in `ds.qual.attrs`.

## 0.2.0

- Native xarray engine: `xr.open_dataset(STORE)` with `.sel(sample=..., contig=..., pos=slice(...))` on lazy coordinates.
- Groups `alleles` (variant x sample) and `coverage` (window x sample), and `xr.open_datatree`.
- `.seqzarr.region()`, `.seqzarr.text()` and `.seqzarr.to_dataframe()`. New columns `end`, `cigar` and `tag_NM`.
- Changed: `ds.attrs` no longer holds samples, contigs and the read index; use the coordinates and `ds.seqzarr`.
- The store layout did not change.

## 0.1.0

First public version. The format may still change; stores written by earlier prototypes must be converted again.

- Converts coordinate-sorted short-read BAMs, or paired FASTQ, of many samples into one Zarr v3 store, and back.
- Three modes: default (lossy), lossless (names dropped) and exact (byte-exact BAM records).
- Python API, xarray view, command line, allele counts and sequence search.
