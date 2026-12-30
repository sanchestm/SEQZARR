# Changelog

## 0.10.0

- Exact stores keep read names in much less space. A name is taken apart into columns: run and lane, tile, x and y as steps on the
  grid of the flow cell, and the numbers and bases that follow. This covers names from Illumina, MGI and Nanopore machines
  and from SRA, with barcodes and UMIs in any of the usual places. Names without a pattern are kept as text. For three low-pass
  rats, names went from 21 to 7 bytes per fragment, and the exact store from 169 to 127 MB.
- Bases of random primers in the names, as Riptide libraries have them, are compared with the genome next to the read, and what is
  the same in most names of a sample, such as its barcode, is stored once.
- Default and lossless stores keep run and lane when names have more fields after x and y, such as a UMI. Before, they
  silently kept neither. Convert the BAMs again to get them.
- Export of whole samples is faster: 17 s instead of 24 s for the three rats. Conversion takes as long as before.
- `detect` recognises Illumina names with more fields.
- Store version 0.5 for exact stores in the fast and archive profiles. SeqZarr 0.9 and earlier refuse them with a message. Default,
  lossless and open stores stay at the version they had. All older stores can be read and appended to; appending to an older exact
  store makes it version 0.5. The content ID is the same as that of 0.9 unless names have more fields.

## 0.9.0

- `ingest` clips read ends that do not fit the genome, such as adapters, and keeps the clipped bases. In a test with real
  low-pass rat reads, 2.0% stay unplaced instead of 8.9%.
- Reads in repeats are placed near their mate, and mapping qualities tell more: 72% of the same reads have 20 or more instead of
  62%, and among simulated reads at that level 0.001% are in the wrong place instead of 0.003%.
- `ingest`, `append` and `to_fastq` take reads without mates: `{"rat1": "rat1.fq.gz"}`, on the shell `rat1 rat1.fq.gz -`.
- Genomes can be kept under a name and used in place of a FASTA file: `add_genome()`, `genomes()`, `remove_genome()`
  (`seqzarr genome add`, `list`, `remove`).
- `ingest(STORE, "auto", ...)` recognises which of these genomes the reads are from, and stops when it is not clear.
  `guess_genome()` (`seqzarr genome guess`) shows how well each one fits.
- The store version stays the same, and SeqZarr 0.7 and 0.8 read the new stores. Placements, and with them the content ID, differ from
  those of earlier versions for the same FASTQ files. Nothing changes for BAMs.

## 0.8.0

- Protein FASTA files in a store: `add_proteins()`, `convert(..., proteins=)`, `export_proteins()`, `find_peptide()`, and the xarray
  group `proteins`. They sit in a group of their own, next to the reads or alone. What is stored for reads does not change.
- Everything else is as in 0.7.0, which also reads the new stores, without the proteins.

## 0.7.0

- `seqzarr.append(STORE, samples)` (`seqzarr append`) adds BAMs or FASTQ files to a store. The samples that are there are not
  rewritten: their files, row numbers and variants stay the same. New reads are judged together with stored ones, so batches
  are about as small as when everything is converted together. An interrupted append leaves the store as it was.
- Unsorted BAMs are sorted on the way instead of refused. A warning lists the files that need sorting and the `samtools` commands
  that sort them for good. `mode="exact"` still refuses them, because it promises the order of the file.
- Ambiguous bases such as R and Y are kept, with the bases each one allows, in every mode. `ds.sequence` and exported files show
  the letter; `ds.seq` shows N.
- An N becomes the cohort's common base only where at least 3 other reads show that base. Before, it also did so without any.
- `ingest` works with genomes above 4.29 Gb, and places reads many times faster in a genome with long repeats: 80,000 rat reads
  on 4 threads took 0.4 s instead of 7.3 s, with the same result.
- Reads without a position no longer have to fit in memory together. 4 million of them took 0.5 GB instead of 5.4 GB.
- Storing the genome no longer needs a further copy of it in memory: the 4.5 Gb test genome peaks at 9.6 GB, before 13.5 GB.
- `ingest(..., embed_reference=False)` leaves the genome out of the store, as in `convert`.
- An output that is also an input, or a folder that holds one, is refused. So is writing an export into the store it comes from.
- Two samples with the same name are refused. `ingest` keeps the part of a sample name after a dot.
- Store version 0.4 for stores with appended samples, ambiguous bases or genomes above 4.29 Gb; SeqZarr 0.5.1 and 0.6 refuse those
  with a message. 0.6 reads all other new stores, and stores of all older versions can be opened and appended to.

## 0.6.0

- Smaller stores. On real human genomes the default store shrinks by 10 to 12%, and by 41 to 45% when samples have several read
  groups. Lossless stores shrink by 3% and 17 to 19%. Convert again to gain this; stores of all older versions still open.
- Run, lane and read group are stored as one number per fragment, and as nothing for a sample with a single combination.
- Tag values that repeat are stored once, and XA tags are split into contig, position, CIGAR and NM.
- Pairs marked as duplicates are stored like other pairs.
- `drop_duplicates=True` (`--drop-duplicates`) leaves out reads marked as duplicates.
- `load_models` also accepts links and packed stores, and reports a wrong path. Up to 100 quality models are kept in memory.
- Fixed: the FASTQ index held a few seeds that spanned two contigs. Placement did not change in tests.
- Store version 0.3. SeqZarr 0.5.1 refuses these stores with a message; versions up to 0.5.0 do not check and fail in other ways.
- The content ID changes for samples in which several read groups occur, and is the same as before for all others.
- Queries for a few kilobases take 1 to 2 ms longer at low coverage and about 10 ms longer at 36x. Whole samples export as fast as before.

## 0.5.1

- FASTQ import no longer holds the reads in memory, so many samples can be imported at once. Sorted reads wait in a temporary
  folder next to the store; `temp` and `sort_mb` (`--temp=`, `--sort-mb=`) change the place and the memory for sorting.
- Fixed: a FASTQ read shorter than about 32 bases in a repeat could stop the import, or be placed with an impossible gap.
- Fixed: FASTQ reads at the very start or end of the genome could stay unplaced, and mates on two neighbouring contigs were
  reported as a confident pair. Reads are now placed within one contig.
- Fixed: a BAM with more than about 32,000 fragments at one position could stop the conversion.
- Error correction and reduced qualities use the commonest quality of the reads instead of always 37. Stores change only where
  that is another value; `usual_quality` in the metadata lists it per sample.
- Stores written in a later format version are refused with a message. Versions up to 0.5.0 do not check this.
- `pip install git+https://github.com/sanchestm/SEQZARR` works without installing Rust first, and the code builds for Windows.
- README: FASTQ import added to the quick start, and the examples for allele counts and for saving BAMs corrected.
- The store format did not change.

## 0.5.0

- `seqzarr.pack(STORE, "store.zarr.zip")` (also `seqzarr pack`) puts a store into one file, so that a single presigned link opens
  it, still downloading only what is needed. Packed stores also open from disk.
- AWS credentials found by themselves are renewed during long sessions and no longer copied into pickled datasets.
- `s3://` works for buckets in any region without naming it, and for paths with spaces and other special characters.
- `convert` finds AWS profiles and single sign-on for `s3://` BAMs too.
- Narrowing in steps, such as `.sel(sample=...).sel(pos=...)`, downloads no more than doing it at once.
- Fixed: `cache_dir` and interrupted downloads mixed up two stores of the same reads written with different profiles.
- FASTQ import handles genomes up to 4.29 Gb (before: 2.1 Gb), such as rat. Building the index needs about half the memory
  and is faster. Reads are placed exactly as before.

## 0.4.0

- `seqzarr.open(LINK)` for stores behind `https://`, `s3://` and `gs://`. Only the byte ranges under a selection are downloaded.
- `ds.seqzarr.estimate()`, `filter()`, `load()`, `batches()`, `download()`, `to_bam()`, `info()`, `header()` and `traffic`.
- `download()` saves a selection as a small store of its own, continues after an interruption and works offline.
- `convert` reads BAMs from links, presigned ones included.
- Store version 0.2 adds small indexes and file sizes for use over links. Stores from 0.1 to 0.3 still open; convert them again
  for remote use. Read groups moved from the root attributes to `headers/read_groups`.
- `tag_AS` loads about 20% faster.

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
