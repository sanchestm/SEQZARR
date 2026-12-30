# SeqZarr

Sequencing reads of many samples as one compact, queryable [Zarr v3](https://zarr-specs.readthedocs.io) store.
Many BAMs go in, one store comes out, and BAMs can be rebuilt from it. The core is Rust; Python, xarray and the command line are views.

**Status: alpha.** Tested on simulated rats and small public files only. The format may still change. Keep your original files.

## Install

```
pip install git+https://github.com/sanchestm/SEQZARR
```

This needs Python 3.11 or newer, git and a C compiler, and takes a minute or two. Rust is fetched for the build when it is not installed.

- **Linux:** `sudo apt install build-essential git`, or the same from your distribution.
- **macOS:** `xcode-select --install`.
- **Windows:** [Build Tools for Visual Studio](https://visualstudio.microsoft.com/visual-cpp-build-tools/) with "Desktop development
  with C++". Windows support is new and has had little testing; WSL works as Linux.

Then `import seqzarr` in Python, or run `seqzarr` on the shell.

## Quick start

```python
import seqzarr
import xarray as xr

seqzarr.convert("rats.zarr", "genome.fa", ["rat1.bam", "rat2.bam"], mode="lossless")
# or from FASTQ, without an aligner:
seqzarr.ingest("rats.zarr", "genome.fa", {"rat1": ("rat1_R1.fq.gz", "rat1_R2.fq.gz"),
                                          "rat2": "rat2.fq.gz"}, mode="lossless")      # one file: reads without mates

ds = xr.open_dataset("rats.zarr")          # one row per read; the engine is found by itself, nothing is loaded yet
r = ds.sel(sample="rat1", contig="chr1", pos=slice(4_000_000, 4_010_000))   # reads that start there
r = ds.seqzarr.region("chr1:4,000,001-4,010,000", sample=["rat1", "rat2"])  # reads that cover it, as in samtools
r.seq.values, r.qual.values                # bases as 0-4 = A C G T N, and qualities, in sequencing order
r.mapq.groupby("sample").mean()            # ordinary xarray from here on

seqzarr.append("rats.zarr", ["rat3.bam", "rat4.bam"])   # add samples later; nothing that is stored is rewritten

seqzarr.export("rats.zarr", "rat1_again.bam", "rat1")   # back to BAM
seqzarr.find("rats.zarr", "ACGTTGCA...")             # where a sequence occurs and which samples cover it

# a smaller, lossy store that also knows where the samples differ, which allele counts need
seqzarr.convert("small.zarr", "genome.fa", ["rat1.bam", "rat2.bam"], qual="auto")
a = xr.open_dataset("small.zarr", group="alleles")   # variant x sample read counts, computed on demand
a.second_count.sel(variant="chr1:4000123")
xr.align(a, genotypes, join="inner")                 # lines up with any table that has variant and sample names
seqzarr.counts("small.zarr", "counts.zarr")          # allele counts; xr.open_zarr() reads them without this package
```

The same on the shell: `seqzarr convert OUT.zarr REF.fa A.bam B.bam --lossless`, `seqzarr append OUT.zarr C.bam` and
`seqzarr ingest OUT.zarr REF.fa rat1 R1.fq.gz R2.fq.gz rat2 rat2.fq.gz - --lossless`. Run `seqzarr` alone for all commands.

## Working in xarray

`xr.open_dataset(STORE, group=...)` opens these views, and `xr.open_datatree(STORE)` opens them together:

| Group | Dimensions | Select by |
| --- | --- | --- |
| `reads` (default) | read, cycle | `sample`, `contig`, `pos` with `.sel()` |
| `alleles` | variant, sample | `variant`, `sample` with `.sel()`; ranges with `.seqzarr.region()` |
| `coverage` | window, sample | `contig`, `start`, `sample` with `.sel()` |
| `proteins` | protein | `protein`, the name in the FASTA, with `.sel()` |

- `pos` is 0-based, as in pysam. Variant names such as `chr1:4000123` and `.seqzarr.region()` are 1-based, as in VCF and samtools.
- `.sel(pos=slice(a, b))` finds reads by their first base and includes `b`. `.seqzarr.region()` finds every read that covers the range.
- `chunks={}` gives dask arrays. Datasets can be pickled and sent to other processes.
- `ds.seqzarr.describe()` explains every column. `ds.sequence` gives bases as text, and `ds.seqzarr.to_dataframe()` one pandas row per read.
- `sample`, `contig` and `pos` share one index. To drop or replace one of them, first call
  `ds.drop_indexes(["sample", "contig", "pos"])`. Operations that average text columns need `drop_vars` first, as with any dataset.

### Working with reads

```python
r = xr.open_dataset("rats.zarr").sel(sample="s017", contig="chr11", pos=slice(0, 1e6))

r.sequence.values[:3]                                  # bases as text
r.seq.isin([1, 2]).mean("cycle")                       # GC content of each read (1 = C, 2 = G)
r.qual.mean("read")                                    # quality along the read
r = r.load()                                           # keep in memory when using it several times
good = r.isel(read=(r.mapq > 30) & (r.qual.mean("cycle") > 30))
masked = r.seq.where(r.qual >= 20, 4)                  # low-quality bases become N
p = r.ref_pos.values; np.bincount(p[p >= 0])           # depth at every genome position
```

- `cycle` is the base number within a read. A sequencer reads one base of every fragment per cycle, so cycle 0 is the first
  base sequenced. On reverse-strand reads (`r.reverse`) it is the rightmost base on the genome.
- `seq`, `qual` and `ref_pos` are read x cycle tables in that order. `ref_pos` gives the genome position of each base.
- **Analyse qualities only in a `lossless` or `exact` store.** The default replaces most qualities by one usual value, such as 37.

## FASTQ and genomes

Reads are stored as differences to a genome, so placing them on the right one is what makes a store small. `ingest` does that
itself. Genomes that you use often can be kept on your computer under a name, and `"auto"` finds out which of them the reads are from:

```python
seqzarr.add_genome("rat", "rn7.fa.gz")                 # a file or an https, s3 or gs link; once per computer
seqzarr.add_genome("mouse", "mm39.fa.gz")
seqzarr.genomes()                                      # the names, sizes and sources

seqzarr.ingest("rats.zarr", "rat", {"rat1": ("rat1_R1.fq.gz", "rat1_R2.fq.gz")})     # by name
seqzarr.ingest("rats.zarr", "auto", {"rat1": ("rat1_R1.fq.gz", "rat1_R2.fq.gz")})    # recognised from the reads
seqzarr.guess_genome("rat1_R1.fq.gz")                  # how well each genome fits, without storing anything
```

On the shell: `seqzarr genome add NAME FASTA`, `genome list`, `genome remove NAME`, `genome guess FASTQ`, and `auto` in place of `REF.fa`.

- **How it chooses.** Of the first 100,000 reads of each sample, it takes a fixed small part of the 21-mers and looks them up in
  each genome. A genome needs 60% of them and a lead of 8 points over the next one. `ds.seqzarr.info()` shows the choice.
- **When unsure it stops**, before any work, and says what it found: when no genome fits, or when samples are from different ones.
  If only some samples are unclear, such as very poor runs, it uses the genome of the others and names the unclear ones.
- **It only knows the genomes you added.** Close relatives and two assemblies of one species are too alike to tell apart, so
  name the genome there. Of 33 public runs tried with 7 species, 20 were recognised, none wrongly, and 13 declined.
- A mammal takes about 850 MB in `seqzarr/genomes` in your local application data, and 20 to 40 s to add. The variable
  `SEQZARR_GENOMES` names another folder, such as one that a lab shares.
- **Placement.** Ends that do not fit, such as adapters, are clipped and kept. A read in a repeat is placed near its mate. Reads that
  fit several places equally well get a low mapping quality, as with other aligners.

Measured with real rat reads and the rat genome rn6, whose copy adds 699 MB to a store once:

| `lossless` store | Reads | Placed | Store without genome | Time, 4 cores | Memory |
| --- | --- | --- | --- | --- | --- |
| 4 low-pass samples, pairs | 4 million | 98.2% | 56 MB | 131 s | 7.3 GB |
| 3 ddGBS samples, no mates | 1.5 million | 96.8% | 22.5 MB | 79 s | |

Without a genome the 4 low-pass samples take 171 MB, and with the mouse genome 154 MB. Of simulated pairs with a mapping quality of 20
or more, 0.001% were in the wrong place. That was 87% of the reads, against 91% for BWA-MEM, with 0.007% wrong.

## Adding samples

```python
seqzarr.append("rats.zarr", ["rat3.bam", "rat4.bam"])
seqzarr.append("rats.zarr", {"rat5": ("rat5_R1.fq.gz", "rat5_R2.fq.gz")})     # or FASTQ
```

The new samples get the mode, profile and options of the store, and no genome file is needed when the store holds its genome.
They become a batch: a folder of their own in `rats.zarr/batches/`. The store still opens and behaves as one.

- **Nothing that is stored is rewritten.** Only the root `zarr.json` is replaced, at the very end. An append that is interrupted
  leaves the store as it was, and row numbers and variants stay valid.
- **New reads are judged with the stored ones**, so a few new samples are corrected and compressed about as well as many. In
  the default mode this looks at up to about 60 stored reads at every position, which takes about 10 minutes of one core per billion
  bases of genome, however few samples are added. Lossless and exact stores skip it.
- **Add samples in groups when you can**, because those of one call share chunks. For 240 human samples at 0.9× over 3 Mb, the
  default store takes 14.0 MB at once, 14.0 MB as 180 + 60 samples, and 15.3 MB when the last 60 are added one by one. That last
  one opens in 0.4 s instead of 0.03 s, regions across all samples read about 20% slower, and allele counts about 6 times.
- For a store in the cloud, append to a copy on disk, then upload the new folder in `batches/`, and `zarr.json` last. Make
  packed stores again with `seqzarr.pack`.
- One append at a time. A second one that finishes later is refused and leaves the store alone.

## Your files are safe

No command deletes or changes its inputs. An output path that is also an input, or a folder that holds one, is refused.
Converting to a folder that already holds a SeqZarr store replaces that store, and exporting to a file that exists replaces
the file.

## Proteins

A store can also hold a protein FASTA, in a group of its own: next to the reads, or alone.

```python
seqzarr.add_proteins("rats.zarr", "proteins.fa")       # into a finished store of reads, whose reads stay as they are
seqzarr.add_proteins("proteins.zarr", "proteins.fa")   # or into a new store; plain or gzipped FASTA
seqzarr.convert(..., proteins="proteins.fa")           # or together with the reads

p = xr.open_dataset("rats.zarr", group="proteins")     # one row per protein: sequence, length, description
p.sequence.sel(protein="NP_000537.3").item()
p.isel(protein=p.description.str.contains("kinase").values).length.values
seqzarr.find_peptide("rats.zarr", "LSQETFSDLWK")       # every protein that holds it, and where
seqzarr.export_proteins("rats.zarr", "back.fa")
```

On the shell: `seqzarr proteins STORE P.fa`, `seqzarr peptide STORE SEQUENCE` and `seqzarr fasta STORE OUT.fa`.

- Names, descriptions and residues come back exactly, small (masked) letters included. Allowed are the 20 amino acids,
  B Z X U O J, `*` and `-`; anything else stops with a message before the store is touched.
- Stretches that occur in an earlier protein, such as in isoforms, are found with syncmers and stored once.
- Names are read when the group is opened. Sequences are read only for the proteins you ask for, also over a link.
- One FASTA per store, of up to 2.1 billion residues. It has to fit in memory while it is added.
- `download()` and saved selections leave proteins out.

Sizes in MB. The human file took SeqZarr 3 s on four cores, and zstd and xz 74 s on one:

| | Human, RefSeq | Swiss-Prot | 27 model species, RefSeq |
| --- | --- | --- | --- |
| FASTA | 74.7 | 274.5 | 365.9 |
| gzip | 23.8 | 145.3 | 140.6 |
| zstd -19 --long=29 | 9.0 | 79.3 | 74.1 |
| xz -9 | 8.5 | 76.0 | 77.6 |
| SeqZarr | 8.6 | 82.7 | 75.7 |

## Stores in the cloud

A store is a folder of static files, so any web address of that folder works: no server program, no API.

```python
ds = seqzarr.open("https://data.example.org/rats.zarr")      # or s3://bucket/rats.zarr, gs://bucket/rats.zarr
ds                                                           # samples, sizes and columns; no reads downloaded
ds.seqzarr.info()                                            # facts about the whole store

r = ds.sel(sample=["s017", "s020"], contig="chr11", pos=slice(4e6, 5e6))[["seq", "qual", "mapq"]]
r.seqzarr.estimate()                                         # MB to download and MB of memory, per column
r = r.seqzarr.filter(min_mapq=30, min_quality=30)            # downloads only the columns it needs to decide
x = r.seqzarr.load()                                         # fetch what is left into memory
ds.seqzarr.traffic                                           # requests and MB so far
```

When a selection does not fit in memory:

```python
part = r.seqzarr.download("part.zarr")                       # save it on disk, then use it offline like any store
r.seqzarr.download("part_bam.zarr", bam=True).seqzarr.to_bam("out")   # with everything needed to write BAMs
for piece in r.seqzarr.batches(max_mb=500):                  # or go through it in pieces, keeping nothing
    ...
```

- **How it stays small.** The root `zarr.json` lists every array and file size. The index gives the rows of a selection, the rows
  give the chunks, and only those byte ranges are requested, many at a time. Each chunk is
  fetched once while it stays in memory (`cache_mb`), and its checksum is verified.
- **Pick columns early.** `[["mapq"]]` downloads far less than all columns. Bases also need the genome under the reads: a local
  copy, `seqzarr.open(link, fasta="genome.fa")`, saves that part.
- **`download()`** copies the compressed chunks as they are, a few at a time, so neither side has to fit in memory. If it stops,
  run it again and it continues. Neighbouring reads that share a chunk are saved too, but not shown.
- **`cache_dir="folder"`** keeps every downloaded chunk for later sessions.
- **Private stores.** For `s3://` your usual AWS credentials are used (`pip install botocore` for profiles and single sign-on;
  environment variables work without it). Otherwise pass `storage_options`, with `key`, `secret`, `token`, `region`, `endpoint`
  or `headers`. Credentials found by themselves are looked up again while you work, so temporary ones may expire, and they are
  never written to a store or a pickle. Keys you pass yourself do travel with the dataset to dask workers.
- **Presigned links.** One opens exactly one file, and a store is a folder. Pack the store into one file and sign that:
  `seqzarr.pack("rats.zarr", "rats.zarr.zip")`, then `seqzarr.open("https://.../rats.zarr.zip?X-Amz-...")`. Still only the needed
  parts are downloaded. The zip is not compressed further, and packed stores also open from disk. CloudFront links signed for a
  whole folder work without packing.
- **BAMs in the cloud** can be converted from their links, and here presigned links do work. They are streamed, not saved:
  `seqzarr.convert("rats.zarr", "genome.fa", ["https://.../rat1.bam?X-Amz-...", ...])`. Every BAM is read from start to end, so run this
  near the data. Sample names come from the file names.
- Convert stores made before 0.4.0 again for use over links. They work, but need more requests and cannot give estimates.

Measured with 64 simulated rats at 0.5× over 10 Mb, from a local web server with 40 ms added to every answer:

| `lossless` store of 26 MB (BAMs: 216 MB) | Downloaded | Requests | Time |
| --- | --- | --- | --- |
| Open and print | 0.09 MB | 5 | 0.14 s |
| 1 rat, 10 kb, mapping quality | 0.05 MB | 15 | 0.25 s |
| 1 rat, 10 kb, bases and qualities | 0.12 MB | 27 | 0.34 s |
| 1 rat, 1 Mb, bases and qualities | 0.60 MB | 60 | 0.35 s |
| 64 rats, 1 Mb, bases and qualities | 2.49 MB | 88 | 0.46 s |

## Order of the data

Rows are sorted by genome window (250 kb), then sample, then position. Samples that were appended follow as another block of the
same kind. A chunk holds 4,096 or 16,384 rows, so at low coverage several neighbouring samples share it.

BAMs should be sorted by position. If some are not, a warning lists them with the commands that sort them, and they are sorted on
the way. This took a third more time in a test and needs about the size of the BAM as free space (`temp=` names the folder).
`mode="exact"` refuses them, because it keeps the order of the file.

Milliseconds to select and load bases and qualities, 64 samples, two cores:

| `window` | 1 sample, 10 kb | 1 sample, 1 Mb | 1 sample, everything | All samples, 10 kb | All samples, 1 Mb |
| --- | --- | --- | --- | --- | --- |
| 100,000 | 3 | 10 | 93 | 10 | 97 |
| **250,000 (default)** | 4 | 6 | 49 | 22 | 93 |
| 1,000,000 | 4 | 5 | 23 | 75 | 102 |

Use a smaller window for many narrow regions across all samples, and a larger one for whole-genome work on single samples.
Pass BAMs in the order you will select them, such as by family or batch, because neighbouring samples are read together.

## What is kept

| Mode | Read names | Qualities | Bases | Tags |
| --- | --- | --- | --- | --- |
| `default` | Run, lane and a row number | Exact where the cohort disagrees and at mismatches, the sample's commonest value elsewhere | Likely sequencing errors corrected, with an undo log | XA and XS dropped |
| `lossless` | Run, lane and a row number | Exact | Exact | Exact |
| `exact` | Exact | Exact | Exact | Exact |

**The default is lossy.** Rounded qualities cannot be recovered. Do not use it to search for new mutations: error correction
also removes a real mutation that is seen in one read only. With fewer than about 10 reads pooled at each position, the default
keeps all qualities and corrects nothing, and says so.

Ambiguous bases such as R (A or G) are kept in every mode, with the bases that each one allows. `ds.sequence` and exported files
show the letter, while `ds.seq` has 4 there, as for N. With error correction, an N or an ambiguous base becomes the cohort's common
base when it allows that base and at least 3 other reads show it. This is marked and can be undone like any other correction.

Reads marked as duplicates by samtools or Picard are kept, mark included. `drop_duplicates=True` (`--drop-duplicates`) leaves them
out for good, which made stores of 36× human genomes with 8-11% duplicates 11-14% smaller. **Do not use it for ddGBS, other
restriction-enzyme libraries or amplicons:** many of their reads share both ends without being copies, and get marked anyway.

Exact stores keep names of any kind. Those with a pattern take little space, because their numbers and bases are stored as such:

| Bytes per pair, 3 human samples with 1.04 million pairs and names changed to each pattern | 0.9 | 0.10 |
| --- | --- | --- |
| `A00296:37:HFHHWDSXX:2:2529:1362:27430` | 5.6 | 4.5 |
| `...:27430:AGATGCGC+CTTGAAGA` | 19.7 | 8.5 |
| `...:27430:AAGGTGCT+TGCGAGGT:GTTCATTC`, the first two being the barcode | 17.0 | 6.6 |
| `...:27430_CCGGGATTTTTG` | 17.4 | 7.5 |
| `SRR06985.52569189` | 5.1 | 3.3 |
| `V350012345L2C004R0321682150` | 7.7 | 4.2 |
| `HWUSI-EAS100R:2:2529:1362:27430#0` | 9.8 | 5.4 |

Bases that random primers left in the names, as in Riptide libraries, mostly equal the genome next to the read. This makes them smaller
still: for three low-pass rats with such names, 3 million pairs, the exact store is 127 MB with 0.10 and was 169 MB with 0.9.
SeqZarr 0.9 and earlier cannot open exact stores made with 0.10. Default and lossless stores do not have this limit.

A sample may be merged from several runs, lanes and read groups. Each combination is stored once per sample and each fragment holds
only its number, or nothing when the sample has a single one.

Corrected reads are marked: `ds.corrected`, `ds.n_corrected`, and the tag `ec:i:N` in exported BAMs. `ds.seq_original` and
`export(..., original=True)` undo the correction. MD, NM, `=`/`X` CIGARs and the MC tag follow the corrected bases. MAPQ, clipping,
the edit distance inside SA tags and aligner-specific scores are left as the aligner wrote them.

## Measured

64 simulated rats, 0.5× over 10 Mb, real NovaSeq qualities, genome not counted. Times are for one core. Measured with version 0.5.

| | MB | Convert from BAM (s) | Read 1 Mb of all 64 samples (ms) |
| --- | --- | --- | --- |
| BAM | 215.9 | | 156 |
| CRAM 3.1 (samtools) | 36.3 | 14.8 | 448 |
| `exact` | 32.2 | 9.6 | 98 |
| `lossless` | 23.1 | 9.5 | 99 |
| `default` | 7.8 | 13.7 | 73 |

BAM is still faster for one whole sample and for regions of a few kilobases.

Real human genomes, 3 Mb of chromosome 20, with marked duplicates and XA tags, sizes in MB. Several read groups means that the
lanes of a sample were merged:

| | 0.5 `default` | 0.6 `default` | 0.5 `lossless` | 0.6 `lossless` |
| --- | --- | --- | --- | --- |
| 6 samples at 36×, several read groups | 21.6 | 11.9 | 49.9 | 40.4 |
| 6 samples at 36×, one read group | 13.5 | 11.9 | 41.9 | 40.4 |
| 240 samples at 0.9×, several read groups | 22.3 | 13.2 | 53.1 | 44.2 |
| 240 samples at 0.9×, one read group | 14.7 | 13.2 | 45.6 | 44.1 |

Stores written by older versions keep their size until they are converted again.

## Performance

- All cores are used by default; set `RAYON_NUM_THREADS` to limit them. Work is split by sample, column and chunk, so a cohort
  scales much better than a single large BAM. Set `SEQZARR_TIME=1` to print the time of each stage.
- Opening a store reads only its index. Genome pieces are decoded when a query needs them, so a mammalian genome opens quickly.
- The xarray view adds no measurable cost to the decoder: both read 1 Mb of 64 samples at the same speed.
- BAMs are streamed. Memory holds the genome and a few windows of all samples, not whole files.
- `ingest` keeps placed reads in a temporary folder next to the store until every sample is placed. Expect it to need about as
  much space as the gzipped FASTQ files, or choose another disk with `temp=`. Memory holds the genome index and `sort_mb`
  (512) of reads, whatever the number of samples: 8.9 million reads took 0.6 GB on a 10 Mb genome.
- The processor is the limit, not the disk. There is no GPU code.

## Limits

- Short reads only, up to 1,000 bases.
- All samples of a store must be aligned to the same genome. The FASTA may list its contigs in another order.
- Appending needs the store in a folder on disk, not behind a link or packed. Batches cannot be merged or removed yet: convert
  again for that. A conversion that is interrupted starts over.
- Links were tested against local servers, one of them imitating S3 with private buckets and signed links, not yet with a store in
  a real S3 bucket.
- `ingest` (FASTQ without an aligner) allows one gap per read, and no split reads: of a read that spans a break, the longer part is
  placed and the rest clipped. For structural variants, use BAMs from an aligner. Genomes above 4.29 Gb work, but were
  tested with one simulated genome of 4.5 Gb only. Expect about 4 bytes of memory per base of the genome.
- Opening a fast or archive store with plain `xr.open_zarr` needs `seqzarr.load_models(STORE)` first (a folder,
  packed store or link), and shows only stored columns. Use `xr.open_dataset`.

## Development

```
cargo test --release
pip install ".[test]" && pytest
cargo run --release --example simcohort -- ref.fa quals.fq.gz outdir 64 0.5   # simulated FASTQ of 64 samples at 0.5x
```

The other programs in `examples/` made the published measurements; the first lines of each say how to run it.

The layout is described in [docs/FORMAT.md](https://github.com/sanchestm/SEQZARR/blob/main/docs/FORMAT.md). Released under the MIT license.
