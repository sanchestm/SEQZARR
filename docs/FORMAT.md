# Store layout, version 0.5

A store is a Zarr v3 group. Rows of `reads/` are sorted by genome window, then sample, then position.
All arrays use regular chunks inside `sharding_indexed` shards, and the root `zarr.json` holds consolidated metadata.
Columns with one small value per read or fragment have 16,384 values per chunk, the quality table 4,096 reads.
Empty arrays are absent.

| Path | Shape | Content |
| --- | --- | --- |
| `index/read_ptr` | window × sample + 1 | First read of each cell |
| `index/read_ptr_coarse` | every 1,024th cell | Tells which chunk of `read_ptr` holds a row, so the rest stays unread |
| `index/site_ptr`, `index/patch_ptr` | genome block + 1 | First site and first patch in every 262,144 bases |
| `index/*_ptr` (others) | read chunk + 1 | Where each run of 4,096 reads starts in the ragged arrays |
| `headers/text`, `ptr`, `read_groups` | | BAM headers one after another, where each starts, and read groups as JSON |
| `headers/sources` | | JSON, per sample: a list of [run number or 65535, lane, read group or null] |
| `reads/mapq`, `cigar_id`, `tag_set`, `derived` | read | One value per read; `derived` marks fields that are recomputed |
| `reads/qual` | read × cycle | Qualities in sequencing order; 255 = past the end |
| `fragments/start`, `insert`, `second_first` | fragment | Pairs with flags 99/147 or 163/83, once per fragment. `second_first`: bit 0 = read 2 is on the left, bit 1 = both reads are marked as duplicates |
| `reads/pos`, `pair_code` | read | Used instead of `fragments/` when smaller: 0 or 1 opens a pair (1 = read 2 first), +128 when both are marked as duplicates |
| `singles/*`, `order/*` | exception | Reads outside such pairs, and unusual order at one position |
| `consensus/position`, `base` | patch | Where the cohort's common base differs from the genome |
| `consensus/variable_position`, `second_base` | site | Where the cohort varies |
| `branch/allele` | crossing | 0 = common base, 1 = second base, for each site that each aligned read crosses, in read order |
| `ambiguous/read`, `offset`, `code` | ambiguous base | Bases that stand for several possible ones, other than N: row, offset in the read as aligned, and the BAM code with one bit for each of A, C, G and T that the base may be. In all other arrays they are N |
| `extra/off`, `base`, with `reads/n_extra` | difference | Every other base that differs from the common base |
| `lit/base` | base | Soft clips, insertions and reads without a position |
| `corrections/count` | read | Bases changed by error correction |
| `corrections/off`, `base`, `qual` | correction | Undo log |
| `templates/source` | fragment | Number in the sample's list in `headers/sources`: run, lane and read group in one. 0 is the commonest; absent when all are 0 |
| `templates/*` (others) | fragment | Read names, only when they are kept, as described below; run and lane in the open profile |
| `tags/*` | ragged | One column per BAM tag, only where it cannot be recomputed; text tags as described below |
| `mate/*` | exception | Mates that cannot be derived |
| `dict/cigar_*` | | Each distinct CIGAR once |
| `reference/base` | genome | Optional embedded genome, 0–4 = A C G T N |
| `batches/NAME/*` | | All of the above once more, for samples that were appended |
| `models/*` | | Trained quality model |

The open profile uses only stock codecs (`bytes`, `zstd`, `crc32c`). It stores `reads/pos`, `flag`, `mate_fwd`, `n_sub` and
`sub/*` directly instead of `fragments/`, `singles/`, `order/`, `branch/` and `extra/`. Stores without a cohort pass
(lossless and exact) also use `sub/*`. The fast and archive profiles use the codecs `seqzarr.packfast`, `seqzarr.qualfast`,
`seqzarr.pack` and `seqzarr.qual`, defined by `src/rans.rs` and `src/codec.rs`.

Genome offsets in `consensus/` are uint32, and uint64 for a genome of more than 2³² bases.

## Appended samples

`attributes.seqzarr.batches` lists the folders of appended samples, oldest first, such as `batches/0001-5f3a9c01`. The number
counts up, and the rest is a hash of the files. Each folder is a group with the same arrays and attributes as the root, and with
its own index, dictionaries, quality model and hashes. Nothing outside it changes, except the root `zarr.json`, which is replaced
last and in one step. A folder in `batches/` that is not listed is left from an append that did not finish.

- Rows and samples of a batch follow those of the batches before it, the root coming first. Window, contigs and genome are those
  of the root: `reference` is `"store"` in a batch.
- `consensus/` in a batch lists only what is new. The common and second bases of all earlier batches hold as well, and
  `branch/allele` counts the sites of both. Batches never list the same position twice.
- The content ID of the whole store is the BLAKE3 hash of the content IDs of its parts, written one after another as hex text.
  Without batches it is that of the root.
- `attributes.seqzarr.asked` holds the options of the conversion, which later batches follow.

## Read names

A name that starts like those of Illumina, `RUN:LANE:TILE:X:Y` with a run of three fields, is this start and a rest, which can be empty.
Tile is at most 65,535, and x and y are below 10⁹; all three are plain numbers without leading zeros. Any other name is all rest,
and has run number 65535 in `headers/sources`.

The open profile has `templates/tile`, `x`, `y`, and the rest as text in `name_len` and `name_bytes`. The fast and archive profiles
have these columns since version 0.5. All-zero chunks are absent, and so are columns that nothing uses.

| Path | Content |
| --- | --- |
| `templates/tile` | Last two digits of the tile in the low byte, the digits before in the high byte. A low byte of 100 or more stands for tile 25600 + 156 × high + low - 100 |
| `templates/x`, `y` | Steps on the grid of the run, see below, or x and y |
| `templates/shape` | Entry in `dict/name_shape`, 65535 = the rest is kept as text |
| `templates/name_len`, `name_bytes` | Length and characters of what is kept as text |
| `templates/number_0`, `number_1`, ... | First, second, ... number in the rest |
| `templates/bases_0`, `bases_1`, ... | Bases in the rest, 16 per value |
| `dict/name_shape` | Distinct shapes, each ended by a zero byte |
| `dict/grid` | Values of x and y at the steps of all grids |

**Shapes.** A shape is the rest with its values replaced by marks. All characters above 32 stand for themselves.

| Mark | Followed by | Stands for |
| --- | --- | --- |
| 1 | | A number |
| 2 | its width | A number with leading zeros |
| 3 | how many bases, the count of N plus 1, place plus 1 of each N | 4 to 32 bases |
| 4 | | A UUID in lower case, from four numbers |

Bases take two bits each, A C G T = 0 to 3, the last base lowest and 0 for N. A piece of more than 16 bases takes two values,
the low 32 bits first.

`attributes.seqzarr.names` tells how to get from the stored values to those of the name:

- `usual` lists for each sample a shape, numbers and pieces of bases. The usual shape and shape 0 are swapped. Stored numbers and
  bases are combined with the usual ones by exclusive or.
- `bases_like` says for each piece of bases what else it is combined with by exclusive or: 0 = nothing, 1 = the 32 bases of the
  genome just before read 1, 2 = those before read 2. They are in the direction of the read, the nearest one lowest, with 0 for N and
  beyond the ends of a contig. Soft clips count as part of the read. The value is 0 for a read without a
  position, and for a mate that is not in the same window.
- `grid_of_run` gives the grid of each run, or null when x and y are stored as they are.
- `grids` has for each grid `steps`, where its x values start, where its y values start and where they end in `dict/grid`. With
  `hexagonal` 0 or 1, the steps of x and y always add up to an even or odd number, and `templates/y` holds half the step of y. A fragment
  that is not on the grid has 65,536 added to both x and y.

The content ID covers tile, x, y and the rest as text, not these columns. Stores before version 0.5 have the parts as in the open
profile, with a name that has more fields after y all in `name_bytes`.

## Text tags

The fast and archive profiles store the tag `XX` in these parts, each present only when needed. The open profile has plain
`tags/XX_len`, `XX_bytes` and `XX_ptr` instead.

| Path | Content |
| --- | --- |
| `dict/tag_XX` | Repeated values once, each ended by a zero byte |
| `tags/XX_id` | Number in the dictionary for each read with the tag, 65535 = kept as text. Absent when every value is number 0 |
| `tags/XX_at` | Values before each run of 4,096 reads |
| `tags/XX_lens`, `XX_bytes` | Length and bytes of the values kept as text; `XX_lens_at` and `XX_ptr` say where each run of 4,096 reads starts |
| `tags/XA_n`, `XA_hit_at` | Places in each XA value, 0 = kept as text, and places before each run of 4,096 reads |
| `tags/XA_contig`, `XA_pos`, `XA_cigar`, `XA_nm` | One value per place: contig × 2 + 1 on the reverse strand, 1-based position, number in `dict/XA_cigar`, NM |

RG is stored here only for reads whose read group differs from that of their fragment. An XA value is split only when putting
the parts together gives exactly the same text.

## Proteins

The optional folder `proteins/` holds one protein FASTA. Like a batch of appended samples it is a store of its own, with its own hashes
and content ID, listed as a group in the root `zarr.json`; adding it changes nothing else. `attributes.seqzarr` of the group gives
`letters` (what each residue number means), `block` (256, proteins per entry of the `*_ptr` arrays), `proteins` (how many) and
`line_width` of the FASTA. Codecs, checksums and shards are those of the reads.

| Path | Content |
| --- | --- |
| `residue` | Amino acids seen for the first time, protein after protein |
| `length`, `n_copy` | Per protein: residues, and stretches copied from `residue` |
| `copy_after`, `copy_length` | Per copy: new residues before it, and its length |
| `copy_step` | Per copy: its place in `residue` minus the expected place, zigzag coded (0, -1, 1, -2, ...) |
| `id`, `description` | Names, and the rest of the header lines with the space before it, one per line |
| `n_case`, `case_length` | Only when there are small letters: lengths of capital, small, capital, ... stretches of each protein |
| `*_ptr` | Where each block of proteins starts in the arrays above, and the end |

A protein is `copy_after` new residues, then a copy, and so on, and then the new residues still missing to its `length`. New residues
follow each other in `residue`, for each block from its `residue_ptr`. The expected place of a copy is the end of the copy before
it plus its `copy_after`. For the first copy of a protein, the place of the first copy of the last protein with copies in the same
block, minus the `copy_after` of that copy, stands in for the end of the copy before it; at the start of a block it is 0.
Copies always lie in `residue`, so none needs another one.

The content ID of the reads does not cover the proteins. A store that holds only proteins has the layout `proteins` and nothing
else in its root. The store version stays the same, because readers that do not know the group ignore it.

## Content ID

`content_id` is a BLAKE3 hash over the plain values, so it is the same in every profile. Each file also has its own hash.

## Reading over a link

1. Read the root `zarr.json`. It describes every array, and `attributes.seqzarr.integrity.sizes` gives the size of every shard.
2. The index of a shard is its last `16 × chunks + 4` bytes. Read only the part of it that is needed. Shards up to 64 KB are
   fetched whole.
3. `read_ptr` turns samples and windows into rows, rows into chunks, and the shard index turns chunks into byte ranges.

A packed store is the same folder in one zip file without compression. The root `zarr.json` is the last file, preceded by the
small indexes, so that one request for the last 128 KB usually finds the zip directory and what opening needs. Names may share a
leading folder. Zip64 is supported.

## Saved selections

`attributes.seqzarr.selection` marks a store that holds part of another one. Arrays keep their full shape and row numbers; chunks
outside the selection are absent, which Zarr reads as the fill value. Batches stay batches, and the root lists the files of all. `selection/rows` lists the selected rows as start, end pairs,
and `selection/windows` the genome windows for which the index is present. `content_id` is that of the original store.

Readers refuse stores of a later version than they know. SeqZarr up to 0.5.0 does not check. Stores say version 0.5 only when they
have names as columns, which SeqZarr 0.10 introduced, and 0.4 only when they have batches, ambiguous bases or a genome of more than
2³² bases. All others say 0.3, which SeqZarr 0.6 reads too.

`attributes.seqzarr.dropped_duplicates` counts the reads left out of each sample by `--drop-duplicates`; null when not asked for.

`attributes.seqzarr.genome` is null, or tells which named genome `ingest` used: `name`, and `chosen`, either `"by name"` or
`"from the reads"`. The latter comes with `found`, the share of the looked up 21-mers that it has, and `next`, the same for the
genome that fitted second best. It is for information only.

With reduced qualities, `attributes.seqzarr.usual_quality` lists for each sample the value that stands for unremarkable
qualities. Stores without it use 37.

Stores of versions 0.1 and 0.2 have `templates/run_id` and `lane` in every profile, an RG column when a sample has several read
groups, all text tags as in the open profile, and marked duplicates among the exceptions. They are still
readable. Their `content_id` differs from that of version 0.3 only when reads use another read group than the first one of the header.

Stores of version 0.1 also lack `read_ptr_coarse`, `site_ptr`, `patch_ptr`, `headers/` and `sizes`, and are still readable.
