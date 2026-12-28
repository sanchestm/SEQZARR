# Store layout, version 0.2

A store is a Zarr v3 group. Rows of `reads/` are sorted by genome window, then sample, then position.
All arrays use regular chunks inside `sharding_indexed` shards, and the root `zarr.json` holds consolidated metadata.

| Path | Shape | Content |
| --- | --- | --- |
| `index/read_ptr` | window × sample + 1 | First read of each cell |
| `index/read_ptr_coarse` | every 1,024th cell | Tells which chunk of `read_ptr` holds a row, so the rest stays unread |
| `index/site_ptr`, `index/patch_ptr` | genome block + 1 | First site and first patch in every 262,144 bases |
| `index/*_ptr` (others) | read chunk + 1 | Where each run of 4,096 reads starts in the ragged arrays |
| `headers/text`, `ptr`, `read_groups` | | BAM headers one after another, where each starts, and read groups as JSON |
| `reads/mapq`, `cigar_id`, `tag_set`, `derived` | read | One value per read; `derived` marks fields that are recomputed |
| `reads/qual` | read × cycle | Qualities in sequencing order; 255 = past the end |
| `fragments/start`, `insert`, `second_first` | fragment | Pairs with flags 99/147 or 163/83, once per fragment |
| `singles/*`, `order/*` | exception | Reads outside such pairs, and unusual order at one position |
| `consensus/position`, `base` | patch | Where the cohort's common base differs from the genome |
| `consensus/variable_position`, `second_base` | site | Where the cohort varies |
| `branch/allele` | crossing | 0 = common base, 1 = second base, for each site that each aligned read crosses, in read order |
| `extra/off`, `base`, with `reads/n_extra` | difference | Every other base that differs from the common base |
| `lit/base` | base | Soft clips, insertions and reads without a position |
| `corrections/count` | read | Bases changed by error correction |
| `corrections/off`, `base`, `qual` | correction | Undo log |
| `tags/*` | ragged | One column per BAM tag, only where it cannot be recomputed |
| `templates/*` | fragment | Run and lane; tile and x/y only when names are kept |
| `mate/*` | exception | Mates that cannot be derived |
| `dict/cigar_*` | | Each distinct CIGAR once |
| `reference/base` | genome | Optional embedded genome, 0–4 = A C G T N |
| `models/*` | | Trained quality model |

The open profile uses only stock codecs (`bytes`, `zstd`, `crc32c`). It stores `reads/pos`, `flag`, `mate_fwd`, `n_sub` and
`sub/*` directly instead of `fragments/`, `singles/`, `order/`, `branch/` and `extra/`. Stores without a cohort pass
(lossless and exact) also use `sub/*`. The fast and archive profiles use the codecs `seqzarr.packfast`, `seqzarr.qualfast`,
`seqzarr.pack` and `seqzarr.qual`, defined by `src/rans.rs` and `src/codec.rs`.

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
outside the selection are absent, which Zarr reads as the fill value. `selection/rows` lists the selected rows as start, end pairs,
and `selection/windows` the genome windows for which the index is present. `content_id` is that of the original store.

Readers refuse stores of a later version than they know. SeqZarr up to 0.5.0 does not check.

With reduced qualities, `attributes.seqzarr.usual_quality` lists for each sample the value that stands for unremarkable
qualities. Stores without it use 37.

Stores of version 0.1 lack `read_ptr_coarse`, `site_ptr`, `patch_ptr`, `headers/` and `sizes`, and are still readable.
