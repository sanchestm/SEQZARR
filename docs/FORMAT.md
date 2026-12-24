# Store layout, version 0.1

A store is a Zarr v3 group. Rows of `reads/` are sorted by genome window, then sample, then position.
All arrays use regular chunks inside `sharding_indexed` shards, and the root `zarr.json` holds consolidated metadata.

| Path | Shape | Content |
| --- | --- | --- |
| `index/read_ptr` | window × sample + 1 | First read of each cell |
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
