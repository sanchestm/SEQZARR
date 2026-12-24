"""Compare a store with the BAMs it was made from, read by read, through xarray.

    python tests/compare_with_bam.py STORE BAM...

Works for every mode. Bases are compared as sequenced; qualities only when the store kept them all.
"""
import sys
from pathlib import Path

import numpy as np
import pysam
import xarray as xr

ds = xr.open_dataset(sys.argv[1], engine="seqzarr")
letters, complement = np.frombuffer(b"ACGTN", "u1"), np.array([3, 2, 1, 0, 4])
seq = "seq_original" if "seq_original" in ds else "seq"
if seq == "seq" and ds.attrs["base_correction"] != "none":
    seq = None
    print("corrected without an undo log: bases are not compared")
total = 0
for path in sys.argv[2:]:
    r = ds.sel(sample=Path(path).stem).isel(read=slice(0, 20_000)).load()
    with pysam.AlignmentFile(path, check_sq=False) as f:
        for i, x in zip(range(r.sizes["read"]), f.fetch(until_eof=True)):
            n = x.query_length
            back = slice(None, None, -1) if x.is_reverse else slice(None)
            assert (r.pos.values[i], r.flag.values[i], r.mapq.values[i]) == (x.reference_start, x.flag, x.mapping_quality), (path, i)
            if seq:
                s = r[seq].values[i, :n][back]
                assert letters[complement[s] if x.is_reverse else s].tobytes().decode() == x.query_sequence, (path, i)
            if ds.attrs["quality_policy"] == "exact":
                assert (r.qual.values[i, :n][back] == np.array(x.query_qualities)).all(), (path, i)
            total += 1
print(f"{total} reads agree with pysam")
