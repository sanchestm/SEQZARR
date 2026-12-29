"""The xarray engine: xr.open_dataset(STORE, engine="seqzarr").

Everything is lazy. `.sel(sample=..., contig=..., pos=slice(...))` finds the rows through the store's index, and data is read
only when values are needed.
"""
import builtins
import json
import os
import re
import sys
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor, wait
from functools import cached_property
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from xarray.backends import BackendArray, BackendEntrypoint
from xarray.core import indexing
from xarray.core.indexes import Index, IndexSelResult

from . import _core

LETTER_BYTES = np.frombuffer(b"ACGTN", "u1")
AMBIGUOUS = b"=ACMGRSVTWYHKDBN"  # by the bases allowed: A = 1, C = 2, G = 4, T = 8
LETTERS = np.array(list("ACGTN"), dtype=object)
MISSING_INT = -(2**31)
TAGS = {"AS": ": alignment score", "NM": ": number of differences from the genome", "MQ": ": mapping quality of the mate", "XS": ": score of the second-best place"}
TYPES = {"reads/length": "u2", "corrections/count": "u2", "reads/cigar_id": "u4"}
ONLY_PROTEINS = "this store holds only proteins"  # said by the Rust reader
GROUPS = ("reads", "alleles", "coverage", "proteins")


class Store:
    """What the view knows about a store without reading data. The Rust reader opens on first use, and again after pickling."""

    def __init__(self, path, fasta=None, options=None):
        path = os.fspath(path)
        self.remote = "://" in path
        self.path, self.fasta, self.options = path if self.remote else os.path.abspath(path), None if fasta is None else os.fspath(fasta), options
        meta, facts = (json.loads(x) for x in self.core.meta())
        self.facts = facts  # about the first samples and all appended ones together
        self.arrays = {k: v for k, v in meta["consolidated_metadata"]["metadata"].items() if v["node_type"] == "array"}
        self.info = m = meta["attributes"]["seqzarr"]
        if m["layout"] != "short":
            raise ValueError(f"{self.name} is not a SeqZarr read store; open it with xr.open_zarr")
        self.samples, self.window = facts["samples"], m["window"]
        self.selection = m.get("selection")  # set when this is a saved part of a larger store
        self.contigs = [c["name"] for c in m["contigs"]]
        self.lengths = [c["length"] for c in m["contigs"]]
        self.recent = {}  # last allele counts
        # windows are numbered through the genome, contig by contig; one last window holds reads without a position
        self.first_window = np.cumsum([0] + [-(-n // self.window) for n in self.lengths])
        self.n_reads = facts["n_reads"]
        self.id = (facts["content_id"], None if self.selection is None else self.path)

    @property
    def name(self):
        """The path without the query of a link, which may hold a signature."""
        return self.path.split("?")[0] if self.remote else self.path

    def __getstate__(self):
        return {"path": self.path, "fasta": self.fasta, "options": self.options}

    def __setstate__(self, s):
        self.__init__(**s)

    @cached_property
    def core(self):
        return _core.Cohort(self.path, self.fasta, self.options)

    @cached_property
    def original(self):
        return self.core.as_sequenced()

    @cached_property
    def cigars(self):
        text, span = self.core.cigars()
        return np.array(text, dtype=object), np.array(span, dtype=np.int32)

    @cached_property
    def sites(self):
        """Genome offset and second base of every variable site."""
        return self.core.sites()

    def raw(self, path, ranges):
        x = self.core.column(ranges, path)
        return x.reshape(-1, self.facts["cycles"]) if path == "reads/qual" else x.view(TYPES.get(path) or self.arrays[path]["data_type"])


def _ranges(rows):
    """Sorted row numbers as a list of (start, stop)."""
    if len(rows) == 0:
        return []
    cut = np.flatnonzero(np.diff(rows) != 1) + 1
    return list(zip(rows[np.r_[0, cut]].tolist(), (rows[np.r_[cut - 1, len(rows) - 1]] + 1).tolist()))


def _spans(rows, gap=4096):
    """Rows as a list of (start, stop), with gaps shorter than a chunk filled in: reading them costs nothing extra."""
    if isinstance(rows, slice):
        return [(rows.start, rows.stop)] if rows.start < rows.stop else []
    if len(rows) == 0:
        return []
    rows = rows if (np.diff(rows) > 0).all() else np.unique(rows)
    cut = np.flatnonzero(np.diff(rows) > gap) + 1
    return list(zip(rows[np.r_[0, cut]].tolist(), (rows[np.r_[cut - 1, len(rows) - 1]] + 1).tolist()))


class Column(BackendArray):
    """A column on disk or a computed one. `kind` names how to get it; `get(ranges)` returns whole rows."""

    def __init__(self, store, kind, dtype, shape, name=None):
        self.store, self.kind, self.name = store, kind, name
        self.dtype, self.shape = np.dtype(dtype), tuple(shape)

    def __getitem__(self, key):
        return indexing.explicit_indexing_adapter(key, self.shape, indexing.IndexingSupport.OUTER, self._get)

    def _get(self, key):
        r, rest = key[0], key[1:]
        if isinstance(r, (int, np.integer)):
            return self._read([(int(r), int(r) + 1)])[(0, *rest)]
        if isinstance(r, slice) and r.step in (None, 1):
            a, b, _ = r.indices(self.shape[0])
            return self._read([(a, b)] if a < b else [])[(slice(None), *rest)]
        rows = np.arange(self.shape[0])[r] if isinstance(r, slice) else np.asarray(r)
        if len(rows) == 0 or (np.diff(rows) > 0).all():
            return self._read(_ranges(rows))[(slice(None), *rest)]
        rows, back = np.unique(rows, return_inverse=True)
        return self._read(_ranges(rows))[back][(slice(None), *rest)]

    def _read(self, ranges):
        if not ranges:
            return np.empty((0, *self.shape[1:]), self.dtype)
        s, k = self.store, self.kind
        if k == "stored":
            return s.raw(self.name, ranges)
        if k == "seq":
            return (s.original if self.name else s.core).seq(ranges, self.shape[1])
        if k == "ref_pos":
            return s.core.ref_positions(ranges, self.shape[1])
        if k == "base_at":
            return LETTERS[s.core.site_bases(ranges, self.name)]
        if k == "reverse":
            return s.core.flags(ranges) & 16 != 0
        if k == "sequence":
            raw = LETTER_BYTES[np.minimum(s.core.seq(ranges, self.name), 4)]
            if s.facts["ambiguous"]:
                for i, k, allowed in s.core.ambiguous(ranges):
                    if raw[i, k] == ord("N"):  # not replaced by error correction
                        raw[i, k] = AMBIGUOUS[allowed]
            n = s.raw("reads/length", ranges) if s.facts["read_length"] is None else np.full(len(raw), s.facts["read_length"])
            out = np.empty(len(raw), dtype=object)
            out[:] = [r[:m].tobytes().decode() for r, m in zip(raw, n)]
            return out
        if k == "pos":
            return s.core.positions(ranges)
        if k == "end":
            return s.core.positions(ranges) + s.cigars[1][s.raw("reads/cigar_id", ranges)]
        if k == "flag":
            return s.core.flags(ranges)
        if k == "mate_fwd":
            return s.core.mates(ranges)
        if k == "tag":
            return s.core.int_tag(ranges, self.name)
        if k == "cigar":
            return s.cigars[0][s.raw("reads/cigar_id", ranges)]
        if k == "corrected":
            return s.raw("corrections/count", ranges) > 0
        if k == "constant":
            return np.full(sum(b - a for a, b in ranges), self.name, self.dtype)
        window, sample = s.core.locate(ranges)
        if k == "sample":
            return np.array(s.samples, dtype=object)[sample]
        names = np.array([*s.contigs, "*"], dtype=object)
        return names[np.searchsorted(s.first_window, window, side="right") - 1]


class ProteinStore:
    """The proteins of a store. Opens on first use, and again after pickling."""

    def __init__(self, path, options=None):
        path = os.fspath(path)
        self.path, self.options = path if "://" in path else os.path.abspath(path), options

    def __getstate__(self):
        return {"path": self.path, "options": self.options}

    def __setstate__(self, s):
        self.__init__(**s)

    @cached_property
    def core(self):
        return _core.Proteins(self.path, self.options)

    @cached_property
    def ids(self):
        return self.core.ids()


class ProteinColumn(Column):
    """Lengths, sequences or descriptions of proteins."""

    def _read(self, ranges):
        x = getattr(self.store.core, self.kind)(ranges) if ranges else []
        if self.dtype != object:
            return np.asarray(x, self.dtype)
        out = np.empty(len(x), dtype=object)
        out[:] = x
        return out


class Coverage(BackendArray):
    """[window, sample] number of reads, from the index of the store."""

    def __init__(self, store, shape):
        self.store, self.shape, self.dtype = store, shape, np.dtype("int64")

    def __getitem__(self, key):
        return indexing.explicit_indexing_adapter(key, self.shape, indexing.IndexingSupport.OUTER, self._get)

    def _get(self, key):
        w = np.arange(self.shape[0])[key[0]]
        out = self.store.core.n_reads(np.atleast_1d(w).tolist())
        return out[0][key[1]] if w.ndim == 0 else out[:, key[1]]


class Alleles(BackendArray):
    """[variant, sample] read counts, computed from the reads when asked for."""

    def __init__(self, store, which, shape, min_quality, min_mapq):
        self.store, self.which, self.args = store, which, (min_quality, min_mapq)
        self.shape, self.dtype = shape, np.dtype("uint16")

    def __getitem__(self, key):
        return indexing.explicit_indexing_adapter(key, self.shape, indexing.IndexingSupport.OUTER, self._get)

    def _both(self, a, b, samples):
        """Both bases are counted in one pass; keep the last few results, because the two tables are usually read together."""
        key, kept = (a, b, samples.tobytes(), self.args), self.store.recent
        if key not in kept:
            kept[key] = self.store.core.alleles(a, b, samples.tolist(), *self.args)
            while len(kept) > 4:
                kept.pop(next(iter(kept)), None)
        return kept.get(key) or self.store.core.alleles(a, b, samples.tolist(), *self.args)

    def _get(self, key):
        v, s = (np.arange(n)[k] for k, n in zip(key, self.shape))
        sv, ss = np.atleast_1d(v), np.atleast_1d(s)
        if sv.size == 0 or ss.size == 0:
            out = np.zeros((sv.size, ss.size), self.dtype)
        else:
            uv, us = np.unique(sv), np.unique(ss)
            # variants far apart are fetched separately
            cut = np.flatnonzero(np.diff(uv) > 2000) + 1
            parts = []
            for u in np.split(uv, cut):
                a, b = int(u[0]), int(u[-1]) + 1
                parts.append(self._both(a, b, us)[self.which][u - a])
            out = np.concatenate(parts)[np.ix_(np.searchsorted(uv, sv), np.searchsorted(us, ss))]
        return out[(0 if v.ndim == 0 else slice(None), 0 if s.ndim == 0 else slice(None))]


class Preview(indexing.LazilyIndexedArray):
    """A lazy coordinate that still shows its first and last value when printed."""

    __slots__ = ()

    def _repr_inline_(self, max_width):
        n = self.shape[0] if self.ndim else 0
        source = self.array
        if n and getattr(source, "kind", "") == "pos" and source.store.remote:
            return "..."  # printing a dataset should not start downloads
        if n == 0:
            return "" if self.ndim else str(np.asarray(self.get_duck_array()))
        ends = [np.asarray(self[indexing.BasicIndexer((slice(i, i + 1),))].get_duck_array())[0] for i in (0, n - 1)]
        a, b = (repr(x) if isinstance(x, str) else str(x) for x in ends)
        return a if n == 1 else f"{a} ... {b}"


def _bounds(pos, what="pos"):
    """A label for `pos` as a half-open interval. Like every xarray label slice, slice(a, b) includes b."""
    if isinstance(pos, slice):
        if pos.step not in (None, 1):
            raise ValueError(f"{what} slices cannot have a step")
        return 0 if pos.start is None else max(int(pos.start), 0), 2**62 if pos.stop is None else int(pos.stop) + 1
    p = np.asarray(getattr(pos, "values", pos))
    if p.ndim:
        raise ValueError(f"select {what} with one number or a slice")
    return int(p), int(p) + 1


def _names(label, known, what):
    """A label for sample or contig as sorted positions in `known`."""
    if isinstance(label, slice):
        at = [None if x is None else _names(x, known, what)[0] for x in (label.start, label.stop)]
        return list(range(at[0] or 0, len(known) if at[1] is None else at[1] + 1))[:: label.step]
    label = getattr(label, "values", label)
    out = set()
    for x in np.atleast_1d(np.asarray(label, dtype=object)):
        if what == "contig" and x not in known:  # 11 and chr11 are the same
            x = next((y for y in (f"chr{x}", str(x).removeprefix("chr")) if y in known), x)
        if x not in known:
            raise KeyError(f"no {what} {x!r} in this store")
        out.add(known.index(x) if isinstance(known, list) else known[x])
    return sorted(out)


class ReadIndex(Index):
    """Label-based selection of reads by sample, contig and start position, without loading any coordinate."""

    def __init__(self, store, rows, names=None, dim="read"):
        self.store, self.rows = store, rows  # rows: a slice or an array of row numbers in the store
        self.names, self.dim = names or {"sample": "sample", "contig": "contig", "pos": "pos"}, dim  # after renaming

    def __len__(self):
        return len(self.rows) if isinstance(self.rows, np.ndarray) else self.rows.stop - self.rows.start

    def create_variables(self, variables=None):
        n = self.store.n_reads
        make = {"sample": ("sample", object, {}), "contig": ("contig", object, {}),
                "pos": ("pos", "int32", {"long_name": "first aligned base, 0-based", "missing_value": -1})}
        out = {}
        for k in variables if variables is not None else self.names:
            kind, dtype, attrs = make[self.names[k]]
            whole = Preview(Column(self.store, kind, dtype, (n,)))
            key = indexing.BasicIndexer((self.rows,)) if isinstance(self.rows, slice) else indexing.OuterIndexer((self.rows,))
            data = whole[key] if isinstance(self.rows, slice) else whole._oindex_get(key)
            out[k] = xr.Variable(self.dim, data, attrs)
        return out

    def rename(self, name_dict, dims_dict):
        names = {name_dict.get(k, k): v for k, v in self.names.items()}
        return ReadIndex(self.store, self.rows, names, dims_dict.get(self.dim, self.dim))

    def _take(self, k):
        k = getattr(k, "values", k)
        if isinstance(k, slice):
            if isinstance(self.rows, np.ndarray):
                return self.rows[k]
            r = range(self.rows.start, self.rows.stop)[k]
            return slice(r.start, max(r.start, r.stop)) if r.step == 1 else np.arange(r.start, r.stop, r.step)
        k = np.asarray(k)
        if k.dtype == bool:
            k = np.flatnonzero(k)
        return self.rows[k] if isinstance(self.rows, np.ndarray) else self.rows.start + np.where(k < 0, k + len(self), k)

    def isel(self, indexers):
        k = indexers[self.dim]
        if np.ndim(getattr(k, "values", k)) == 0 and not isinstance(k, slice):
            return None  # one read: the coordinates become plain values
        if np.ndim(getattr(k, "values", k)) > 1:
            return None
        return ReadIndex(self.store, self._take(k), self.names, self.dim)

    def ranges(self, sample=None, contig=None, pos=None, overlap=False):
        """Row ranges in the store that match the labels."""
        s, within = self.store, _spans(self.rows)
        if sample is None and contig is None and pos is None:
            return [(0, s.n_reads)]
        who = list(range(len(s.samples))) if sample is None else _names(sample, s.samples, "sample")
        where = list(range(len(s.contigs) + 1)) if contig is None else _names(contig, [*s.contigs, "*"], "contig")
        if pos is not None:
            where = [t for t in where if t < len(s.contigs)]
            if contig is None and len(where) > 1:
                where = s.core.contigs_of_rows(within)
                if len(where) > 1:
                    raise KeyError("this store has several contigs: select contig=... together with pos")
        return s.core.select(where, None if pos is None else _bounds(pos), who, overlap, within)

    def _cells(self, windows, who):
        return self.store.core.cell_rows(np.asarray(windows).tolist(), list(who))

    def locate(self, ranges):
        """Positions in this selection of the rows inside `ranges`."""
        ranges = [r for r in ranges if r[0] < r[1]]
        if isinstance(self.rows, slice):
            lo, hi = self.rows.start, self.rows.stop
            cut = [(max(a, lo) - lo, min(b, hi) - lo) for a, b in ranges if a < hi and b > lo]
            if not cut:
                return slice(0, 0)
            if all(x[1] == y[0] for x, y in zip(cut, cut[1:])):
                return slice(cut[0][0], cut[-1][1])
            return np.concatenate([np.arange(a, b) for a, b in cut])
        if not ranges:
            return slice(0, 0)
        a, b = np.array(ranges).T
        i = np.searchsorted(a, self.rows, side="right") - 1
        return np.flatnonzero((i >= 0) & (self.rows < b[np.maximum(i, 0)]))

    def sel(self, labels, method=None, tolerance=None):
        if method is not None or tolerance is not None:
            raise ValueError("method and tolerance are not supported here")
        return IndexSelResult({self.dim: self.locate(self.ranges(**{self.names[k]: v for k, v in labels.items()}))})

    def equals(self, other, **kwargs):
        if not isinstance(other, ReadIndex) or other.store.id != self.store.id or len(self) != len(other):
            return False
        whole = (isinstance(x.rows, slice) for x in (self, other))
        return self.rows == other.rows if all(whole) else np.array_equal(self.numbers(), other.numbers())

    def numbers(self):
        return self.rows if isinstance(self.rows, np.ndarray) else np.arange(self.rows.start, self.rows.stop)

    @classmethod
    def concat(cls, indexes, dim, positions=None):
        if len({x.store.id for x in indexes}) > 1:
            raise ValueError("reads of different stores: drop the coordinates sample, contig and pos before joining them")
        rows = np.concatenate([x.numbers() for x in indexes])
        if positions is not None:
            rows = rows[np.argsort(np.concatenate([np.asarray(p) for p in positions]))]
        return cls(indexes[0].store, rows, indexes[0].names, dim)

    def __repr__(self):
        return f"ReadIndex({len(self)} reads)"

    def _repr_inline_(self, max_width):
        return repr(self)


class GenomeIndex(Index):
    """Selection by contig and position along a sorted dimension such as variant or window."""

    def __init__(self, dim, contigs, contig, pos, names):
        self.dim, self.contigs, self.contig, self.pos, self.names = dim, contigs, contig, pos, names

    def create_variables(self, variables=None):
        out = {}
        c, p = self.names
        for k in variables if variables is not None else self.names:
            attrs = dict(variables[k].attrs) if variables is not None else {}
            data = np.array(self.contigs, dtype=object)[self.contig] if k == c else self.pos
            out[k] = xr.Variable(self.dim, data, attrs)
        return out

    def isel(self, indexers):
        k = getattr(indexers[self.dim], "values", indexers[self.dim])
        if not isinstance(k, slice) and np.ndim(k) != 1:
            return None
        return GenomeIndex(self.dim, self.contigs, self.contig[k], self.pos[k], self.names)

    def sel(self, labels, method=None, tolerance=None):
        c, p = self.names
        keep = np.ones(len(self.pos), bool)
        if c in labels:
            keep = np.isin(self.contig, _names(labels[c], self.contigs, "contig"))
        if p in labels:
            if len(np.unique(self.contig[keep])) > 1:
                raise KeyError(f"several contigs here: select {c}=... together with {p}")
            a, b = _bounds(labels[p], p)
            keep &= (self.pos >= a) & (self.pos < b)
        at = np.flatnonzero(keep)
        return IndexSelResult({self.dim: slice(int(at[0]), int(at[-1]) + 1) if len(at) and at[-1] - at[0] + 1 == len(at) else at})

    def equals(self, other, **kwargs):
        return isinstance(other, GenomeIndex) and np.array_equal(self.contig, other.contig) and np.array_equal(self.pos, other.pos)

    def __repr__(self):
        return f"GenomeIndex({self.dim}: {len(self.pos)})"

    def _repr_inline_(self, max_width):
        return repr(self)


def _attrs(s):
    c = s.facts["base_correction"]
    return {"source": s.name, "content_id": s.facts["content_id"], "quality_policy": " and ".join(s.facts["quality_policy"]),
            "base_correction": f"minimum probability {c['min_probability']}" if c else "none"}


def _reads(s):
    n = s.n_reads
    cycles = s.facts["cycles"]
    v = {}

    def add(name, kind, dtype, dims=("read",), arg=None, **attrs):
        shape = (n,) if dims == ("read",) else (n, cycles)
        x = xr.Variable(dims, indexing.LazilyIndexedArray(Column(s, kind, dtype, shape, arg)), attrs)
        x.encoding["preferred_chunks"] = {"read": 65536, **({"cycle": cycles} if len(dims) > 1 else {})}
        v[name] = x

    both = ("read", "cycle")
    bases = {"flag_values": [0, 1, 2, 3, 4], "flag_meanings": "A C G T N", "missing_value": 255}
    add("sequence", "sequence", object, arg=cycles, long_name="bases as text, in sequencing order")
    add("seq", "seq", "uint8", both, long_name="base, in sequencing order", **bases)
    add("qual", "stored", "uint8", both, "reads/qual", long_name="base quality, in sequencing order", missing_value=255)
    policy = [p for p in s.facts["quality_policy"] if p != "exact"]
    if policy:
        note = "reduced when stored, so read averages mean little: convert with mode='lossless' to analyse qualities"
        if policy[0].startswith(("auto", "sites")):
            usual = " or ".join(map(str, sorted(set(s.facts["usual_quality"] or [37]))))
            note = f"{usual} stands for any unremarkable quality; exact at variable sites and mismatches. " + note
        v["qual"].attrs["note"] = note
    add("ref_pos", "ref_pos", "int32", both, long_name="genome position of each base, 0-based; -1 for clipped and inserted bases", missing_value=-1)
    add("reverse", "reverse", bool, long_name="read lies on the reverse strand, so its bases are the complement of the genome's")
    add("flag", "flag", "uint16", long_name="SAM flag, a number that packs yes/no facts such as paired, reverse strand or unmapped")
    add("mapq", "stored", "uint8", arg="reads/mapq", long_name="mapping quality: confidence that the read is placed correctly, 0 to 60 for most aligners")
    add("end", "end", "int32", long_name="position after the last aligned base, 0-based")
    add("cigar", "cigar", object, long_name="CIGAR: how the read lines up with the genome, such as 75M1D15M")
    add("mate_fwd", "mate_fwd", "uint32", long_name="rows forward to the mate, 0 when it is not further down in this window")
    if s.facts["read_length"] is None:
        add("length", "stored", "uint16", arg="reads/length", long_name="read length")
    else:
        add("length", "constant", "uint16", arg=s.facts["read_length"], long_name="read length")
    if s.facts["base_correction"]:
        add("corrected", "corrected", bool, long_name="at least one base was changed by error correction")
        add("n_corrected", "stored", "uint16", arg="corrections/count", long_name="bases changed by error correction")
        if s.facts["base_correction"]["undo_log"]:
            add("seq_original", "seq", "uint8", both, True, long_name="base as sequenced, corrections undone", **bases)
    tags = {t[i:i + 2] for t in s.facts["tag_sets"] for i in range(0, len(t), 3) if t[i + 2] in "cCsSiI"}
    for t in sorted(tags):
        add(f"tag_{t}", "tag", "int32", arg=t, long_name=f"BAM tag {t}{TAGS.get(t, '')}", missing_value=MISSING_INT)
    index = ReadIndex(s, slice(0, n))
    coords = xr.Coordinates(index.create_variables(), indexes=dict.fromkeys(("sample", "contig", "pos"), index))
    ds = xr.Dataset(v, coords=coords, attrs=_attrs(s))
    if s.selection is not None:
        # a saved part of a larger store: show the rows and columns that were saved
        ds = ds[[c for c in ds.data_vars if c in s.selection["columns"]]]
        r = s.raw("selection/rows", [(0, s.arrays["selection/rows"]["shape"][0])]).astype(np.int64).reshape(-1, 2)
        one = len(r) == 1
        ds = ds.isel(read=slice(int(r[0, 0]), int(r[0, 1])) if one else np.concatenate([np.arange(a, b) for a, b in r] or [np.zeros(0, np.int64)]))
        ds.attrs["selected_from"] = s.selection["source"]
    return ds.assign_coords(cycle=("cycle", np.arange(cycles, dtype=np.int32), {"long_name": "base number within the read, 0 = first base sequenced"}))


def _alleles(s, min_quality, min_mapq):
    if s.selection is not None:
        raise ValueError("a saved selection holds reads only: open the group 'alleles' from the whole store")
    if not s.facts["sites"]:
        raise ValueError("this store does not know which positions vary: convert it with the default mode, or qual='auto'")
    at, second = s.sites
    n, ns = len(at), len(s.samples)
    start = np.cumsum([0] + s.lengths)
    contig = np.searchsorted(start, at, side="right") - 1
    pos = (at - start[contig]).astype(np.int32)
    names = np.array(s.contigs, dtype=object)
    v = {}
    for i, k in enumerate(("common", "second")):
        x = Alleles(s, i, (n, ns), min_quality, min_mapq)
        v[f"{k}_count"] = xr.Variable(("variant", "sample"), indexing.LazilyIndexedArray(x), {"long_name": f"reads showing the {k} base"})
        v[f"{k}_count"].encoding["preferred_chunks"] = {"variant": 4096, "sample": ns}
    for k, text in (("common", "the cohort's most common base"), ("reference", "base in the reference genome")):
        x = Column(s, "base_at", object, (n,), k == "common")
        v[k] = xr.Variable("variant", indexing.LazilyIndexedArray(x), {"long_name": text})
    v["second"] = ("variant", LETTERS[second], {"long_name": "the cohort's second base"})
    label = (names[contig] + ":" + (pos + 1).astype(str).astype(object)) if n else np.array([], dtype=object)
    # contig and pos carry no index of their own: xarray could then no longer align this with a genotype table by variant
    coords = {"variant": ("variant", pd.Index(label), {"long_name": "contig:position, 1-based as in VCF"}), "sample": ("sample", s.samples),
              "contig": ("variant", names[contig]), "pos": ("variant", pos, {"long_name": "position, 0-based"})}
    return xr.Dataset(v, coords=coords, attrs={**_attrs(s), "min_quality": min_quality, "min_mapq": min_mapq})


def _coverage(s):
    ns = len(s.samples)
    nw = s.first_window[-1]
    contig = np.repeat(np.arange(len(s.contigs)), np.diff(s.first_window))
    start = ((np.arange(nw) - s.first_window[contig]) * s.window).astype(np.int64)
    index = GenomeIndex("window", s.contigs, contig, start, ("contig", "start"))
    coords = xr.Coordinates(index.create_variables(), indexes=dict.fromkeys(("contig", "start"), index))
    ds = xr.Dataset({"n_reads": (("window", "sample"), indexing.LazilyIndexedArray(Coverage(s, (nw, ns))), {"long_name": "reads that start in the window"})}, coords=coords,
                    attrs={**_attrs(s), "window_size": s.window})
    ds["start"].attrs["long_name"] = "first base of the window, 0-based"
    return ds.assign_coords(sample=("sample", s.samples))


def _proteins(s):
    m = json.loads(s.core.meta())
    n = m["proteins"]
    v = {}
    for name, kind, dtype, text in (("sequence", "sequences", object, "amino acids as text, small letters as in the FASTA"),
                                    ("length", "lengths", "uint32", "number of amino acids"),
                                    ("description", "descriptions", object, "header line after the name")):
        v[name] = xr.Variable("protein", indexing.LazilyIndexedArray(ProteinColumn(s, kind, dtype, (n,))), {"long_name": text})
        v[name].encoding["preferred_chunks"] = {"protein": 16384}
    ids = pd.Index(np.array(s.ids, dtype=object), dtype=object)
    return xr.Dataset(v, coords={"protein": ("protein", ids, {"long_name": "name in the FASTA"})},
                      attrs={"source": s.path.split("?")[0], "content_id": m["integrity"]["content_id"]})


def _options(path, storage_options, cache_dir, cache_mb):
    """Settings for stores behind a link, as plain text for the Rust reader. None for local paths."""
    path = os.fspath(path)
    if "://" not in path:
        if storage_options or cache_dir:
            raise ValueError("storage_options and cache_dir are for links; this is a local path")
        return None
    o = dict(storage_options or {})
    out = {f"header:{k}": str(v) for k, v in (o.pop("headers", None) or {}).items()}
    if o.pop("anon", False):
        out["key"] = ""
    for k in ("key", "secret", "token", "region", "endpoint"):
        if o.get(k) is not None:
            out[k] = str(o.pop(k))
    if o:
        raise ValueError(f"unknown storage_options: {', '.join(o)}; use anon, key, secret, token, region, endpoint or headers")
    if cache_dir is not None:
        out["cache_dir"] = os.path.abspath(os.path.expanduser(os.fspath(cache_dir)))
    out["cache_bytes"] = str(int(cache_mb * 1e6))
    return out


class SeqZarrBackend(BackendEntrypoint):
    description = "Sequencing reads of many samples in a SeqZarr store"
    supports_groups = True
    open_dataset_parameters = ("filename_or_obj", "drop_variables", "group", "fasta", "min_quality", "min_mapq", "storage_options",
                               "cache_dir", "cache_mb")

    def open_dataset(self, filename_or_obj, *, drop_variables=None, group=None, fasta=None, min_quality=20, min_mapq=20,
                     storage_options=None, cache_dir=None, cache_mb=256):
        options = _options(filename_or_obj, storage_options, cache_dir, cache_mb)
        named, group = group is not None, (group or "reads").strip("/")
        if group not in GROUPS:
            raise ValueError(f"group must be one of {', '.join(GROUPS)}; the raw arrays are in xr.open_zarr(STORE, group=...)")
        if group != "proteins":
            try:
                s = Store(filename_or_obj, fasta, options)
            except RuntimeError as e:
                if ONLY_PROTEINS not in str(e):
                    raise
                if named:
                    raise ValueError(f"{e}: open the group 'proteins'") from None
                group = "proteins"
        if group == "proteins":
            ds = _proteins(ProteinStore(filename_or_obj, options))
        else:
            ds = _reads(s) if group == "reads" else _coverage(s) if group == "coverage" else _alleles(s, min_quality, min_mapq)
        return ds.drop_vars(drop_variables, errors="ignore") if drop_variables else ds

    def guess_can_open(self, filename_or_obj):
        try:
            path = Path(filename_or_obj)
            if path.suffix == ".zip" and path.is_file():
                with zipfile.ZipFile(path) as z:
                    root = min((n for n in z.namelist() if n == "zarr.json" or n.endswith("/zarr.json")), key=len)
                    a = json.loads(z.read(root))["attributes"]
            else:
                a = json.loads((path / "zarr.json").read_text())["attributes"]
            return a.get("seqzarr", {}).get("layout") in ("short", "proteins")
        except (OSError, TypeError, ValueError, KeyError, zipfile.BadZipFile):
            return False

    def open_groups_as_dict(self, filename_or_obj, *, drop_variables=None, fasta=None, min_quality=20, min_mapq=20,
                            storage_options=None, cache_dir=None, cache_mb=256):
        options = _options(filename_or_obj, storage_options, cache_dir, cache_mb)
        try:
            s = Store(filename_or_obj, fasta, options)
        except RuntimeError as e:
            if ONLY_PROTEINS not in str(e):
                raise
            p = _proteins(ProteinStore(filename_or_obj, options))
            return {"/": xr.Dataset(attrs=p.attrs), "/proteins": p.drop_vars(drop_variables or [], errors="ignore")}
        o = {"/": xr.Dataset(attrs=_attrs(s)), "/reads": _reads(s)}
        if s.selection is None:
            o["/coverage"] = _coverage(s)
            if s.facts["sites"]:
                o["/alleles"] = _alleles(s, min_quality, min_mapq)
            if "proteins/length" in s.arrays:
                o["/proteins"] = _proteins(ProteinStore(filename_or_obj, options))
        return {k: d.drop_vars(drop_variables, errors="ignore") if drop_variables else d for k, d in o.items()}

    def open_datatree(self, filename_or_obj, **kwargs):
        return xr.DataTree.from_dict(self.open_groups_as_dict(filename_or_obj, **kwargs))


def open(path, group=None, **kwargs):
    """Open a store as a lazy xarray Dataset. Short for xr.open_dataset(path, engine="seqzarr", group=group).

    path: a folder or a packed .zarr.zip, or a link to either: https://..., s3://bucket/path or gs://bucket/path. A signed link
          opens one file, so it needs a packed store. Behind a link only metadata is read now; later steps fetch just the chunks
          they need.
    group: "reads" (one row per read), "alleles" (variant x sample counts), "coverage" (window x sample read counts) or
          "proteins" (one row per protein). Left out, a store that holds only proteins opens as proteins.
    fasta: a local genome. Needed for stores written without one; for links it also saves downloading the genome.
    storage_options: for private links: key, secret, token, region, endpoint, headers, or anon=True. For s3:// your usual AWS
          credentials are found by themselves.
    cache_dir: a folder that keeps downloaded chunks for later sessions. cache_mb: memory for them (default 256).
    """
    return xr.open_dataset(path, engine="seqzarr", group=group, **kwargs)


def region(ds, window, sample=None):
    """Reads that start in one genome window, for one sample or for all of them."""
    index = ds.xindexes["sample"]
    s = index.store
    who = range(len(s.samples)) if sample is None else _names(sample, s.samples, "sample") if isinstance(sample, str) else [int(sample)]
    return ds.isel(read=index.locate(index._cells(np.array([window]), list(who))))


def _reads_columns(s):
    """Columns that Rust knows how to fetch."""
    tags = {f"tag_{t[i:i + 2]}" for t in s.facts["tag_sets"] for i in range(0, len(t), 3)}
    return tags | {"sequence", "seq", "seq_original", "qual", "ref_pos", "reverse", "flag", "mapq", "end", "cigar", "mate_fwd", "length",
                   "corrected", "n_corrected"}


def _free_memory():
    """Bytes of memory that are free, or None when the system does not say."""
    try:
        with builtins.open("/proc/meminfo") as f:
            return next(int(x.split()[1]) * 1024 for x in f if x.startswith("MemAvailable"))
    except (OSError, StopIteration):
        try:
            return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
        except (OSError, ValueError, AttributeError):
            return None


def _memory(v, name=""):
    """Bytes a column takes in memory. Python text costs more than its pointers."""
    return v.size * 160 if name == "sequence" else v.nbytes


@xr.register_dataset_accessor("seqzarr")
class Accessor:
    """What plain xarray cannot express: `ds.seqzarr.region(...)` and `ds.seqzarr.text()`."""

    def __init__(self, ds):
        self._ds = ds

    @property
    def _index(self):
        index = self._ds.xindexes.get("sample")
        if not isinstance(index, ReadIndex):
            raise TypeError("this works on the reads of a store, as opened by seqzarr.open(STORE)")
        return index

    @property
    def samples(self):
        """Names of all samples in the store."""
        return list(self._index.store.samples)

    @property
    def contigs(self):
        """Contig lengths by name."""
        return dict(zip(self._index.store.contigs, self._index.store.lengths))

    def region(self, region, sample=None):
        """Select a region written as in samtools: "chr1:1,000-2,000", 1-based, both ends included.

        Works on every group: reads that cover any base of it, variants inside it, or windows that touch it.
        """
        m = re.fullmatch(r"(.+?)(?::([\d,]+)(?:-([\d,]+))?)?", region)
        contig, a, b = m.groups()
        a = int(a.replace(",", "")) - 1 if a else 0
        b = int(b.replace(",", "")) - 1 if b else a if m.group(2) else 2**62
        ds = self._ds
        if isinstance(ds.xindexes.get("sample"), ReadIndex):
            i = self._index
            return ds.isel(read=i.locate(i.ranges(sample=sample, contig=contig, pos=slice(a, b), overlap=True)))
        start = "start" if "start" in ds.coords else "pos"
        reach = ds.attrs["window_size"] - 1 if start == "start" else 0
        at = np.flatnonzero((ds["contig"].values == contig) & (ds[start].values + reach >= a) & (ds[start].values <= b))
        if len(at) and at[-1] - at[0] + 1 == len(at):
            at = slice(int(at[0]), int(at[-1]) + 1)
        ds = ds.isel({ds[start].dims[0]: at})
        return ds if sample is None else ds.sel(sample=sample)

    def _ranges(self):
        rows = self._index.rows
        if isinstance(rows, slice):
            return [(rows.start, rows.stop)] if rows.start < rows.stop else []
        if len(rows) > 1 and (np.diff(rows) <= 0).any():
            rows = np.unique(rows)
        return _ranges(rows)

    def _columns(self):
        known = _reads_columns(self._index.store)
        return [c for c in self._ds.data_vars if c in known]

    def header(self, sample):
        """BAM header of one sample, as text."""
        s = self._index.store
        return s.core.header(_names(sample, s.samples, "sample")[0])

    def info(self):
        """Facts about the whole store, from its metadata."""
        s = self._index.store
        size = s.facts["bytes"]
        c = s.facts["base_correction"]
        out = {"source": s.name, "samples": len(s.samples), "reads": s.n_reads, "contigs": len(s.contigs), "genome_bases": sum(s.lengths),
               "read_length": s.facts["read_length"] or f"up to {s.facts['cycles']}",
               "size_MB": round(size / 1e6, 2) if size else None, "qualities": " and ".join(s.facts["quality_policy"]),
               "error_correction": f"probability >= {c['min_probability']}" if c else "none", "read_names": s.info["read_names"],
               "dropped_tags": ", ".join(s.info["dropped_tags"]) or "none", "content_id": s.facts["content_id"][:16]}
        if s.info.get("genome"):
            out["genome"] = f"{s.info['genome']['name']}, {s.info['genome']['chosen']}"
        if s.facts["batches"] > 1:
            out["batches"] = s.facts["batches"]
        if s.selection is not None:
            out["selected_from"], out["reads"] = s.selection["source"], s.selection["reads"]
        return pd.Series(out, name="store")

    def estimate(self):
        """About how much each column of this selection needs to download and to hold in memory, in MB.

        The total is smaller than the sum, because columns share data. Costs a few small requests, no reads.
        """
        columns = [c for c in self._ds.coords if self._index.names.get(c) == "pos"] + self._columns()
        got = self._index.store.core.estimate(self._ranges(), columns)  # by column; anything unknown to it counts as pos
        if got is None:
            raise ValueError("this store was made by an older version and lists no file sizes")
        shared, rows = {}, {}
        for name, arrays in got:
            rows[name] = (sum(b for _, b in arrays) / 1e6, _memory(self._ds[name], name) / 1e6)
            shared.update(arrays)
        rows["TOTAL"] = (sum(shared.values()) / 1e6, sum(m for _, m in rows.values()))
        return pd.DataFrame.from_dict(rows, orient="index", columns=["download_MB", "memory_MB"]).round(3)

    @property
    def traffic(self):
        """What this store has downloaded so far."""
        t = self._index.store.core.traffic()
        return {"requests": 0, "MB": 0.0} if t is None else {"requests": t[0], "MB": round(t[1] / 1e6, 3)}

    def filter(self, min_mapq=None, min_quality=None, mapped=None, primary=None, duplicates=None):
        """Keep reads that pass every limit given. Only the columns needed to decide are fetched.

        min_mapq: mapping quality at least this. min_quality: mean base quality at least this (use a lossless store).
        mapped, primary: True keeps only such reads. duplicates: False drops reads marked as duplicates.
        """
        ds = self._ds
        dim = self._index.dim
        keep = np.ones(ds.sizes[dim], bool)
        bits = (4 if mapped else 0) | (0x900 if primary else 0) | (0x400 if duplicates is False else 0)
        if min_mapq is not None:
            keep &= ds["mapq"].values >= min_mapq
        if bits:
            keep &= ds["flag"].values & bits == 0
        if not keep.all():
            ds = ds.isel({dim: np.flatnonzero(keep)})
        if min_quality is not None:
            good = []
            for i in range(0, ds.sizes[dim], 200_000):  # in pieces, because qualities are large
                q = ds["qual"].isel({dim: slice(i, i + 200_000)}).copy(deep=False).values
                there = q != 255
                good.append(np.where(there, q, 0).sum(1, dtype=np.int64) >= min_quality * np.maximum(there.sum(1), 1))
            good = np.concatenate(good) if good else np.zeros(0, bool)
            if not good.all():
                ds = ds.isel({dim: np.flatnonzero(good)})
        return ds

    def load(self):
        """Fetch this selection into memory, all columns side by side. Refuses when it cannot fit."""
        free = _free_memory()
        need = sum(_memory(self._ds[c], c) for c in self._ds.data_vars)
        if free and need > 0.8 * free:
            raise MemoryError(f"this selection needs {need / 1e9:.1f} GB and {free / 1e9:.1f} GB are free: select fewer columns or "
                              "reads, save it with .seqzarr.download(FOLDER), or go through .seqzarr.batches()")
        ds = self._ds.copy()
        with ThreadPoolExecutor(8) as pool:
            list(pool.map(lambda v: v.load(), ds.variables.values()))
        return ds

    def batches(self, max_mb=500):
        """Go through a selection that does not fit in memory: loaded pieces of about `max_mb` MB, in order."""
        ds, dim = self._ds, self._index.dim
        n = ds.sizes[dim]
        per = max(sum(_memory(ds[c], c) for c in ds.data_vars) / max(n, 1), 1)
        step = max(int(max_mb * 1e6 / per), 1)
        for i in range(0, n, step):
            yield ds.isel({dim: slice(i, i + step)}).seqzarr.load()

    def download(self, folder, bam=False, overwrite=False, progress=True):
        """Save this selection as a small store on disk and open it. It works offline and need not fit in memory.

        The compressed chunks under the selection are copied as they are, in order and a few at a time; only the columns of
        this dataset are included. bam=True adds what .seqzarr.to_bam() needs. An interrupted download continues when it is
        started again with the same folder.
        """
        s, folder = self._index.store, os.path.abspath(os.fspath(folder))
        if os.path.exists(folder):
            if not overwrite:
                raise FileExistsError(f"{folder} exists; pass overwrite=True to replace it")
            if folder == s.path:
                raise ValueError("cannot replace a store with a part of itself")
        started, last, stop = time.monotonic(), [0.0], []

        def tell(done, total):
            now = time.monotonic()
            if stop:
                raise KeyboardInterrupt
            if progress and (now - last[0] > 0.5 or done == total):
                last[0] = now
                print(f"\rsaving {done / total:4.0%}, {now - started:.0f} s", end="\n" if done == total else "", file=sys.stderr, flush=True)
        with ThreadPoolExecutor(1) as pool:  # beside the main thread, so that Ctrl-C works
            job = pool.submit(_core.save_rows, s.path, s.fasta, s.options, self._ranges(), self._columns(), bam, folder, tell)
            try:
                while not wait([job], 0.2).done:
                    pass
            except KeyboardInterrupt:
                stop.append(True)
                raise
        job.result()
        return open(folder, **({"fasta": s.fasta} if s.fasta and s.info["reference"] != "embedded" else {}))

    def to_bam(self, path):
        """Write these reads as BAM: one file for one sample, or a folder with one file per sample."""
        s = self._index.store
        if s.selection is not None and not s.selection["bam"]:
            raise ValueError("this selection was saved without BAM data: download it with bam=True, or use the whole store")
        ranges = self._ranges()
        who, parts = [], {}
        for a, b in ranges:
            sample = s.core.locate([(a, b)])[1]
            cut = np.r_[0, np.flatnonzero(np.diff(sample)) + 1, len(sample)]
            for i, j in zip(cut[:-1].tolist(), cut[1:].tolist()):
                parts.setdefault(int(sample[i]), []).append((a + i, a + j))
        who = sorted(parts)
        if len(who) == 1:
            s.core.export_rows(parts[who[0]], who[0], os.fspath(path))
        else:
            os.makedirs(path, exist_ok=True)
            for k in who:
                s.core.export_rows(parts[k], k, os.path.join(path, f"{s.samples[k]}.bam"))

    def describe(self):
        """What every coordinate and column means, as a table."""
        rows = [(k, " x ".join(v.dims), v.attrs.get("long_name", {"sample": "sample name", "contig": "contig name"}.get(k, "")))
                for k, v in self._ds.variables.items()]
        with_note = [(k, d, t + (f" ({self._ds[k].attrs['note']})" if "note" in self._ds[k].attrs else "")) for k, d, t in rows]
        return pd.DataFrame(with_note, columns=["name", "dimensions", "meaning"]).set_index("name")

    def to_dataframe(self):
        """One pandas row per read, with sample, contig and pos. (xarray's own to_dataframe leaves indexed coordinates out.)"""
        ds = self._ds
        ds = ds[[k for k in ds.data_vars if ds[k].dims == (self._index.dim,)]]
        return ds.drop_indexes(list(self._index.names)).to_dataframe()

    def text(self, name="seq"):
        """Bases as strings, one per read, in sequencing order."""
        x = self._ds[name]
        raw = np.frombuffer(b"ACGTN", "u1")[np.minimum(x.values, 4)]
        n = np.broadcast_to(self._ds["length"].values, raw.shape[:1])
        out = np.empty(raw.shape[0], dtype=object)
        out[:] = [r[:k].tobytes().decode() for r, k in zip(raw, n)]
        return xr.DataArray(out, dims="read", coords={k: v for k, v in x.coords.items() if v.dims == ("read",)}, name=name)
