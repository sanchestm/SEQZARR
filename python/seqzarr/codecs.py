"""zarr-python codecs backed by the Rust core, so xr.open_zarr() reads the archive profile directly."""
from __future__ import annotations
import asyncio, os, threading
from collections import OrderedDict
from dataclasses import dataclass
import numpy as np
from zarr.abc.codec import ArrayBytesCodec
from zarr.registry import register_codec
from . import _core


@dataclass(frozen=True)
class Pack(ArrayBytesCodec):
    """Integers and enums: delta, byte planes, adaptive arithmetic coding."""
    _name = "seqzarr.pack"; _enc = staticmethod(_core.pack_enc); _dec = staticmethod(_core.pack_dec)
    is_fixed_size = False

    @classmethod
    def from_dict(cls, data): return cls()
    def to_dict(self): return {"name": self._name, "configuration": {}}
    def compute_encoded_size(self, n, spec): raise NotImplementedError

    async def _decode_single(self, b, spec):
        dt = spec.dtype.to_native_dtype().newbyteorder("<")
        n = int(np.prod(spec.shape)) * dt.itemsize
        raw = await asyncio.to_thread(self._dec, b.to_bytes(), dt.itemsize, n)
        return spec.prototype.nd_buffer.from_numpy_array(raw.view(dt).reshape(spec.shape))

    async def _encode_single(self, a, spec):
        x = np.ascontiguousarray(a.as_numpy_array())
        raw = x.astype(x.dtype.newbyteorder("<"), copy=False).tobytes()
        return spec.prototype.buffer.from_bytes(await asyncio.to_thread(self._enc, raw, x.dtype.itemsize))


class PackFast(Pack):
    """Integers and enums: delta, byte planes, interleaved rANS."""
    _name = "seqzarr.packfast"; _enc = staticmethod(_core.packfast_enc); _dec = staticmethod(_core.packfast_dec)


_MODELS, _KEEP, _lock = OrderedDict(), 100, threading.Lock()  # quality models by id, the last ones used


def load_models(store, storage_options=None):
    """Load a store's shared quality model. Plain zarr or xarray needs this once per fast or archive store.

    store: a folder, a packed store or a link; storage_options as in seqzarr.open(). The last 100 models are kept.
    """
    from .view import _options
    path = os.fspath(store)
    for name, key, alphabet, data in _core.models(path, _options(path, storage_options, None, 16)):
        model = (_core.Prior if name == "models/qual_prior" else _core.Tables)(data, alphabet)
        with _lock:
            _MODELS[key] = model
            _MODELS.move_to_end(key)
            while len(_MODELS) > _KEEP:
                _MODELS.popitem(last=False)


def _model(key):
    with _lock:
        if key not in _MODELS:
            raise RuntimeError("quality model not loaded: call seqzarr.load_models(STORE) first, or use seqzarr.open(STORE)")
        _MODELS.move_to_end(key)
        return _MODELS[key]


@dataclass(frozen=True)
class Qual(ArrayBytesCodec):
    """[read, cycle] qualities: mixed context models, optionally started from the store's prior."""
    prior: str = ""
    id: str | None = None
    is_fixed_size = False

    @classmethod
    def from_dict(cls, data): return cls(**data.get("configuration", {}))
    def to_dict(self): return {"name": "seqzarr.qual", "configuration": {"prior": self.prior, "id": self.id}}
    def compute_encoded_size(self, n, spec): raise NotImplementedError

    async def _decode_single(self, b, spec):
        rows, l = spec.shape
        out = await asyncio.to_thread(_core.qual_dec, b.to_bytes(), l, rows, _model(self.id) if self.prior else None)
        return spec.prototype.nd_buffer.from_numpy_array(out)

    async def _encode_single(self, a, spec):
        x = np.ascontiguousarray(a.as_numpy_array())
        return spec.prototype.buffer.from_bytes(await asyncio.to_thread(_core.qual_enc, x.tobytes(), x.shape[1], _model(self.id) if self.prior else None))


@dataclass(frozen=True)
class QualFast(ArrayBytesCodec):
    """[read, cycle] qualities: bit-packed, then rANS with the store's shared tables."""
    tables: str = "models/qual_fast"
    id: str | None = None
    is_fixed_size = False

    @classmethod
    def from_dict(cls, data): return cls(**data.get("configuration", {}))
    def to_dict(self): return {"name": "seqzarr.qualfast", "configuration": {"tables": self.tables, "id": self.id}}
    def compute_encoded_size(self, n, spec): raise NotImplementedError

    async def _decode_single(self, b, spec):
        rows, l = spec.shape
        return spec.prototype.nd_buffer.from_numpy_array(await asyncio.to_thread(_model(self.id).dec, b.to_bytes(), l, rows))

    async def _encode_single(self, a, spec):
        x = np.ascontiguousarray(a.as_numpy_array())
        return spec.prototype.buffer.from_bytes(await asyncio.to_thread(_model(self.id).enc, x.tobytes(), x.shape[1]))


register_codec("seqzarr.packfast", PackFast)
register_codec("seqzarr.qualfast", QualFast)
register_codec("seqzarr.pack", Pack)
register_codec("seqzarr.qual", Qual)
