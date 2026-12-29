"""Packing a store into one file, and AWS credentials for stores behind s3:// links."""
import os
import threading
import zipfile
from pathlib import Path

from . import _core

_lock, _session = threading.Lock(), None


def _credentials():
    """Credentials from the usual AWS places (environment, ~/.aws, single sign-on, instance role), or None.

    The Rust reader calls this about once a minute while it works. botocore renews temporary credentials by itself.
    """
    global _session
    try:
        import botocore.session
    except ImportError:
        return None  # the Rust reader then looks at AWS_ACCESS_KEY_ID and friends
    with _lock:
        if _session is None:
            session = botocore.session.get_session()
            c = session.get_credentials()
            if c is None:
                return None
            _session = c, session.get_config_variable("region")
        c, region = _session
        c = c.get_frozen_credentials()
    return c.access_key, c.secret_key, c.token, region


_core.set_credentials(_credentials)


def pack(store, out):
    """Put a store into one file, out="cohort.zarr.zip", so that a single signed link opens it.

    The file is a plain zip without compression (the data is compressed already), so parts of it can be fetched on their own.
    """
    store, out = Path(store), Path(out)
    if not (store / "zarr.json").is_file():
        raise ValueError(f"{store} is not a Zarr store")
    if out.suffix != ".zip":
        raise ValueError("the name of a packed store must end in .zip, such as cohort.zarr.zip")
    if store.resolve() in out.resolve().parents:
        raise ValueError("write the packed store outside the store")
    # The reader starts with the end of the file. What opening needs goes there: the root metadata, then the small indexes.
    def place(p):
        size, name = p.stat().st_size, p.relative_to(store).as_posix()
        part = name.split("/", 2)[-1] if name.startswith("batches/") else name
        tier = 3 if name == "zarr.json" else 0 if size > 1 << 16 else 2 if part.startswith(("index/", "headers/", "models/")) else 1
        return tier, -size, name
    files = sorted((p for p in store.rglob("*") if p.is_file()), key=place)
    part = out.with_name(out.name + ".part")
    try:
        with zipfile.ZipFile(part, "w", zipfile.ZIP_STORED, strict_timestamps=False) as z:
            for p in files:
                z.write(p, p.relative_to(store).as_posix())
        os.replace(part, out)
    finally:
        part.unlink(missing_ok=True)
