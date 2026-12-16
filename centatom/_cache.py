"""File identities and atomic, non-executable cache files shared by the CLI and Studio."""

from collections import OrderedDict
from contextlib import contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import Lock
from zipfile import BadZipFile

import numpy as np

# Bump when scan, refinement or downstream results change for identical inputs.
CACHE_SCHEMA_VERSION = 1


def file_stamp(path):
    path = Path(path).resolve()
    stat = path.stat()
    return str(path), stat.st_size, stat.st_mtime_ns


def cache_name(stage, key, extension):
    identity = json.dumps((CACHE_SCHEMA_VERSION, key), separators=(",", ":"))
    return f"{stage}-{sha256(identity.encode()).hexdigest()}.{extension}"


def cache_dirs(primary, shared=None):
    dirs = []
    for folder in (primary, shared):
        if folder is not None:
            folder = Path(folder)
            if folder.is_symlink():
                raise ValueError(f"Unsafe output folder: {folder}")
            if folder not in dirs:
                dirs.append(folder)
    return tuple(dirs)


@contextmanager
def atomic_file(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    stream = NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with stream:
            yield stream
        os.replace(stream.name, path)
    finally:
        Path(stream.name).unlink(missing_ok=True)


def read_json(path):
    try:
        with path.open("rb") as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return None


def write_json(path, value):
    with atomic_file(path) as handle:
        handle.write(json.dumps(value, separators=(",", ":")).encode())


class ArrayCache:
    """Bounded in-process LRU backed by atomic NumPy archives without pickle."""

    def __init__(self, max_bytes, max_entries=96):
        self.max_bytes = max_bytes
        self.max_entries = max_entries
        self._lock = Lock()
        self._entries = OrderedDict()
        self._bytes = 0

    def clear(self):
        with self._lock:
            self._entries.clear()
            self._bytes = 0

    @staticmethod
    def _copy(data):
        return {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in data.items()}

    def _remember(self, name, data):
        size = sum(v.nbytes for v in data.values() if isinstance(v, np.ndarray))
        if size > self.max_bytes:
            return
        with self._lock:
            if name in self._entries:
                return
            while self._entries and (self._bytes + size > self.max_bytes or len(self._entries) >= self.max_entries):
                self._bytes -= self._entries.popitem(last=False)[1][0]
            self._entries[name] = size, self._copy(data)
            self._bytes += size

    def get(self, directories, stage, key, compute):
        name = cache_name(stage, key, "npz")
        with self._lock:
            hit = self._entries.get(name)
            if hit is not None:
                self._entries.move_to_end(name)
        data = self._copy(hit[1]) if hit is not None else None
        missing = []
        for folder in directories:
            path = folder / name
            if data is not None:
                if not path.is_file():
                    missing.append(path)
                continue
            try:
                with np.load(path, allow_pickle=False) as archive:
                    meta = json.loads(archive["metadata"].item())
                    arrays = {field: archive[field].copy() for field in meta["arrays"]}
                    data = {**meta["scalars"], **arrays}
            except (OSError, ValueError, TypeError, KeyError, EOFError, BadZipFile):
                missing.append(path)
        if data is None:
            data = compute()
        if missing:
            arrays = {k: v for k, v in data.items() if isinstance(v, np.ndarray)}
            scalars = {k: v for k, v in data.items() if k not in arrays}
            meta = json.dumps(dict(arrays=list(arrays), scalars=scalars), default=lambda x: x.item())
            for path in missing:
                with atomic_file(path) as stream:
                    np.savez(stream, metadata=meta, **arrays)
        if hit is None:
            self._remember(name, data)
        return data
