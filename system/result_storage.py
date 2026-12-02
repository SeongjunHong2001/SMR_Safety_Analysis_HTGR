"""Stage native transient result files and publish complete artifacts."""
import json
import os
from contextlib import contextmanager
from pathlib import Path
from tempfile import mkdtemp, mkstemp

import numpy as np


@contextmanager
def staged_file(path):
    """Replace the destination only after the new file has closed successfully."""
    fd, name = mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    os.close(fd)
    temporary = Path(name)
    try:
        yield temporary
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def write_json(path, data):
    with staged_file(path) as temporary:
        temporary.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")


@contextmanager
def result_directory(directory, prefix):
    """Keep concurrent or repeated runs of the same condition in separate locations."""
    directory.mkdir(parents=True, exist_ok=True)
    claim = directory / f".{prefix}.writing"
    try:
        claim.mkdir()
    except FileExistsError:
        yield Path(mkdtemp(prefix=f"{prefix}_", dir=directory))
        return
    try:
        if any((directory / f"{prefix}_{suffix}").exists()
               for suffix in ("raw.json", "meta.json", "states.npy", "outputs.npy", "states.csv", "outputs.csv")):
            directory = Path(mkdtemp(prefix=f"{prefix}_", dir=directory))
        yield directory
    finally:
        claim.rmdir()


@contextmanager
def write_table(path, shape):
    with staged_file(path) as temporary:
        table = np.lib.format.open_memmap(temporary, mode="w+", dtype=np.float64, shape=shape, fortran_order=True)
        try:
            yield table
            table.flush()
        finally:
            # Windows requires releasing the mapping before renaming the file.
            table._mmap.close()
