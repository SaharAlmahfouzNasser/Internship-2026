"""Crash-safe writes for result files that a notebook rewrites after every fold and reads back on resume.

Plain `df.to_csv(path)` empties the file first and then writes it, so a kernel interrupt, a walltime kill or a full disk in
between leaves an empty file and every earlier result is lost. These helpers write to `<name>.tmp`, check that the write
worked, keep the previous version as `<name>.bak` (csv and json) and only then swap the new file in.
"""
import json
import os
import pickle
from pathlib import Path


def _swap(tmp, path, keep_bak):
    tmp, path = Path(tmp), Path(path)
    if tmp.stat().st_size == 0:
        tmp.unlink()
        raise RuntimeError(f"wrote an empty file for {path.name}; the existing file was not touched")
    if keep_bak and path.exists() and path.stat().st_size > 0:
        os.replace(path, path.with_name(path.name + ".bak"))
    os.replace(tmp, path)


def write_csv(df, path, **kw):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    kw.setdefault("index", False)
    df.to_csv(tmp, **kw)
    _swap(tmp, path, keep_bak=True)


def dump_json(obj, path, **kw):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w") as f:
        json.dump(obj, f, **kw)
    _swap(tmp, path, keep_bak=True)


def dump_pickle(obj, path):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(obj, f)
    _swap(tmp, path, keep_bak=False)       # fold pickles are large; the atomic swap is the protection
