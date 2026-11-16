from __future__ import annotations

from pathlib import Path
from typing import Iterable
import hashlib
import json
import pickle

import numpy as np
import pandas as pd


def as_bool(series: pd.Series) -> pd.Series:
    return (
        series.astype(str).str.strip().str.lower()
        .isin(["true", "1", "1.0", "yes"])
    )


def find_file(root: str | Path, names: Iterable[str], required: bool = True) -> Path | None:
    root = Path(root)
    for name in names:
        direct = root / name
        if direct.exists():
            return direct
        hits = list(root.rglob(name))
        if hits:
            return sorted(hits, key=lambda p: (len(p.parts), str(p)))[0]
    if required:
        raise FileNotFoundError(f"None of {list(names)} found under {root}")
    return None


def read_csv(path: str | Path, **kwargs) -> pd.DataFrame:
    kwargs.setdefault("low_memory", False)
    return pd.read_csv(path, **kwargs)


def read_pickle(path: str | Path):
    with open(path, "rb") as handle:
        return pickle.load(handle)


def sha256_file(path: str | Path, chunk: int = 1024 * 1024) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            b = handle.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def file_hash_table(paths: Iterable[str | Path]) -> pd.DataFrame:
    rows = []
    for raw in paths:
        p = Path(raw)
        rows.append({
            "path": str(p),
            "size_bytes": int(p.stat().st_size),
            "sha256": sha256_file(p),
        })
    return pd.DataFrame(rows)


def atomic_to_csv(frame: pd.DataFrame, path: str | Path, **kwargs) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    frame.to_csv(tmp, index=False, **kwargs)
    tmp.replace(path)
    return path


def atomic_write_json(payload: dict, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, default=str))
    tmp.replace(path)
    return path


def intrinsic_hash(row: pd.Series | dict, coordinate_columns: list[str]) -> str:
    data = dict(row)
    values = []
    for c in coordinate_columns:
        v = data.get(c, np.nan)
        try:
            v = float(v)
            token = "nan" if not np.isfinite(v) else f"{v:.12g}"
        except Exception:
            token = str(v)
        values.append(f"{c}={token}")
    return hashlib.sha256("|".join(values).encode()).hexdigest()
