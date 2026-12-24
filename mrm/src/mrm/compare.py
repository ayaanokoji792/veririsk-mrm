"""Compare CSV files with the reference results under tolerances.json."""
from __future__ import annotations

from pathlib import Path

from .contract import ContractError, load_json, read_csv


def _number(s):
    try:
        return float(s)
    except ValueError:
        return None


def compare_file(golden, run, keys, abs_tol, rel_tol) -> dict:
    g, r = read_csv(golden), read_csv(run)
    key = lambda row: tuple(row[k] for k in keys)
    out = {"rows": len(g), "cells": 0, "failed": [], "worst_abs": 0.0, "worst_rel": 0.0, "used": 0.0}
    if (g and r) and list(g[0]) != list(r[0]):
        raise ContractError(f"{run}: header differs from the reference")
    have = {key(x): x for x in r}
    if len(have) != len(r) or [key(x) for x in g] != [key(x) for x in r]:
        missing = [k for k in map(key, g) if k not in have]
        out["failed"].append(f"rows differ: {len(r)} against {len(g)}, missing {missing[:3]}")
    for row in g:
        mine = have.get(key(row))
        if mine is None:
            continue
        for c, a in row.items():
            out["cells"] += 1
            b, x, y = mine[c], _number(a), _number(mine[c])
            if a == b:
                continue
            # integers and strings match exactly; a float is recognised by its point or exponent
            if x is None or y is None or not any(ch in a for ch in ".e"):
                out["failed"].append(f"{key(row)} {c}: {b} against {a}")
                continue
            d, tol = abs(y - x), abs_tol + rel_tol * abs(x)
            out["worst_abs"], out["used"] = max(out["worst_abs"], d), max(out["used"], d / tol)
            if x:
                out["worst_rel"] = max(out["worst_rel"], d / abs(x) if d > abs_tol else 0.0)
            if not d <= tol:
                out["failed"].append(f"{key(row)} {c}: {b} against {a}")
    return out


def compare_all(golden, run, tol) -> dict:
    files, out = load_json(tol)["files"], {}
    for name, t in files.items():
        if not (Path(run) / name).exists():
            out[name] = {"rows": 0, "cells": 0, "failed": ["file is missing"], "worst_abs": 0.0, "worst_rel": 0.0, "used": 0.0}
        else:
            out[name] = compare_file(Path(golden) / name, Path(run) / name, t["keys"], t["abs"], t["rel"])
    return out
