"""Class-correlation stress by Iman-Conover (SPEC section 7).

Each risk class keeps its own 500 P&Ls; only the pairing between classes changes. So the stress
isolates one assumption, diversification, and cannot be confused with a change in volatility.
"""
from __future__ import annotations

import numpy as np
from scipy.special import ndtri

from .contract import CLASSES, column, read_csv, write_csv
from .market import es, var


def ranks(x: np.ndarray) -> np.ndarray:
    """1 = smallest; ties by position, which is scenario order."""
    r = np.empty(len(x), int)
    r[np.argsort(x, kind="stable")] = np.arange(1, len(x) + 1)
    return r


def reorder(X: np.ndarray, target: np.ndarray) -> np.ndarray:
    n = len(X)
    S = np.column_stack([ndtri(ranks(c) / (n + 1)) for c in X.T])
    Q, K = np.linalg.cholesky(np.corrcoef(S.T)), np.linalg.cholesky(np.asarray(target, float))
    S = S @ np.linalg.inv(Q).T @ K.T          # remove the present correlation, then put in the target
    return np.column_stack([np.sort(c)[ranks(s) - 1] for c, s in zip(X.T, S.T)])


def class_corr_table(by_horizon: dict[int, np.ndarray], stress: dict) -> list[tuple]:
    rows = []
    for h, X in by_horizon.items():
        cases = {"none": X, **{s["id"]: reorder(X, s["class_corr"]) for s in stress["scenarios"]},
                 "comonotone": np.sort(X, axis=0)}
        rows += [(k, h, var(-v.sum(1), 9900), es(-v.sum(1), 9750)) for k, v in cases.items()]
    return rows


def main(scenarios_csv, stress: dict, out, book="trading") -> None:
    rows = [r for r in read_csv(scenarios_csv) if r["book"] == book]
    by_h = {}
    for h in sorted({int(r["horizon"]) for r in rows}):
        k = sorted((r for r in rows if int(r["horizon"]) == h), key=lambda r: int(r["scenario"]))
        by_h[h] = np.column_stack([column(k, f"pnl_{c}") for c in CLASSES])
    write_csv(out, ["scenario", "horizon", "var_9900", "es_9750"], class_corr_table(by_h, stress))
