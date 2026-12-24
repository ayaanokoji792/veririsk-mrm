"""Calibration of curves, vols, generator and correlation (SPEC section 7, tests CAL-01 to 05)."""
from __future__ import annotations

import copy
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import poisson

from .contract import RATINGS, STATES, Data, column, dump_json, read_csv
from .reprice import ACCRUAL, curve_weights, m0_m1

GRID = 0.25


def ois_par(z, tenors, T) -> float:
    P = lambda t: np.exp(-curve_weights(tenors, t) @ (np.asarray(z) * tenors))
    return float((1 / P(T)[0] - 1) / T) if T < 1 else float((1 - P(T)[0]) / P(np.arange(1, int(T) + 1)).sum())


def cds_par(s, ct, z, ot, T, rq) -> float:
    """Par coupon of a CDS with exact quarters and recovery equal to the quote recovery."""
    U = np.arange(0, int(round(T / GRID)) + 1) * GRID
    k = np.unique(np.concatenate([U, [t for t in [*ot, *ct] if t < T]]))
    l = curve_weights(ot, k) @ (np.asarray(z) * ot)
    H = curve_weights(ct, k) @ (np.asarray(s) * ct / (1 - rq))
    dH, D = np.diff(H), np.exp(-l - H)[:-1]
    m0, m1 = m0_m1(np.diff(l) + dH)
    start = U[np.searchsorted(U, k[:-1], side="right") - 1]
    at = np.searchsorted(k, U[1:])
    fee = GRID * np.exp(-l - H)[at].sum() + (dH * D * ((k[:-1] - start) * m0 + np.diff(k) * m1)).sum()
    return float((1 - rq) * (dH * D * m0).sum() / (ACCRUAL * fee))


def otm_price(S, q, r, T, k, sigma) -> float:
    F, w = S * np.exp((r - q) * T), 1.0 if k >= 0 else -1.0
    sd = sigma * np.sqrt(T)
    d1 = -k / sd + sd / 2
    return float(w * np.exp(-r * T) * F * (ndtr(w * d1) - np.exp(k) * ndtr(w * (d1 - sd))))


def _tenors(m):
    return np.array(m["ois"]["tenors"], float), np.array(m["credit"]["tenors"], float)


def quotes_from_market(m: dict) -> dict:
    ot, ct = _tenors(m)
    z, rq = m["ois"]["zero"], m["credit"]["recovery_quote"]
    opts = []
    for e in m["equity"]:
        v = e["vol"]
        opts.append({"id": e["id"], "otm_price": [
            [round(otm_price(e["spot"], e["div_yield"], _zero(z, ot, T), T, k, s), 10) for k, s in zip(v["logm"], row)]
            for T, row in zip(v["expiries"], v["sigma"])]})
    return {"ois_par": [round(ois_par(z, ot, T), 12) for T in ot],
            "cds_par": {r: [round(cds_par(m["credit"]["spread"][r], ct, z, ot, T, rq), 12) for T in ct] for r in RATINGS},
            "options": opts}


def _zero(z, ot, T):
    return float(curve_weights(ot, T)[0] @ (np.asarray(z) * ot)) / T


def bootstrap(par, tenors, price, guess) -> list[float]:
    """Solve one node at a time: quote k depends only on nodes 1..k, so each step is one root."""
    out = []
    for i, (T, q) in enumerate(zip(tenors, par)):
        # later nodes do not affect this quote; repeat the trial value to keep the array full
        f = lambda v: price(np.array(out + [v] * (len(tenors) - i)), T) - q
        out.append(brentq(f, guess[0], guess[1], xtol=1e-16, rtol=1e-15, maxiter=200))
    return out


def generator_estimate(events, years, obligors):
    """Occupation-exposure estimator: moves divided by time at risk."""
    n, time = np.zeros((8, 8)), np.zeros(8)
    last = {}
    for r in events:
        o, t = int(r["obligor"]), float(r["time"])
        a, b = STATES.index(r["from"]), STATES.index(r["to"])
        n[a, b] += 1
        time[a] += t - last.get(o, (0.0, None))[0]
        last[o] = (t, b)
    for o in range(obligors):
        t, s = last.get(o, (0.0, o % 7))
        if s != 7:
            time[s] += years - t
    g = np.zeros((8, 8))
    for a in range(7):
        g[a] = n[a] / time[a]
        g[a, 7] = (n[a, 7] + 0.5) / time[a]
        g[a, a] = 0
        g[a, a] = -g[a].sum()
    return g, n, time


def poisson_two_sided(k, mean) -> float:
    return float(min(1.0, 2 * min(poisson.cdf(k, mean), poisson.sf(k - 1, mean))))


def repair_correlation(c, floor=1e-8):
    w, v = np.linalg.eigh(c)
    if w[0] >= floor:
        return c
    c = (v * np.maximum(w, floor)) @ v.T
    d = np.sqrt(np.diag(c))
    return c / np.outer(d, d)


def calibrate(data: Data, out) -> dict:
    from scipy.linalg import expm
    m, q, g = data.market, data.quotes, data.generator
    ot, ct = _tenors(m)
    rq, est = m["credit"]["recovery_quote"], copy.deepcopy(m)
    est["ois"]["zero"] = z = bootstrap(q["ois_par"], ot, lambda v, T: ois_par(v, ot, T), (-0.05, 0.5))
    for r in RATINGS:
        est["credit"]["spread"][r] = bootstrap(q["cds_par"][r], ct, lambda v, T: cds_par(v, ct, z, ot, T, rq), (1e-8, 1.0))
    for e, o in zip(est["equity"], q["options"]):
        v = e["vol"]
        v["sigma"] = [[brentq(lambda s: otm_price(e["spot"], e["div_yield"], _zero(z, ot, T), T, k, s) - px, 1e-4, 5.0,
                              xtol=1e-15, rtol=1e-14) for k, px in zip(v["logm"], row)]
                      for T, row in zip(v["expiries"], o["otm_price"])]
    G = np.array(m["transition"]["generator"])
    yrs, obl = g["rating_events"]["years"], g["rating_events"]["obligors"]
    Gh, n, time = generator_estimate(read_csv(data.path / "rating_events.csv"), yrs, obl)
    cells = [(a, b) for a in range(7) for b in range(8) if a != b and G[a, b] > 0]
    pvals = {f"{STATES[a]}>{STATES[b]}": poisson_two_sided(n[a, b], G[a, b] * time[a]) for a, b in cells}
    est["transition"].update(generator=Gh.tolist(), p_1y=_stochastic(expm(Gh)), p_3m=_stochastic(expm(Gh / 4)))
    rows = read_csv(data.path / "sector_returns.csv")
    R = np.column_stack([column(rows, s) for s in m["sectors"]])
    C = repair_correlation(np.corrcoef(R.T))
    C = (C + C.T) / 2
    np.fill_diagonal(C, 1.0)
    est["sector_corr"] = C.tolist()
    true = np.array(m["sector_corr"], float)
    iu = np.triu_indices(len(true), 1)
    fz = np.abs(np.arctanh(C[iu]) - np.arctanh(true[iu])) * np.sqrt(len(R) - 3)
    vol = lambda x: np.array([e["vol"]["sigma"] for e in x["equity"]])
    fit = {"schema": "veririsk.fit/1", "ois_max_error": float(np.abs(np.subtract(z, m["ois"]["zero"])).max()),
           "credit_max_error": max(float(np.abs(np.subtract(est["credit"]["spread"][r], m["credit"]["spread"][r])).max()) for r in RATINGS),
           "vol_max_error": float(np.abs(vol(est) - vol(m)).max()),
           "generator_min_p": min(pvals.values()), "generator_cells": len(cells), "generator_p": pvals,
           "generator_zero_cells_hit": int(sum(n[a, b] for a in range(7) for b in range(8) if a != b and G[a, b] == 0)),
           "corr_max_fisher_z": float(fz.max()), "corr_pairs": len(fz)}
    if out:
        dump_json(Path(out) / "market.json", est)
        dump_json(Path(out) / "fit.json", fit)
    return fit


def _stochastic(P):
    P = np.maximum(P, 0.0)
    return (P / P.sum(1, keepdims=True)).tolist()
