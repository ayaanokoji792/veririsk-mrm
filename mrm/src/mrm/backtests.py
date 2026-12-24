"""Backtests of SPEC section 7, with exact and simulated p-values.

Why not chi-square tables: with p = 1% the exception count is small and discrete, so the
likelihood ratio takes a handful of values and its chi-square limit is poor. The exact p-value
adds up the true binomial probability of every outcome at least as extreme.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import binom, chi2

from .philox import uniforms

EPS = 1e-10
# exceptions: VaR multiplier (12 CFR 217.204), ES multiplier (MAR32)
MULTIPLIERS = {0: (3.00, 1.50), 1: (3.00, 1.50), 2: (3.00, 1.50), 3: (3.00, 1.50), 4: (3.00, 1.50), 5: (3.40, 1.70),
               6: (3.50, 1.76), 7: (3.65, 1.83), 8: (3.75, 1.88), 9: (3.85, 1.92), 10: (4.00, 2.00)}


def _xlny(x, y):
    """x ln y with 0 ln 0 = 0."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    return np.where(x == 0, 0.0, x * np.log(np.where((x == 0) | (y <= 0), 1.0, y)))


def _ratio(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.where(b == 0, 0.0, a / np.where(b == 0, 1.0, b))


def lr_pof(T, x, p):
    x = np.asarray(x, float)
    ll = lambda q: _xlny(T - x, 1 - q) + _xlny(x, q)
    return -2 * (ll(np.full_like(x, p)) - ll(x / T))


def counts(hits: np.ndarray):
    """n00, n01, n10, n11 along the last axis."""
    a, b = hits[..., :-1].astype(bool), hits[..., 1:].astype(bool)
    return tuple((f & g).sum(-1) for f, g in ((~a, ~b), (~a, b), (a, ~b), (a, b)))


def lr_independence(n00, n01, n10, n11):
    p01, p11 = _ratio(n01, n00 + n01), _ratio(n11, n10 + n11)
    pi = _ratio(n01 + n11, n00 + n01 + n10 + n11)
    restricted = _xlny(n00 + n10, 1 - pi) + _xlny(n01 + n11, pi)
    free = _xlny(n00, 1 - p01) + _xlny(n01, p01) + _xlny(n10, 1 - p11) + _xlny(n11, p11)
    return -2 * (restricted - free)


def lr_cc(hits, p):
    n = counts(hits)
    # the Kupiec part uses the same T - 1 days as the independence part, or the sum means nothing
    return lr_pof(hits.shape[-1] - 1, n[1] + n[3], p) + lr_independence(*n)


def kupiec_exact(T, x, p) -> float:
    j = np.arange(T + 1)
    lr = lr_pof(T, j, p)
    return float(binom.pmf(j[lr >= lr[x] - EPS], T, p).sum())


_CC_NULL: dict = {}


def cc_simulated(hits, p, seed: int, sims: int) -> float:
    """Monte Carlo test. The +1 counts the observed series itself, so p is never 0 and the level is exact."""
    T = len(hits)
    key = (T, p, seed, sims)
    if key not in _CC_NULL:
        out = []
        for a in range(0, sims, 2000):
            u = uniforms(seed, 120, np.arange(a, min(a + 2000, sims)), 0, T)
            out.append(lr_cc(u < p, p))
        _CC_NULL[key] = np.concatenate(out)
    return float((1 + (_CC_NULL[key] >= lr_cc(np.asarray(hits), p) - EPS).sum()) / (sims + 1))


def traffic_light(x: int) -> dict:
    v, e = MULTIPLIERS[min(x, 10)]
    return {"zone": "green" if x <= 4 else "yellow" if x <= 9 else "red", "var_multiplier": v, "es_multiplier": e}


def acerbi_szekely_z2(loss, var, es, a_bp: int) -> float:
    k = loss > var
    return float(1 - (loss[k] / es[k]).sum() / (len(loss) * (1 - a_bp / 10000)))


def full_report(bt: dict, cfg: dict, seed: int) -> dict:
    """Every statistic for one history, kept with its inputs so a reader can redo it by hand."""
    loss, Z = -np.asarray(bt["pnl"]), cfg["zone_days"]
    out = {"days": len(loss)}
    for a in (9900, 9750):
        p, hits = 1 - a / 10000, loss > np.asarray(bt[f"var_{a}"])
        x, n = int(hits.sum()), counts(hits)
        pof, cc = float(lr_pof(len(loss), x, p)), float(lr_cc(hits, p))
        out[f"var_{a}"] = {
            "exceptions": x, "expected": len(loss) * p, "n00": int(n[0]), "n01": int(n[1]), "n10": int(n[2]), "n11": int(n[3]),
            "lr_pof": pof, "p_pof_exact": kupiec_exact(len(loss), x, p), "p_pof_chi2": float(chi2.sf(pof, 1)),
            "lr_ind": float(lr_independence(*n)), "lr_cc": cc,
            "p_cc_simulated": cc_simulated(hits, p, seed, cfg["cc_simulations"]), "p_cc_chi2": float(chi2.sf(cc, 2)),
            "dates": [bt["next_date"][i] for i in np.flatnonzero(hits)]}
    x = int((loss > np.asarray(bt["var_9900"]))[-Z:].sum())
    out["traffic_light"] = {"days": Z, "exceptions": x, **traffic_light(x)}
    out["z2_es_9750"] = acerbi_szekely_z2(loss[-Z:], np.asarray(bt["var_9750"])[-Z:], np.asarray(bt["es_9750"])[-Z:], 9750)
    return out


def size_and_power(T: int, p: float) -> dict:
    """How often each rule rejects, so a pass can be weighed. Kupiec exactly; no simulation."""
    j = np.arange(T + 1)
    keep = lr_pof(T, j, p) <= chi2.ppf(0.95, 1)
    pe = np.array([kupiec_exact(T, k, p) for k in range(min(T, 80) + 1)])
    keep_exact = np.zeros(T + 1, bool)
    keep_exact[:len(pe)] = pe >= 0.05
    f = lambda k, q: float(1 - binom.pmf(j[k], T, q).sum())
    return {"days": T, "accept_chi2": [int(j[keep][0]), int(j[keep][-1])], "accept_exact": [int(j[keep_exact][0]), int(j[keep_exact][-1])],
            "size_chi2": f(keep, p), "size_exact": f(keep_exact, p), "power_double_chi2": f(keep, 2 * p),
            "power_double_exact": f(keep_exact, 2 * p)}
