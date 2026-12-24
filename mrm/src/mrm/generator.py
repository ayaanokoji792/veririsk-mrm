"""Rebuild the generated files of data/v1 from generator.json, byte for byte (SPEC section 2)."""
from __future__ import annotations

from datetime import date, timedelta
from pathlib import Path

import numpy as np

from .contract import RATINGS, STATES, factor_names, load_json
from .philox import normals, uniforms


def _round(x, d):
    return np.floor(np.asarray(x) * 10.0**d + 0.5) / 10.0**d


def weekdays(last: date, n: int) -> list[date]:
    out = []
    while len(out) < n:
        if last.weekday() < 5:
            out.append(last)
        last -= timedelta(days=1)
    return out[::-1]


def history(g: dict, stream: int, regimes: bool) -> tuple[list[str], np.ndarray]:
    n, days = g["rows"], weekdays(date.fromisoformat(g["asof"]), g["rows"])
    t = np.arange(1, n)
    from scipy.special import ndtri
    U = uniforms(g["seed"], stream, t, 0, 31)
    Z = ndtri(U)
    chol = {s: np.linalg.cholesky(np.array(g[f"corr_{s}"])) for s in ("calm", "stress")}
    dc, sd, rg = g["decay"], g["sd"], g["regime"]
    T, ct = np.array(g["ois"]["tenors"]), g["credit"]["tenors"]
    beta = np.array([g["credit"]["beta"][r] for r in RATINGS])
    s0 = np.array([g["credit"]["base_spread"][r] for r in RATINGS])
    ex, k = np.array(g["vol"]["expiries"]), np.array(g["vol"]["logm"])
    bS = np.array([e["beta"] for e in g["equity"]])
    a = b = c = v = 0.0
    nT, nr, nS, lnS = np.zeros(len(T)), np.zeros(7), np.zeros(4), np.zeros(4)
    slope = np.log(T / 5) / np.log(6)
    root = np.sqrt(.25 / ex)
    base = np.array([(e["atm"] + .01 / 3 * np.log2(ex / .25))[:, None] + root[:, None] * (-.30 * k + .40 * k * k)
                     for e in g["equity"]])
    z = np.empty((n, len(T))); cr = np.empty((n, 7 * len(ct))); S = np.empty((n, 4)); iv = np.empty((n, base.size))
    stress = False

    def put(i):
        z[i] = np.array(g["ois"]["base_zero"]) + a + b * slope + nT
        cr[i] = (s0 * np.exp(beta * c + nr)[:, None]).ravel()
        S[i] = lnS
        iv[i] = (base * np.exp((v + nS)[:, None] * root)[..., None]).ravel()
    put(0)
    for i in range(1, n):
        u, d = U[i - 1], Z[i - 1]
        if regimes:
            stress = (u[0] >= rg["p_exit"]) if stress else (u[0] < rg["p_enter"])
        f = (rg["stress_scale"] if stress else 1.0) * (chol["stress" if stress else "calm"] @ d[1:6])
        a = dc["level"] * a + sd["level"] * f[0]
        b = dc["slope"] * b + sd["slope"] * f[1]
        c = dc["credit"] * c + sd["credit"] * f[2]
        v = dc["vol"] * v + sd["vol"] * f[4]
        nT = dc["ois_noise"] * nT + sd["ois_noise"] * d[6:16]
        nr = dc["rating_noise"] * nr + sd["rating_noise"] * d[16:23]
        lnS = lnS + sd["equity"] * bS * f[3] + sd["equity_noise"] * d[23:27]
        nS = dc["vol_noise"] * nS + sd["vol_noise"] * d[27:31]
        put(i)
    S = np.exp(S - S[-1]) * np.array([e["spot"] for e in g["equity"]])
    dec = g["decimals"]
    X = np.hstack([_round(z, dec["ois"]), _round(cr, dec["cr"]), _round(S, dec["eq"]), _round(iv, dec["iv"])])
    return [str(d) for d in days], X


def history_text(g: dict, market: dict, stream: int, regimes: bool) -> str:
    dates, X = history(g, stream, regimes)
    d = g["decimals"]
    dp = [d[n.split(":")[0]] for n in factor_names(market)]
    pattern = ",".join(f"%.{k}f" for k in dp)
    return "\n".join([",".join(["date", *factor_names(market)])] + [f"{t}," + pattern % tuple(x) for t, x in zip(dates, X)]) + "\n"


def rating_events_text(g: dict, G: np.ndarray) -> str:
    n, years, lines = g["rating_events"]["obligors"], g["rating_events"]["years"], ["obligor,start,time,from,to"]
    alive, state, clock, step = np.arange(n), np.arange(n) % 7, np.zeros(n), 0
    out = []
    while len(alive):
        u = uniforms(g["seed"], g["streams"]["rating_events"], alive, step, 2)
        keep = []
        for o, (u0, u1) in zip(alive, u):
            s = state[o]
            clock[o] += float(_round(-np.log(u0) / -G[s, s], 8))
            if clock[o] >= years:
                continue
            p = np.where(np.arange(8) == s, 0.0, G[s]) / -G[s, s]
            to = int(np.searchsorted(np.cumsum(p), u1, side="right"))
            out.append((o, step, f"{o},{STATES[o % 7]},{clock[o]:.8f},{STATES[s]},{STATES[to]}"))
            state[o] = to
            if to < 7:
                keep.append(o)
        alive, step = np.array(keep, int), step + 1
    return "\n".join(lines + [r[2] for r in sorted(out)]) + "\n"


def sector_returns_text(g: dict, market: dict) -> str:
    c = g["sector_returns"]
    z = normals(g["seed"], g["streams"]["sector_returns"], np.arange(c["weeks"]), 0, len(market["sectors"]))
    r = _round(c["weekly_sd"] * z @ np.linalg.cholesky(np.array(market["sector_corr"], float)).T, 8)
    r = r + 0.0  # no negative zero
    return "\n".join([",".join(["week", *market["sectors"]])]
                     + [f"{i + 1}," + ",".join(f"{v:.8f}" for v in x) for i, x in enumerate(r)]) + "\n"


def check(spec, folder) -> list[str]:
    from .calibrate import quotes_from_market
    g, folder = load_json(spec), Path(folder)
    market = load_json(folder / "market.json")
    st = g["streams"]
    texts = {
        "history.csv": history_text(g, market, st["history"], True),
        "history_null.csv": history_text(g, market, st["history_null"], False),
        "rating_events.csv": rating_events_text(g, np.array(market["transition"]["generator"])),
        "sector_returns.csv": sector_returns_text(g, market)}
    bad = []
    for name, text in texts.items():
        have = (folder / name).read_bytes()
        if have != text.encode("ascii"):
            a, b = have.decode().splitlines(), text.splitlines()
            row = next((i for i, (p, q) in enumerate(zip(a, b), 1) if p != q), min(len(a), len(b)) + 1)
            bad.append(f"{name}: differs from the rebuilt file, first at line {row} "
                       f"({sum(p != q for p, q in zip(a, b))} of {len(a)} lines, {len(a)} against {len(b)} rows)")
    q = load_json(folder / "quotes.json")
    if quotes_from_market(market) != {k: v for k, v in q.items() if k != "schema"}:
        bad.append("quotes.json: differs from the quotes rebuilt from market.json")
    P = _expm(np.array(market["transition"]["generator"]))
    if np.abs(P - np.array(market["transition"]["p_1y"])).max() > 2e-12:  # rounding is absorbed by the diagonal
        bad.append("market.json: p_1y is not exp(G) within 2e-12")
    return bad


def _expm(G):
    from scipy.linalg import expm
    return expm(G)
