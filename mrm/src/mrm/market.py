"""Challenger market-risk engine: SPEC sections 4 and 6, on top of `reprice.Book`.

Every number is full revaluation. Nothing here reads engine output.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import os

import numpy as np
from scipy.stats import binom, norm

from .contract import CLASSES, Data
from .reprice import Book

CHUNK = 10_000


# ---------------------------------------------------------------- order statistics
def var_rank(n: int, a_bp: int) -> int:
    """Rank from the predictive form: a new draw exceeds L_(k) with probability (n + 1 - k)/(n + 1)."""
    return ((n + 1) * a_bp + 9999) // 10000


def var(losses, a_bp: int) -> float:
    L = np.sort(losses)
    return float(L[var_rank(len(L), a_bp) - 1])


def es(losses, a_bp: int) -> float:
    """Acerbi-Tasche: average of the worst n(1 - a) losses, with a fractional weight at the edge."""
    L, n = np.sort(losses), len(losses)
    k = (n * a_bp + 9999) // 10000
    na = n * a_bp / 10000
    return float((L[k:].sum() + (k - na) * L[k - 1]) / (n - na))


def var_interval(losses, a_bp: int) -> tuple[float, float]:
    """Order-statistic interval: how many of n losses fall below the true quantile is binomial."""
    L, n, a = np.sort(losses), len(losses), a_bp / 10000
    lo = int(binom.ppf(0.025, n, a))
    hi = min(int(binom.ppf(0.975, n, a)) + 1, n)
    return float(L[max(lo, 1) - 1]), float(L[hi - 1])


# ---------------------------------------------------------------- scenarios
def shocked(x0: np.ndarray, frm: np.ndarray, to: np.ndarray, n_rates: int) -> np.ndarray:
    """Differences for zero rates, which can be near zero; ratios for everything else."""
    out = x0 * (to / frm)
    out[:, :n_rates] = x0[:n_rates] + (to[:, :n_rates] - frm[:, :n_rates])
    return out


def pv_sum(book: Book, X, which) -> np.ndarray:
    return np.concatenate([book.pv(X[a:a + CHUNK], which).sum(1) for a in range(0, len(X), CHUNK)])


def scenarios(data: Data, book: Book, dates, H, horizon: int, window: int) -> dict:
    """Full and one-class-at-a-time P&L of each book under overlapping `horizon`-day moves."""
    ends = np.arange(len(H) - window, len(H))
    X = shocked(data.x0, H[ends - horizon], H[ends], data.slices["ir"].stop)
    base = book.pv(data.x0)[0]
    pnl = {"total": book.pv(X) - base}
    for c in CLASSES:
        Xc = np.tile(data.x0, (len(X), 1))
        Xc[:, data.slices[c]] = X[:, data.slices[c]]
        pnl[c] = book.pv(Xc) - base
    out = {"from": [dates[e - horizon] for e in ends], "to": [dates[e] for e in ends]}
    for b in ("trading", "banking"):
        out[b] = {k: v[:, book.books == b].sum(1) for k, v in pnl.items()}
    return out


# ---------------------------------------------------------------- backtest
_W: dict = {}


def _init(folder, which):
    data = Data(folder)
    _W.update(data=data, book=Book(data.market, data.portfolio), hist=data.history(which)[1])
    _W["idx"] = np.flatnonzero(_W["book"].books == data.config["market_risk"]["capital_book"])


def _backtest_day(t):
    d, book, H, idx = _W["data"], _W["book"], _W["hist"], _W["idx"]
    w, nr = d.config["market_risk"]["window"], d.slices["ir"].stop
    X = shocked(H[t], H[t - w:t], H[t - w + 1:t + 1], nr)
    v = book.pv(np.vstack([H[t], H[t + 1], X]), idx).sum(1)
    loss = v[0] - v[2:]
    return var(loss, 9900), var(loss, 9750), es(loss, 9750), v[1] - v[0]


def backtest(data: Data, which: str, workers: int | None = None) -> dict:
    dates, H = data.history(which)
    days = data.config["backtest"]["days"]
    ts = range(len(H) - 1 - days, len(H) - 1)
    with ProcessPoolExecutor(workers or os.cpu_count(), initializer=_init, initargs=(data.path, which)) as ex:
        r = np.array(list(ex.map(_backtest_day, ts, chunksize=20)))
    return {"date": [dates[t] for t in ts], "next_date": [dates[t + 1] for t in ts],
            "var_9900": r[:, 0], "var_9750": r[:, 1], "es_9750": r[:, 2], "pnl": r[:, 3]}


# ---------------------------------------------------------------- Greeks and P&L explain
def bump_sizes(data: Data, x: np.ndarray) -> np.ndarray:
    """Absolute central-difference step for each factor."""
    g, s = data.config["greeks"], data.slices
    h = np.empty(len(x))
    h[s["ir"]], h[s["cr"]], h[s["vol"]] = g["rate_abs"], g["spread_abs"], g["vol_abs"]
    h[s["eq"]] = g["spot_rel"] * x[s["eq"]]
    return h


def units(data: Data) -> np.ndarray:
    """Size of the '+1 move' of the sign convention: 1 bp, 1 bp, 1 USD of spot, 1 vol point."""
    u, s = np.empty(len(data.x0)), data.slices
    u[s["ir"]], u[s["cr"]], u[s["eq"]], u[s["vol"]] = 1e-4, 1e-4, 1.0, 0.01
    return u


def bucket_sens(data: Data, book: Book, x: np.ndarray, which) -> np.ndarray:
    """(positions, 129) sensitivities, one factor at a time, vol read again from the unmoved grid."""
    h = bump_sizes(data, x)
    up, dn = book.pv(x + np.diag(h), which), book.pv(x - np.diag(h), which)
    return ((up - dn) / (2 * h[:, None])).T * units(data)


def _explain_day(t):
    d, book, H, idx = _W["data"], _W["book"], _W["hist"], _W["idx"]
    x, y, s = H[t], H[t + 1], d.slices
    alone = np.tile(x, (4, 1))
    for i, c in enumerate(CLASSES):
        alone[i, s[c]] = y[s[c]]
    v = book.pv(np.vstack([x, y, alone]), idx).sum(1)
    P, full = v[2:] - v[0], v[1] - v[0]

    move = (y - x) / units(d)
    first = bucket_sens(d, book, x, idx) * move
    E = np.array([first[:, s[c]].sum() for c in CLASSES])

    # second order: parallel convexity times the curve move at the position's own maturity
    c10 = d.config["greeks"]["convexity_abs"]
    for i, c in enumerate(("ir", "cr")):
        e = np.zeros(len(x))
        e[s[c]] = c10
        conv = (np.array([1, -2, 1]) @ book.pv(np.vstack([x + e, x, x - e]), idx)) / c10**2
        for n, k in enumerate(idx):
            if c == "ir":
                mv = np.interp(book.maturity[k], book.ot, (y - x)[s["ir"]])
            elif "issuer" in book.positions[k] and book.legs[k] is not None:
                a = book.i_cr + 5 * _rating_index(book.legs[k].rating)
                mv = np.interp(book.maturity[k], book.ct, (y - x)[a:a + len(book.ct)])
            else:
                continue
            E[i] += 0.5 * conv[n] * mv**2
    for n in range(len(book.eq)):
        j, h = book.i_eq + n, d.config["greeks"]["spot_rel"] * x[book.i_eq + n]
        e = np.zeros(len(x))
        e[j] = h
        g = np.array([1, -2, 1]) @ book.pv(np.vstack([x + e, x, x - e]), idx).sum(1) / h**2
        E[2] += 0.5 * g * (y[j] - x[j])**2
    return [full, *P, *E, full - P.sum(), full - E.sum()]


def _rating_index(r):
    from .contract import RATINGS
    return RATINGS.index(r)


EXPLAIN_COLS = ["pnl"] + [f"alone_{c}" for c in CLASSES] + [f"expl_{c}" for c in CLASSES] + ["cross", "residual"]


def explain(data: Data, workers=None) -> dict:
    dates, H = data.history()
    ts = range(len(H) - 1 - data.config["backtest"]["explain_days"], len(H) - 1)
    with ProcessPoolExecutor(workers or os.cpu_count(), initializer=_init, initargs=(data.path, "main")) as ex:
        r = np.array(list(ex.map(_explain_day, ts, chunksize=5)))
    return {"date": [dates[t] for t in ts], "next_date": [dates[t + 1] for t in ts],
            **{c: r[:, i] for i, c in enumerate(EXPLAIN_COLS)}}


def position_greeks(data: Data, book: Book) -> dict[str, np.ndarray]:
    """b_ and r_ Greeks by central differences, and the option Greeks in closed form (a_)."""
    x, s, g = data.x0, data.slices, data.config["greeks"]
    n = len(book.positions)
    out = {f"{p}_{k}": np.zeros(n) for p in "abr" for k in ("delta", "gamma", "vega", "dv01", "cs01")}
    for name, c, h in (("dv01", "ir", g["rate_abs"]), ("cs01", "cr", g["spread_abs"])):
        e = np.zeros(len(x))
        e[s[c]] = h
        up, dn = book.pv(np.vstack([x + e, x - e]))
        out[f"r_{name}"] = out[f"b_{name}"] = (up - dn) / (2 * h) * 1e-4
    for i, p in enumerate(book.positions):
        if p["type"] != "EQOPT":
            continue
        j = book.i_eq + book.eq.index(p["underlying"])
        v0, o = book.option(x[None], i, parts=True)
        S, h, sig = o["S"][0], g["spot_rel"] * o["S"][0], o["sigma"]
        e = np.zeros(len(x))
        e[j] = h
        X = np.vstack([x + e, x, x - e])
        for pre, fixed in (("r", None), ("b", sig)):
            v = book.option(X, i, sigma=fixed)
            out[f"{pre}_delta"][i] = (v[0] - v[2]) / (2 * h)
            out[f"{pre}_gamma"][i] = (v[0] - 2 * v[1] + v[2]) / h**2
        hv = g["vol_abs"]
        out["b_vega"][i] = (book.option(x[None], i, sigma=sig + hv) - book.option(x[None], i, sigma=sig - hv))[0] / (2 * hv) * .01
        ev = np.zeros(len(x))
        ev[s["vol"]] = hv
        out["r_vega"][i] = np.subtract(*book.option(np.vstack([x + ev, x - ev]), i)) / (2 * hv) * .01
        eq, d1, w, q = np.exp(-o["q"] * o["T"]), o["d1"][0], o["w"], p["quantity"]
        out["a_delta"][i] = q * w * eq * norm.cdf(w * d1)
        out["a_gamma"][i] = q * eq * norm.pdf(d1) / (S * o["sd"][0])
        out["a_vega"][i] = .01 * q * S * eq * norm.pdf(d1) * np.sqrt(o["T"])
        # dual-delta form: rate sensitivity at fixed vol
        out["a_dv01"][i] = 1e-4 * q * w * p["strike"] * o["T"] * np.exp(-o["rT"][0]) * norm.cdf(w * (d1 - o["sd"][0]))
    return out


def stressed_state(data: Data, sc: dict) -> np.ndarray:
    """SPEC section 7, full revaluation: rates add, the rest multiply."""
    x, m, s = data.x0.copy(), sc["market"], data.slices
    x[s["ir"]] += m["ois_add"]
    nc = len(data.market["credit"]["tenors"])
    for i, v in enumerate(m["spread_mult"].values()):
        x[s["cr"].start + i * nc: s["cr"].start + (i + 1) * nc] *= v
    for i, e in enumerate(data.market["equity"]):
        x[s["eq"].start + i] *= m["spot_mult"][e["id"]]
    nk = len(data.market["equity"][0]["vol"]["logm"])
    x[s["vol"]] *= np.tile(np.repeat(m["vol_mult"], nk), len(data.market["equity"]))
    return x


def ladder(data: Data, book: Book) -> dict[tuple, float]:
    x, s, L, out = data.x0, data.slices, data.config["ladder"], {}
    keys, X = [], []
    for a in L["spot_pct"]:
        for b in L["vol_mult"]:
            y = x.copy()
            y[s["eq"]] *= 1 + a / 100
            y[s["vol"]] *= b
            keys.append(("spot_vol", a, b)); X.append(y)
    for a in L["rate_bp"]:
        for b in L["spread_mult"]:
            y = x.copy()
            y[s["ir"]] += a * 1e-4
            y[s["cr"]] *= b
            keys.append(("rate_spread", a, b)); X.append(y)
    d = book.pv(np.array(X)) - book.pv(x)[0]
    for bk in ("trading", "banking"):
        for k, v in zip(keys, d[:, book.books == bk].sum(1)):
            out[(bk, *k)] = float(v)
    return out


def parallel_dv(data: Data, book: Book, cls: str) -> np.ndarray:
    """Parallel 1 bp sensitivity by Richardson extrapolation, option vol held by strike.

    Two central differences (h and 2h) are combined so that the h^2 error cancels. This tests the
    closed-form Greeks with a method whose own error is about 1e-9 and shares no formula with them.
    """
    x, e = data.x0, np.zeros(len(data.x0))
    e[data.slices[cls]] = 1.0
    sig = {i: book.option(x[None], i, parts=True)[1]["sigma"]
           for i, p in enumerate(book.positions) if p["type"] == "EQOPT"}

    def central(h):
        X = np.vstack([x + h * e, x - h * e])
        v = book.pv(X)
        for i, s in sig.items():
            v[:, i] = book.option(X, i, sigma=s)
        return (v[0] - v[1]) / (2 * h)
    h = 2e-4
    return (4 * central(h) - central(2 * h)) / 3 * 1e-4
