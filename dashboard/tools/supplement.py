#!/usr/bin/env python3
"""Curves the dashboard needs that contract v1 has no file for.

Contract v1 publishes one loss histogram per measure (Gaussian) and the correlation
stress at a few points. The copula toggle and the correlation slider need a Student-t
histogram and a curve. This script produces them from data/v1 with the formulas and the
random-number coordinates of SPEC.md sections 3 to 5, so each output has at least one
number that must equal a contract number. publish.py checks those anchors on every build.

  copula_hist.csv       loss histogram, both copulas, with the paths that hold a default
  copula_summary.csv    tail numbers and the split of mean loss, both copulas
  copula_contrib.csv    issuer shares of the 99.9% ES, both copulas, plain Monte Carlo
  class_corr_grid.csv   VaR and ES as the four risk classes move together (Iman-Conover)
  credit_corr_grid.csv  EC and IRC loss as asset correlations rise (importance sampling)

Usage: python dashboard/tools/supplement.py [--data data/v1] [--scenarios FILE] [--out DIR]
Needs numpy and scipy. About four minutes on four cores.
"""
import argparse, calendar, csv, datetime as dt, json, os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.special import ndtr, ndtri

ROOT = Path(__file__).resolve().parents[2]
RATINGS = ["AAA", "AA", "A", "BBB", "BB", "B", "CCC", "D"]
CASES = {"EC": (("trading", "banking"), "p_1y", 1, 1), "IRC": (("trading",), "p_3m", 4, 2)}
TAIL, DEFENSIVE = 0.001, 0.125


# ---------------------------------------------------------------- random numbers (SPEC 2)
_M0, _M1 = np.uint64(0xD2E7470EE14C6C93), np.uint64(0xCA5A826395121157)
_W0, _W1, _MASK = 0x9E3779B97F4A7C15, 0xBB67AE8584CAA73B, (1 << 64) - 1
_LO, _32 = np.uint64(0xFFFFFFFF), np.uint64(32)


def _mulhilo(a, b):
    al, ah, bl, bh = a & _LO, a >> _32, b & _LO, b >> _32
    ll, lh, hl, hh = al * bl, al * bh, ah * bl, ah * bh
    mid = (ll >> _32) + (lh & _LO) + (hl & _LO)
    return hh + (lh >> _32) + (hl >> _32) + (mid >> _32), a * b


def uniforms(seed, stream, path, step, dims):
    """Philox4x64-10: the draw is a function of (dimension, step, path, stream) only."""
    blocks = np.arange((dims + 3) // 4, dtype=np.uint64)[None, :]
    c = np.broadcast_arrays(blocks, np.uint64(step), np.asarray(path, np.uint64)[:, None], np.uint64(0))
    c0, c1, c2, c3 = [np.asarray(x, np.uint64) for x in c]
    with np.errstate(over="ignore"):
        for r in range(10):
            k0, k1 = np.uint64((seed + r * _W0) & _MASK), np.uint64((stream + r * _W1) & _MASK)
            (h0, l0), (h1, l1) = _mulhilo(_M0, c0), _mulhilo(_M1, c2)
            c0, c1, c2, c3 = h1 ^ c1 ^ k0, l1, h0 ^ c3 ^ k1, l0
    x = np.stack([c0, c1, c2, c3], -1).reshape(len(path), -1)[:, :dims]
    return ((x >> np.uint64(12)).astype(float) + 0.5) * 2.0**-52


# ---------------------------------------------------------------- pricing (SPEC 3)
def moment(k, x):
    """M_k(x): integral of y^k exp(-xy) over [0, 1]."""
    small = np.abs(x) <= 1
    xs, s, term = np.where(small, x, 0.0), np.zeros_like(x), np.ones_like(x)
    for n in range(21):
        s, term = s + term / (n + k + 1), term * (-xs) / (n + 1)
    xl = np.where(small, 2.0, x)
    e = np.exp(-xl)
    m = (1 - e) / xl
    for j in range(1, k + 1):
        m = (j * m - e) / xl
    return np.where(small, s, m)


def schedule(asof, maturity, freq):
    out, k = [maturity], 0
    while out[-1] > asof:
        k += 12 // freq
        month = maturity.month - 1 - k
        y, m = maturity.year + month // 12, month % 12 + 1
        out.append(dt.date(y, m, min(maturity.day, calendar.monthrange(y, m)[1])))
    return np.array([(d - asof).days / 365.0 for d in out[::-1]])


def cumulative(tenors, values, t):
    """Piecewise linear through (0, 0) and (T_k, x_k T_k), last value held flat beyond."""
    inside = np.interp(t, np.r_[0.0, tenors], np.r_[0.0, tenors * values])
    return np.where(t > tenors[-1], values[-1] * t, inside)


def credit_pv(p, issuer, rating, market):
    n = p["notional"]
    if rating == "D":
        return n * p["recovery"]
    asof = dt.date.fromisoformat(market["asof"])
    zt, zero = np.array(market["ois"]["tenors"], float), np.array(market["ois"]["zero"])
    ct, spread = np.array(market["credit"]["tenors"], float), np.array(market["credit"]["spread"][rating])
    avg_h = np.maximum.accumulate(spread * issuer["spread_mult"] / (1 - market["credit"]["recovery_quote"]) * ct) / ct
    u = schedule(asof, dt.date.fromisoformat(p["maturity"]), p.get("freq", 4))
    basis = p.get("basis_bp", 0.0) * 1e-4 if p["type"] == "BOND" else 0.0
    knots = {0.0, u[-1], *(t for t in np.r_[zt, ct] if t < u[-1])}
    if p["type"] == "CDS":
        knots |= set(u[1:])
    knots = np.array(sorted(knots))
    disc = lambda t: cumulative(zt, zero, t) + basis * t
    haz = lambda t: cumulative(ct, avg_h, t)
    lk, hk, pay = disc(knots), haz(knots), np.exp(-disc(u[1:]) - haz(u[1:]))
    dh, width = np.diff(hk), np.diff(knots)
    x, d = dh + np.diff(lk), np.exp(-lk - hk)[:-1]
    prot = (dh * d * moment(0, x)).sum()
    if p["type"] == "BOND":
        return n * (p["coupon"] / p["freq"] * pay.sum() + pay[-1] + p["recovery"] * prot)
    start = u[np.searchsorted(u[1:], knots[1:] - 1e-12)]
    accrued = (dh * d * ((knots[:-1] - start) * moment(0, x) + width * moment(1, x))).sum()
    return n * ((1 - p["recovery"]) * prot - p["coupon"] * 365 / 360 * ((np.diff(u) * pay).sum() + accrued))


# ---------------------------------------------------------------- credit model (SPEC 5)
def t4_quantile(p):
    a = np.sqrt(np.clip(4 * p * (1 - p), 1e-300, 1))
    return np.sign(p - 0.5) * 2 * np.sqrt(np.maximum(np.cos(np.arccos(a) / 3) / a - 1, 0))


def model(measure, cfg, market, pf, lam=0.0, kappa=0.0):
    """Loss tables and thresholds. States run from worst to best: 0 = default, 7 = AAA."""
    books, matrix, steps, stream = CASES[measure]
    sr = cfg["credit"]["sigma_r"]
    pos = [p for p in pf["positions"] if p["type"] in ("BOND", "CDS") and p["book"] in books]
    used = {p["issuer"] for p in pos}
    iss = [i for i in pf["issuers"] if i["rating"] != "D" and i["id"] in used]
    omega = np.array(market["sector_corr"])
    chol = np.linalg.cholesky((1 - lam) * omega + lam)
    rho = np.array([i["rho"] for i in iss])
    cum = np.cumsum(np.array(market["transition"][matrix])[[RATINGS.index(i["rating"]) for i in iss]][:, ::-1], 1)[:, :7]
    width = max(sum(p["issuer"] == i["id"] for p in pos) for i in iss)
    table, a, b, m = np.zeros((len(iss), 8)), *np.zeros((3, len(iss), width))
    for r, i in enumerate(iss):
        for k, p in enumerate(q for q in pos if q["issuer"] == i["id"]):
            v0 = credit_pv(p, i, i["rating"], market)
            table[r, :0:-1] += [v0 - credit_pv(p, i, j, market) for j in RATINGS[:7]]
            m[r, k] = ndtri(p["recovery"]) * np.sqrt(1 + sr**2)
            if p["type"] == "BOND":                       # loss given default = a + b * recovery
                a[r, k], b[r, k] = v0, -p["notional"]
            else:
                u0 = schedule(dt.date.fromisoformat(market["asof"]), dt.date.fromisoformat(p["maturity"]), 4)[0]
                a[r, k], b[r, k] = v0 - p["notional"] * (1 + p["coupon"] * u0 * 365 / 360), p["notional"]
    table[:, 0] = (a + b * ndtr(m / np.sqrt(1 + sr**2))).sum(1)
    return dict(ids=[i["id"] for i in iss], load=chol[[market["sectors"].index(i["sector"]) for i in iss]],
                rho=rho + kappa * (1 - rho), cum=np.minimum(cum, 1.0), table=table, a=a, b=b, m=m, steps=steps,
                stream=stream, seed=cfg["seed"], sr=sr, rr=cfg["credit"]["rho_r"])


def tilt(p, unit):
    """Solve Psi'(theta) x = x in scaled units: bracketed Newton with forced bisection."""
    def f(t, q):
        e = q * np.exp(t[:, None, None, None] * unit)
        mass = e.sum(-1)
        m1, m2 = (e * unit).sum(-1) / mass, (e * unit * unit).sum(-1) / mass
        return np.log(mass).sum((1, 2)), m1.sum((1, 2)), (m2 - m1**2).sum((1, 2))
    t = np.zeros(len(p))
    _, g, h = f(t, p)
    ix = np.where(g < 1)[0]
    cur, lo, hi, g, h, q, it = np.zeros(len(ix)), np.zeros(len(ix)), np.full(len(ix), np.inf), g[ix], h[ix], p[ix], 0
    while len(ix):
        lo, hi = np.where(g < 1, cur, lo), np.where(g >= 1, cur, hi)
        new = cur + (1 - g) / np.maximum(h, 1e-300)
        it += 1
        bad = ~((new > lo) & (new < hi)) | (it % 3 == 0)
        cur = np.minimum(np.where(bad, np.where(np.isinf(hi), 2 * lo + 1, (lo + hi) / 2), new), 500.0)
        _, g, h = f(cur, q)
        done = (np.abs(g - 1) < 1e-12) | ((cur >= 500) & (g < 1)) | ((hi - lo) < 1e-15 * np.maximum(1, lo))
        t[ix[done]] = cur[done]
        ix, cur, lo, hi, g, h, q = (v[~done] for v in (ix, cur, lo, hi, g, h, q))
    return t, f(t, p)[0]


def simulate(c, start, n, stream, copula="gaussian", mu=None, x=None, detail=False):
    """Paths start..start+n. Returns loss and weight, then Z, or per-issuer loss and default loss."""
    steps, (ni, d) = c["steps"], c["load"].shape
    path = np.arange(start, start + n)
    t4 = copula == "student_t4"
    u = np.stack([uniforms(c["seed"], stream, path, s, d + 2 * ni + 2 * t4) for s in range(steps)], 1)
    z, plain = ndtri(u[:, :, :d]), path % 4096 < int(DEFENSIVE * 4096)
    if mu is not None:
        z = z + np.where(plain, 0, 1)[:, None, None] * mu
    psi = np.einsum("psd,id->psi", z, c["load"])
    if t4:
        w4 = np.sqrt(-2 * np.log(u[:, :, -2] * u[:, :, -1]) / 4)
        theta = t4_quantile(c["cum"])[None, None] * w4[:, :, None, None]
    else:
        theta = ndtri(c["cum"])[None, None]
    cond = ndtr((theta - (np.sqrt(c["rho"]) * psi)[..., None]) / np.sqrt(1 - c["rho"])[:, None])
    p = np.diff(np.concatenate([cond, np.ones(cond.shape[:-1] + (1,))], -1), axis=-1, prepend=0.0)
    q = p
    if x is not None:
        unit = c["table"][None, None] / x
        th, log_mgf = tilt(p, unit)
        q = p * np.exp(th[:, None, None, None] * unit)
        q /= q.sum(-1, keepdims=True)
        q = np.where(plain[:, None, None, None], p, q)
    state = (u[:, :, d:d + 2 * ni:2, None] > np.cumsum(q, -1)[..., :7]).sum(-1)
    tabled = np.take_along_axis(np.broadcast_to(c["table"], p.shape), state[..., None], -1)[..., 0]
    loss, hit = tabled.copy(), np.where(state == 0)
    if len(hit[0]):
        g = np.sqrt(c["rr"]) * psi + np.sqrt(1 - c["rr"]) * ndtri(u[:, :, d + 1:d + 2 * ni:2])
        rec = ndtr(c["m"][hit[2]] + c["sr"] * g[hit][:, None])
        loss[hit] = (c["a"][hit[2]] + c["b"][hit[2]] * rec).sum(1)
    total, w = loss.sum((1, 2)), np.ones(n)
    if x is not None:
        lam = (mu * z).sum((1, 2)) - 0.5 * steps * (mu**2).sum() + th * tabled.sum((1, 2)) / x - log_mgf
        w = 1 / (DEFENSIVE + (1 - DEFENSIVE) * np.exp(np.minimum(lam, 700)))
    if detail:
        return total, w, loss.sum(1), (loss * (state == 0)).sum((1, 2)), (state == 0).any((1, 2))
    return total, w, z.sum(1)


def run(pool, c, n, stream, start=0, **kw):
    parts = [pool.submit(simulate, c, start + s, 4096, stream, **kw) for s in range(0, n, 4096)]
    return [np.concatenate(v) for v in zip(*(f.result() for f in parts))]


def tail_quantile(loss, w, tau):
    order = np.argsort(-loss, kind="stable")
    run_sum = np.cumsum(w[order]) / len(loss)
    return loss[order[np.searchsorted(run_sum, tau * (1 + 1e-13), side="right")]]


def tail_stats(loss, w):
    n, q = len(loss), tail_quantile(loss, w, TAIL)
    s = np.sqrt(np.var(w * (loss > q)) / n)
    width = tail_quantile(loss, w, max(TAIL - 1.96 * s, 1e-12)) - tail_quantile(loss, w, TAIL + 1.96 * s)
    return q, width / 3.92, q + (w * np.maximum(loss - q, 0)).sum() / n / TAIL


def pilot(pool, c, n):
    stream = c["stream"] + 2
    loss, w, z = run(pool, c, n, stream)
    x = tail_quantile(loss, w, 0.01)
    mu = z[loss >= x].mean(0) / c["steps"]
    loss, w, z = run(pool, c, n, stream, start=n, mu=mu, x=x)
    x = tail_quantile(loss, w, TAIL)
    k = loss >= x
    return (w[k][:, None] * z[k]).sum(0) / w[k].sum() / c["steps"], x


# ---------------------------------------------------------------- class correlation (SPEC 7)
def var_es(loss, var_bp=9900, es_bp=9750):
    s, n = np.sort(loss), len(loss)
    k = (n * es_bp + 9999) // 10000
    es = (s[k:].sum() + (k - n * es_bp / 1e4) * s[k - 1]) / (n * (1 - es_bp / 1e4))
    return s[((n + 1) * var_bp + 9999) // 10000 - 1], es


def class_corr_rows(scenarios):
    rows = list(csv.DictReader(open(scenarios)))
    for h in (1, 10):
        x = np.array([[float(r[k]) for k in ("pnl_ir", "pnl_cr", "pnl_eq", "pnl_vol")]
                      for r in rows if r["book"] == "trading" and int(r["horizon"]) == h])
        n = len(x)
        s = np.empty_like(x)
        for j in range(4):
            s[np.argsort(x[:, j], kind="stable"), j] = ndtri(np.arange(1, n + 1) / (n + 1))
        base = np.corrcoef(s.T)
        for lam in np.arange(21) / 20:
            y = np.sort(x, 0)
            if lam < 1:                                   # at 1 the target is singular: use the limit
                t = s @ np.linalg.inv(np.linalg.cholesky(base)).T @ np.linalg.cholesky((1 - lam) * base + lam).T
                y = np.empty_like(x)
                for j in range(4):
                    y[np.argsort(t[:, j], kind="stable"), j] = np.sort(x[:, j])
            yield [float(lam), h, *var_es(-y.sum(1))]


# ---------------------------------------------------------------- main
def write(path, header, rows):
    text = lambda v: v if isinstance(v, str) else str(v) if isinstance(v, (int, np.integer)) else repr(float(v))
    path.write_text("\n".join([",".join(header), *(",".join(map(text, r)) for r in rows)]) + "\n")
    print("wrote", path, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=ROOT / "data/v1")
    ap.add_argument("--scenarios", type=Path, default=ROOT / "docs/contract/golden/scenarios.csv")
    ap.add_argument("--out", type=Path, default=ROOT / "dashboard/supplement")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cfg, market, pf = (json.loads((a.data / f"{n}.json").read_text()) for n in ("config", "market", "portfolio"))
    write(a.out / "class_corr_grid.csv", ["lambda", "horizon", "var_9900", "es_9750"], class_corr_rows(a.scenarios))

    edges = np.linspace(-1e7, 2.5e8, 131)                 # first 65 bins are those of credit_hist.csv
    hist, summary, contrib, grid = [], [], [], []
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        for measure, (_, _, steps, stream) in CASES.items():
            c = model(measure, cfg, market, pf)
            for copula in ("gaussian", "student_t4"):
                loss, w, by_issuer, dflt, any_d = run(pool, c, cfg["credit"]["n_naive"], stream, copula=copula, detail=True)
                q, se, es = tail_stats(loss, w)
                every, _ = np.histogram(loss, edges)
                withd, _ = np.histogram(loss[any_d], edges)
                hist += [[measure, copula, edges[k], edges[k + 1], every[k], withd[k]] for k in range(len(every))]
                summary.append([measure, copula, len(loss), q, se, es, loss.mean(), dflt.mean(), any_d.mean(),
                                int((loss < edges[0]).sum()), int((loss >= edges[-1]).sum())])
                share = by_issuer[loss >= q].sum(0) / loss[loss >= q].sum()
                contrib += [[measure, copula, i, s * es] for i, s in zip(c["ids"], share)]
                print(measure, copula, q, flush=True)
            for lam in np.arange(10) / 10:
                c = model(measure, cfg, market, pf, lam, lam / 2)   # kappa = lambda / 2, as in gfc_2008
                mu, x = pilot(pool, c, cfg["credit"]["n_pilot"])
                loss, w, _ = run(pool, c, cfg["credit"]["n_is"], stream, mu=mu, x=x)
                grid.append([measure, float(lam), float(lam / 2), *tail_stats(loss, w)])
                print(measure, lam, grid[-1][3], flush=True)
    write(a.out / "copula_hist.csv", ["measure", "copula", "bin_lo", "bin_hi", "count", "count_default"], hist)
    write(a.out / "copula_summary.csv", ["measure", "copula", "n", "var_9990", "se", "es_9990", "mean_loss",
                                         "mean_default", "p_any_default", "below", "above"], summary)
    write(a.out / "copula_contrib.csv", ["measure", "copula", "issuer", "es_9990"], contrib)
    write(a.out / "credit_corr_grid.csv", ["measure", "lambda", "kappa", "var_9990", "se", "es_9990"], grid)


if __name__ == "__main__":
    main()
