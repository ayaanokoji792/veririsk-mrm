"""Challenger pricer: SPEC section 3, written from the text alone.

Two independent routes to the same price:

* `Book.pv` is vectorised over market states. A discount exponent is linear in the zero rates
  and a cumulative hazard is linear in the spreads, so a whole curve lookup is one matrix product
  and half a million revaluations are affordable in Python.
* `quadrature_pv` knows nothing about segments, moments or closed forms. It integrates
  P(u) h(u) Q(u) du numerically from curve functions. If the closed form were derived wrongly,
  both `Book.pv` and the engine could share the mistake; this route could not.
"""
from __future__ import annotations

import calendar
from datetime import date

import numpy as np
from scipy.special import ndtr

from .contract import RATINGS

ACCRUAL = 365 / 360  # CDS premium accrues on actual/360 while time runs on actual/365


# ---------------------------------------------------------------- schedules
def months_back(d: date, months: int) -> date:
    y, m = divmod(d.year * 12 + d.month - 1 - months, 12)
    return date(y, m + 1, min(d.day, calendar.monthrange(y, m + 1)[1]))


def schedule(maturity: date, freq: int, stop: date) -> list[date]:
    """Dates from maturity backwards until the first one on or before `stop`, oldest first."""
    out, n = [maturity], 0
    while out[-1] > stop:
        n += 1
        out.append(months_back(maturity, n * 12 // freq))  # always from maturity: no month-end drift
    return out[::-1]


# ---------------------------------------------------------------- curves
def curve_weights(tenors: np.ndarray, t: np.ndarray) -> np.ndarray:
    """W with exponent(t) = W @ (rate_k * T_k): linear through (0,0), then flat rate."""
    tenors, t = np.asarray(tenors, float), np.atleast_1d(np.asarray(t, float))
    knots = np.concatenate([[0.0], tenors])
    W = np.zeros((len(t), len(tenors)))
    for i, x in enumerate(t):
        if x >= tenors[-1]:
            W[i, -1] = x / tenors[-1]
        elif x > 0:
            j = np.searchsorted(knots, x, side="right") - 1
            f = (x - knots[j]) / (knots[j + 1] - knots[j])
            W[i, j] = f
            if j > 0:
                W[i, j - 1] = 1 - f
    return W


def m0_m1(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Integrals of e^{-xy} and y e^{-xy} over (0,1). Taylor near 0, where the ratio form cancels."""
    small = np.abs(x) < 0.5
    safe = np.where(small, 1.0, x)
    m0 = -np.expm1(-safe) / safe
    m1 = (m0 - np.exp(-safe)) / safe
    if small.any():
        s0, s1, term = np.zeros_like(x), np.zeros_like(x), np.ones_like(x)
        for n in range(18):
            s0 += term / (n + 1)
            s1 += term / (n + 2)
            term = term * -np.where(small, x, 0.0) / (n + 1)
        m0, m1 = np.where(small, s0, m0), np.where(small, s1, m1)
    return m0, m1


class _Credit:
    """One bond or CDS, reduced to weight matrices."""

    def __init__(self, p, issuer, asof, ot, ct, rq):
        mat = date.fromisoformat(p["maturity"])
        self.cds = p["type"] == "CDS"
        U = np.array([(d - asof).days / 365 for d in schedule(mat, 4 if self.cds else p["freq"], asof)])
        self.U, self.T, self.N, self.c, self.R = U, U[-1], p["notional"], p["coupon"], p["recovery"]
        self.freq = p.get("freq", 4)
        self.basis = p.get("basis_bp", 0.0) * 1e-4
        self.rating, self.mult, self.rq = issuer["rating"], issuer["spread_mult"], rq
        knots = {0.0, self.T} | {t for t in [*ot, *ct] if t < self.T}
        if self.cds:
            knots |= {u for u in U if u > 0}
        self.k = np.array(sorted(knots))
        self.d = np.diff(self.k)
        self.Wk, self.Hk = curve_weights(ot, self.k), curve_weights(ct, self.k)
        self.Wu, self.Hu = curve_weights(ot, U[1:]), curve_weights(ct, U[1:])
        self.start = U[np.searchsorted(U, self.k[:-1], side="right") - 1]  # coupon period of each segment

    def pv(self, ell_knots, haz_knots, basis_add):
        """ell_knots, haz_knots: (states, tenors) arrays of zT and of cumulative hazard."""
        b = 0.0 if self.cds else self.basis + basis_add
        lk = ell_knots @ self.Wk.T + b * self.k
        hk = haz_knots @ self.Hk.T
        surv = np.exp(-(ell_knots @ self.Wu.T + b * self.U[1:]) - haz_knots @ self.Hu.T)
        dH = np.diff(hk, axis=1)
        D = np.exp(-lk[:, :-1] - hk[:, :-1])
        m0, m1 = m0_m1(np.diff(lk, axis=1) + dH)
        prot = (dH * D * m0).sum(1)
        if not self.cds:
            return self.N * (self.c / self.freq * surv.sum(1) + surv[:, -1] + self.R * prot)
        fee = surv @ np.diff(self.U)
        accr = (dH * D * ((self.k[:-1] - self.start) * m0 + self.d * m1)).sum(1)
        return self.N * ((1 - self.R) * prot - self.c * ACCRUAL * (fee + accr))


class Book:
    """The portfolio at a fixed asof date, ready to be revalued at many market states."""

    def __init__(self, market: dict, portfolio: dict):
        self.market, self.asof = market, date.fromisoformat(market["asof"])
        self.positions = portfolio["positions"]
        self.ids = [p["id"] for p in self.positions]
        self.books = np.array([p["book"] for p in self.positions])
        self.issuers = {i["id"]: i for i in portfolio["issuers"]}
        self.ot = np.array(market["ois"]["tenors"], float)
        self.ct = np.array(market["credit"]["tenors"], float)
        self.rq = market["credit"]["recovery_quote"]
        self.eq = [e["id"] for e in market["equity"]]
        self.expiries = np.array(market["equity"][0]["vol"]["expiries"], float)
        self.logm = np.array(market["equity"][0]["vol"]["logm"], float)
        nz, nc, ns = len(self.ot), len(self.ct), len(self.eq)
        self.i_cr, self.i_eq = nz, nz + len(RATINGS) * nc
        self.i_iv = self.i_eq + ns
        self.maturity = np.array([self._t(p.get("maturity") or p["expiry"]) for p in self.positions])
        self.legs = []
        for p in self.positions:
            if p["type"] in ("BOND", "CDS"):
                iss = self.issuers[p["issuer"]]
                self.legs.append(None if iss["rating"] == "D" else
                                 _Credit(p, iss, self.asof, self.ot, self.ct, self.rq))
            elif p["type"] == "IRS":
                start, mat = date.fromisoformat(p["start"]), date.fromisoformat(p["maturity"])
                U = np.array([self._t(d) for d in schedule(mat, p["freq"], max(start, self.asof))])
                self.legs.append((U, curve_weights(self.ot, U)))
            else:
                self.legs.append(curve_weights(self.ot, [self._t(p["expiry"])])[0])

    def _t(self, d) -> float:
        d = date.fromisoformat(d) if isinstance(d, str) else d
        return (d - self.asof).days / 365

    # ---- one state block
    def hazard_knots(self, X, rating: str, mult: float) -> np.ndarray:
        a = self.i_cr + RATINGS.index(rating) * len(self.ct)
        H = X[:, a:a + len(self.ct)] * self.ct * mult / (1 - self.rq)
        return np.maximum.accumulate(np.maximum(H, 0.0), axis=1)  # never a negative default probability

    def sigma(self, X, name: int, T: float, k: np.ndarray) -> np.ndarray:
        """Vol lookup: linear in k with flat wings, then linear in total variance."""
        nt, nk = len(self.expiries), len(self.logm)
        a = self.i_iv + name * nt * nk
        grid = X[:, a:a + nt * nk].reshape(-1, nt, nk)
        kc = np.clip(k, self.logm[0], self.logm[-1])
        j = np.clip(np.searchsorted(self.logm, kc, side="right") - 1, 0, nk - 2)
        f = (kc - self.logm[j]) / (self.logm[j + 1] - self.logm[j])
        r = np.arange(len(X))
        at = grid[r, :, j] * (1 - f)[:, None] + grid[r, :, j + 1] * f[:, None]
        e = self.expiries
        if T <= e[0]:
            return at[:, 0]
        if T >= e[-1]:
            return at[:, -1]
        i = int(np.searchsorted(e, T, side="right")) - 1
        g = (T - e[i]) / (e[i + 1] - e[i])
        return np.sqrt((at[:, i]**2 * e[i] * (1 - g) + at[:, i + 1]**2 * e[i + 1] * g) / T)

    def option(self, X, i: int, sigma=None, parts=False):
        p, T, n = self.positions[i], self.maturity[i], self.eq.index(self.positions[i]["underlying"])
        rT = (X[:, :len(self.ot)] * self.ot) @ self.legs[i]
        S, q = X[:, self.i_eq + n], self.market["equity"][n]["div_yield"]
        F = S * np.exp(rT - q * T)
        k = np.log(p["strike"] / F)
        sg = self.sigma(X, n, T, k) if sigma is None else sigma
        sd = sg * np.sqrt(T)
        d1, w = -k / sd + sd / 2, 1.0 if p["cp"] in ("C", "call", "CALL") else -1.0
        v = p["quantity"] * w * np.exp(-rT) * (F * ndtr(w * d1) - p["strike"] * ndtr(w * (d1 - sd)))
        return (v, dict(S=S, q=q, T=T, rT=rT, sigma=sg, sd=sd, d1=d1, w=w)) if parts else v

    def pv(self, X, which=None, basis_add_bp: float = 0.0) -> np.ndarray:
        """PV of the positions in `which` (default all) at every row of X: (states, positions)."""
        X = np.atleast_2d(np.asarray(X, float))
        which = range(len(self.positions)) if which is None else which
        ell = X[:, :len(self.ot)] * self.ot
        out, haz = np.empty((len(X), len(which))), {}
        for col, i in enumerate(which):
            p, leg = self.positions[i], self.legs[i]
            if p["type"] == "IRS":
                U, W = leg
                P = np.exp(-ell @ W.T)
                A = P[:, 0] if U[0] > 0 else p["float_accrued"]
                out[:, col] = p["notional"] * (A - P[:, -1] - p["fixed_rate"] / p["freq"] * P[:, 1:].sum(1))
            elif p["type"] == "EQOPT":
                out[:, col] = self.option(X, i)
            elif leg is None:  # issuer already in default: recovery claim
                out[:, col] = p["notional"] * p["recovery"]
            else:
                key = (leg.rating, leg.mult)
                if key not in haz:
                    haz[key] = self.hazard_knots(X, *key)
                out[:, col] = leg.pv(ell, haz[key], basis_add_bp * 1e-4)
        return out

    def pv_by_rating(self, x) -> np.ndarray:
        """(positions, 7) values if the issuer carried each rating today. NaN where not applicable."""
        X = np.atleast_2d(x)
        ell = X[:, :len(self.ot)] * self.ot
        out = np.full((len(self.positions), len(RATINGS)), np.nan)
        for i, leg in enumerate(self.legs):
            if isinstance(leg, _Credit):
                for j, r in enumerate(RATINGS):
                    out[i, j] = leg.pv(ell, self.hazard_knots(X, r, leg.mult), 0.0)[0]
        return out


# ---------------------------------------------------------------- the route with no closed form
def quadrature_pv(book: Book, i: int, x: np.ndarray, basis_add_bp: float = 0.0, nodes: int = 24) -> float:
    """Bond or CDS by Gauss-Legendre in calendar time, straight from the definition of the price.

    The integrand is only piecewise smooth, so the interval is cut at the curve knots and coupon
    dates; inside a piece it is analytic and 24 nodes are far more than enough.
    """
    p, iss = book.positions[i], book.issuers[book.positions[i]["issuer"]]
    if iss["rating"] == "D":
        return p["notional"] * p["recovery"]
    cds = p["type"] == "CDS"
    a = book.i_cr + RATINGS.index(iss["rating"]) * len(book.ct)
    zT = np.concatenate([[0.0], x[:len(book.ot)] * book.ot])
    sT = np.concatenate([[0.0], x[a:a + len(book.ct)] * book.ct]) * iss["spread_mult"] / (1 - book.rq)
    ok, ck = np.concatenate([[0.0], book.ot]), np.concatenate([[0.0], book.ct])
    b = 0.0 if cds else (p["basis_bp"] + basis_add_bp) * 1e-4

    def ell(t):
        return np.where(t > ok[-1], zT[-1] / ok[-1] * t, np.interp(t, ok, zT)) + b * t

    def cumhaz(t):
        return np.where(t > ck[-1], sT[-1] / ck[-1] * t, np.interp(t, ck, sT))

    def hazard(t):  # slope of cumhaz, by finding the piece that holds t
        j = np.minimum(np.searchsorted(ck, t, side="right"), len(ck) - 1)
        return np.where(t > ck[-1], sT[-1] / ck[-1], (sT[j] - sT[j - 1]) / (ck[j] - ck[j - 1]))

    freq = 4 if cds else p["freq"]
    U = np.array([(d - book.asof).days / 365 for d in schedule(date.fromisoformat(p["maturity"]), freq, book.asof)])
    pay = U[1:]
    cuts = np.unique(np.concatenate([[0.0], pay, ok[ok < U[-1]], ck[ck < U[-1]]]))
    y, w = np.polynomial.legendre.leggauss(nodes)
    mid, half = (cuts[1:] + cuts[:-1]) / 2, np.diff(cuts) / 2
    t = (mid[:, None] + half[:, None] * y).ravel()
    w = (half[:, None] * w).ravel()
    dens = np.exp(-ell(t) - cumhaz(t)) * hazard(t)
    df = np.exp(-ell(pay) - cumhaz(pay))
    if not cds:
        return p["notional"] * (p["coupon"] / freq * df.sum() + df[-1] + p["recovery"] * (w @ dens))
    since = t - U[np.searchsorted(U, t, side="right") - 1]
    return p["notional"] * ((1 - p["recovery"]) * (w @ dens)
                            - p["coupon"] * ACCRUAL * (np.diff(U) @ df + w @ (since * dens)))
