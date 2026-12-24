"""Credit migration and default by simulation: SPEC section 5, second implementation.

Path-by-path replication on the contract's random numbers. It answers "does the reference code do
what the specification says?" and nothing more, because it shares the specification's method. The
question "is the method itself right?" belongs to `analytic.py`, which uses no random paths of losses.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from datetime import date
import os

import numpy as np
from scipy.special import ndtr, ndtri

from .contract import RATINGS, STATES, Data
from .philox import uniforms
from .reprice import ACCRUAL, Book, schedule

BLOCK = 4096
PLAIN = 512  # paths per block that are never tilted: 4096 * 0.125


def t4_inv(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    r = np.sqrt(4 * p * (1 - p))
    with np.errstate(divide="ignore"):  # p = 0 or 1 is a legitimate -inf or +inf threshold
        q = 2 * np.sqrt(np.maximum(np.cos(np.arccos(np.minimum(r, 1)) / 3) / r - 1, 0))
    return np.sign(p - 0.5) * q


@dataclass
class CreditModel:
    """All inputs of one simulation, by issuer. Loss arrays run over states 0 = D, 1 = CCC .. 7 = AAA."""
    ids: list[str]
    sector: np.ndarray
    rho: np.ndarray
    cum: np.ndarray            # (issuers, 7) P(end in state k or worse), k = 0..6
    chol: np.ndarray           # Cholesky factor of the sector correlation
    loss: np.ndarray           # (issuers, 8), default at the mean recovery
    rec_const: list            # per issuer: loss in default = const + sum(coef * R)
    rec_coef: list
    rec_mean: list             # per issuer: distinct mean recoveries, matching rec_coef
    steps: int
    sigma_r: float
    rho_r: float
    name: str = ""
    factors: int = field(init=False)

    def __post_init__(self):
        self.factors = len(self.chol)

    @property
    def dims(self) -> int:
        return self.factors + 2 * len(self.ids)


def build(data: Data, book: Book, measure: str, stress: dict | None = None) -> CreditModel:
    c = data.config["credit"]
    m, tr = c[measure.lower()], data.market["transition"]
    P = np.array((stress["copula"] if stress else tr)[m["matrix"]])
    omega, mR = np.array(data.market["sector_corr"], float), 1.0
    if stress:
        lam, mR = stress["copula"]["corr_lambda"], stress["copula"]["recovery_mult"]
        omega = (1 - lam) * omega + lam
    values = book.pv_by_rating(data.x0)
    ids, sector, rho, cum, loss, consts, coefs, means = [], [], [], [], [], [], [], []
    for iss in data.portfolio["issuers"]:
        held = [i for i, p in enumerate(book.positions)
                if p.get("issuer") == iss["id"] and p["book"] in m["books"]]
        if iss["rating"] == "D" or not held:
            continue
        r = RATINGS.index(iss["rating"])
        mig = np.zeros(7)
        const, coef = 0.0, {}
        for i in held:
            p, N = book.positions[i], book.positions[i]["notional"]
            mig += values[i, r] - values[i]
            if p["type"] == "BOND":
                const, k = const + values[i, r], -N
            else:  # protection pays N(1 - R) less the coupon accrued since the last payment date
                u0 = schedule(date.fromisoformat(p["maturity"]), 4, book.asof)[0]
                accrued = p["coupon"] * ACCRUAL * (book.asof - u0).days / 365
                const, k = const + values[i, r] - N * (1 - accrued), N
            rb = p["recovery"] * mR
            coef[rb] = coef.get(rb, 0.0) + k
        rb, cf = np.array(list(coef)), np.array(list(coef.values()))
        ids.append(iss["id"])
        sector.append(data.market["sectors"].index(iss["sector"]))
        rho.append(iss["rho"] + (stress["copula"]["rho_kappa"] * (1 - iss["rho"]) if stress else 0.0))
        # the matrices are stored to 12 decimals, so a cumulative sum can pass 1 by an ulp and
        # the normal quantile of that is NaN
        cum.append(np.minimum(np.cumsum(P[STATES.index(iss["rating"])][::-1])[:7], 1.0))
        loss.append(np.concatenate([[const + cf @ rb], mig[::-1]]))
        consts.append(const); coefs.append(cf); means.append(rb)
    return CreditModel(ids, np.array(sector), np.array(rho), np.array(cum), np.linalg.cholesky(omega),
                       np.array(loss), consts, coefs, means, m["steps"], c["sigma_r"], c["rho_r"], measure)


# ---------------------------------------------------------------- exponential tilt
def solve_theta(p: np.ndarray, l: np.ndarray, x: float, tol=1e-12):
    """Root of Psi'(theta) = x per path. p: (paths, steps, issuers, 8), l: (issuers, 8).

    Returns theta, Psi and the tilted probabilities. Bracketed Newton; every third step is a
    bisection, because Newton alone can cycle on this function: Psi' is a sum of logistic steps,
    flat between them. exp(theta * l) does not depend on the step, so it is formed once per issuer.
    """
    n = len(p)
    lm = l.max(1)  # shift exponents so nothing overflows; undone in Psi

    def growth(th):
        return np.exp(th[:, None, None] * (l - lm[:, None]))

    def evaluate(idx, th):
        e, pi = growth(th), p[idx]
        s = np.einsum("nsik,nik->nsi", pi, e)
        m1 = np.einsum("nsik,nik->nsi", pi, e * l) / s
        m2 = np.einsum("nsik,nik->nsi", pi, e * l * l) / s
        return m1.sum((1, 2)), (m2 - m1**2).sum((1, 2))
    theta, cap = np.zeros(n), 500 / x
    idx = np.flatnonzero(np.einsum("nsik,ik->n", p, l) < x)
    if len(idx):
        top = evaluate(idx, np.full(len(idx), cap))[0]
        theta[idx[top < x]] = cap
        idx = idx[top >= x]
    lo, hi = np.zeros(len(idx)), np.full(len(idx), cap)
    th = np.minimum(1.0 / x, cap / 2) * np.ones(len(idx))
    for it in range(400):
        if not len(idx):
            break
        d1, d2 = evaluate(idx, th)
        done = np.abs(d1 / x - 1) <= tol
        # the bracket can collapse to one ulp before the relative tolerance is met
        done |= hi - lo <= 4e-16 * hi
        theta[idx[done]] = th[done]
        k = ~done
        idx, lo, hi, th, d1, d2 = idx[k], lo[k], hi[k], th[k], d1[k], d2[k]
        lo, hi = np.where(d1 < x, th, lo), np.where(d1 < x, hi, th)
        with np.errstate(divide="ignore", invalid="ignore"):
            nt = th - (d1 - x) / d2
        bad = ~((nt > lo) & (nt < hi)) | (it % 3 == 2)
        th = np.where(bad, (lo + hi) / 2, nt)
    else:
        raise ArithmeticError("theta solver did not converge")
    q = p * growth(theta)[:, None]
    s = q.sum(3)
    psi = np.log(s).sum((1, 2)) + theta * lm.sum() * p.shape[1]
    return theta, psi, q / s[..., None]


# ---------------------------------------------------------------- simulation
@dataclass
class Sample:
    loss: np.ndarray
    weight: np.ndarray
    z: np.ndarray | None = None        # factors, averaged over steps
    by_issuer: np.ndarray | None = None


def simulate(m: CreditModel, seed: int, stream: int, first: int, n: int, *, replication=0, copula="gaussian",
             tilt: tuple | None = None, keep_issuers=False, keep_z=False, twist=True) -> Sample:
    """Paths first .. first+n-1. tilt = (x, mu) turns importance sampling on.

    twist=False keeps only the factor shift: the variant the specification says does not work.
    """
    paths, I, F = np.arange(first, first + n), len(m.ids), m.factors
    t4 = copula == "student_t4"
    if t4 and tilt:
        raise ValueError("importance sampling is defined for the Gaussian copula only")
    theta_k = t4_inv(m.cum) if t4 else ndtri(m.cum)
    a, b = np.sqrt(m.rho), np.sqrt(1 - m.rho)
    plain = paths % BLOCK < PLAIN
    Z, U, XI, C = [], [], [], []
    for s in range(m.steps):
        u = uniforms(seed, stream, paths, s, m.dims + 2 * t4, replication)
        z = ndtri(u[:, :F])
        if tilt:
            z = z + np.where(plain[:, None], 0.0, tilt[1])
        psi = (z @ m.chol.T)[:, m.sector]
        thr = theta_k
        if t4:
            w = -2 * np.log(u[:, -2] * u[:, -1])
            thr = theta_k * np.sqrt(w / 4)[:, None, None]
        Z.append(z); U.append(u[:, F:F + 2 * I:2]); XI.append((u[:, F + 1:F + 2 * I:2], psi))
        C.append(ndtr((thr - a[:, None] * psi[..., None]) / b[:, None]))
    weight = np.ones(n)
    if tilt:
        x, mu = tilt
        mu = np.asarray(mu)
        lam = sum(z @ mu for z in Z) - 0.5 * m.steps * mu @ mu
        if twist:
            full = [np.concatenate([c, np.ones_like(c[..., :1])], 2) for c in C]
            p = np.stack([np.diff(c, axis=2, prepend=0.0) for c in full], 1)
            th, big_psi, q = solve_theta(np.maximum(p, 0.0), m.loss, x)
            C = [np.where(plain[:, None, None], c, np.cumsum(q[:, s], 2)[..., :7]) for s, c in enumerate(C)]
    total, tilted_sum = np.zeros((n, I)), np.zeros(n)
    rows = np.arange(I)
    for s in range(m.steps):
        state = (U[s][..., None] > C[s]).sum(2)
        lm = m.loss[rows, state]
        tilted_sum += lm.sum(1)
        i_path, i_iss = np.nonzero(state == 0)
        if len(i_path):  # recoveries are needed only where someone defaulted
            u_xi, psi = XI[s]
            g = np.sqrt(m.rho_r) * psi[i_path, i_iss] + np.sqrt(1 - m.rho_r) * ndtri(u_xi[i_path, i_iss])
            for i in np.unique(i_iss):
                k = i_iss == i
                R = ndtr(ndtri(m.rec_mean[i]) * np.sqrt(1 + m.sigma_r**2) + m.sigma_r * g[k][:, None])
                lm[i_path[k], i] = m.rec_const[i] + R @ m.rec_coef[i]
        total += lm
    if tilt:
        if twist:
            lam = lam + th * tilted_sum - big_psi
        d = PLAIN / BLOCK
        weight = 1 / (d + (1 - d) * np.exp(lam))
    return Sample(total.sum(1), weight, sum(Z) / m.steps if keep_z else None, total if keep_issuers else None)


def _job(args):
    m, kw = args
    return simulate(m, **kw)


def run(m: CreditModel, seed, stream, n, pool=None, first=0, chunk=2048, **kw) -> Sample:
    """Paths first..first+n-1 in chunks. Neither chunk size nor pool changes more than a last digit."""
    jobs = [(m, dict(seed=seed, stream=stream, first=f, n=min(chunk, first + n - f), **kw))
            for f in range(first, first + n, chunk)]
    parts = list(pool.map(_job, jobs) if pool else map(_job, jobs))
    cat = lambda k: None if getattr(parts[0], k) is None else np.concatenate([getattr(p, k) for p in parts])
    return Sample(*(cat(k) for k in ("loss", "weight", "z", "by_issuer")))


def make_pool(workers=None):
    return ProcessPoolExecutor(workers or os.cpu_count())


# ---------------------------------------------------------------- estimators
def tail_quantile(loss, weight, tau) -> float:
    o = np.argsort(-loss, kind="stable")
    c = np.cumsum(weight[o]) / len(loss)
    return float(loss[o][np.searchsorted(c, tau, side="right")])


def estimate(s: Sample, tau: float) -> dict:
    L, w, n = s.loss, s.weight, len(s.loss)
    o = np.argsort(-L, kind="stable")
    Ls, c = L[o], np.cumsum(w[o]) / n
    pick = lambda t: float(Ls[min(np.searchsorted(c, t, side="right"), n - 1)])
    q = pick(tau)
    y = w * (L > q)
    se_p = np.sqrt((np.mean(y * y) - np.mean(y)**2) / n)
    lo, hi = pick(tau + 1.96 * se_p), pick(max(tau - 1.96 * se_p, 0.0))
    wl = w * L
    return {"var": q, "se": (hi - lo) / 3.92, "ci_lo": lo, "ci_hi": hi,
            "es": q + float(np.sum(w * np.maximum(L - q, 0)) / (tau * n)),
            "mean": float(wl.mean()), "mean_se": float(np.sqrt((np.mean(wl * wl) - wl.mean()**2) / n))}


def pilot(m: CreditModel, seed, stream, n, tau, pool=None, twist=True) -> tuple[float, np.ndarray]:
    """Two stages: find the 1% region from plain paths, then the target region from tilted ones."""
    a = run(m, seed, stream, n, pool, keep_z=True)
    xa = tail_quantile(a.loss, a.weight, 0.01)
    mu = a.z[a.loss >= xa].mean(0)
    b = run(m, seed, stream, n, pool, first=n, keep_z=True, tilt=(xa, mu), twist=twist)
    x = tail_quantile(b.loss, b.weight, tau)
    k = b.loss >= x
    return x, (b.weight[k] @ b.z[k]) / b.weight[k].sum()


def contributions(s: Sample, est: dict) -> np.ndarray:
    k = s.loss >= est["var"]
    share = s.weight[k] @ s.by_issuer[k]
    return share / share.sum() * est["es"]


# ---------------------------------------------------------------- closed-form expected loss
def phi2(a, b, r, nodes=20) -> float:
    y, w = np.polynomial.legendre.leggauss(nodes)
    s = r * (y + 1) / 2
    f = np.exp(-(a * a - 2 * s * a * b + b * b) / (2 * (1 - s * s))) / (2 * np.pi * np.sqrt(1 - s * s))
    return float(ndtr(a) * ndtr(b) + r / 2 * (w @ f))


def expected_loss(m: CreditModel) -> float:
    p = np.diff(np.hstack([np.zeros((len(m.ids), 1)), m.cum, np.ones((len(m.ids), 1))]), axis=1)
    el = float((p[:, 1:] * m.loss[:, 1:]).sum())
    for i in range(len(m.ids)):
        r = -m.sigma_r * np.sqrt(m.rho_r * m.rho[i] / (1 + m.sigma_r**2))
        er = np.array([phi2(ndtri(rb), ndtri(m.cum[i, 0]), r) for rb in m.rec_mean[i]])
        el += m.rec_const[i] * m.cum[i, 0] + m.rec_coef[i] @ er
    return el * m.steps


# ---------------------------------------------------------------- granular benchmark
def benchmark_model(data: Data, book: Book, obligors: int, rho=0.2, recovery=0.4) -> CreditModel:
    """Equal BBB, BB, B obligors, one factor, constant recovery: the loss has a closed-form limit."""
    pf = {"issuers": [{"id": r, "rating": r, "sector": "FIN", "rho": rho, "spread_mult": 1.0} for r in ("BBB", "BB", "B")],
          "positions": [{"id": r, "type": "BOND", "book": "banking", "issuer": r, "notional": 1e9 / obligors,
                         "coupon": 0.05, "freq": 2, "maturity": "2031-06-30", "recovery": recovery, "basis_bp": 0.0}
                        for r in ("BBB", "BB", "B")]}
    tiny = replace_data(data, pf)
    m = build(tiny, Book(data.market, pf), "EC")
    k = np.arange(obligors) % 3
    return CreditModel([f"OBL{i}" for i in range(obligors)], np.zeros(obligors, int), m.rho[k], m.cum[k], np.eye(1),
                       m.loss[k], [m.rec_const[i] for i in k], [m.rec_coef[i] for i in k], [m.rec_mean[i] for i in k],
                       1, 0.0, 0.0, "BENCH")


def replace_data(data: Data, portfolio: dict) -> Data:
    out = object.__new__(Data)
    out.__dict__.update(data.__dict__, portfolio=portfolio)
    return out


def benchmark_limit(m: CreditModel, tau=0.001) -> float:
    psi = ndtri(tau)
    c = ndtr((ndtri(m.cum) - np.sqrt(m.rho)[:, None] * psi) / np.sqrt(1 - m.rho)[:, None])
    p = np.diff(np.hstack([np.zeros((len(c), 1)), c, np.ones((len(c), 1))]), axis=1)
    return float((p * m.loss).sum())
