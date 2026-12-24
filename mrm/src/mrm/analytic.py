"""Credit challenger with a different method: the loss distribution by Fourier inversion.

The reference model simulates losses and reads a quantile off the sorted sample. This module never
draws a loss. It uses three facts:

1. Given the sector factors psi, issuers are independent, so the characteristic function of the
   portfolio loss is a product of small, explicit one-issuer functions.
2. Issuers of one sector see the same scalar psi_g. The product over a sector is therefore a
   function of one number and can be tabulated once, however many factor scenarios follow.
3. Quarters are independent in the IRC, so four steps are just the fourth power.

What remains is a six-dimensional Gaussian average, done with scrambled Sobol points and a factor
shift, and one inverse FFT. The error comes from a smooth average instead of a rare event, so the
99.9% quantile is accurate to a few hundredths of a percent, and any number of degrees of freedom
costs the same. Degrees of freedom enter as one more outer average over the chi-square mixer.

Losses live on a lattice of width h. An off-lattice loss is split between its two neighbours so
that its mean is exact; the distribution is then exact on the lattice and has no Gibbs ringing.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import os

import numpy as np
from scipy.sparse import csr_array
from scipy.special import ndtr, ndtri
from scipy.stats import chi2, qmc
from scipy.stats import t as student

from .credit import CreditModel

PSI_STEP, PSI_MAX = 0.1, 9.0
XI_NODES = 400


@dataclass
class Lattice:
    h: float = 100e3
    n: int = 4096
    offset: float = 60e6  # largest gain that is represented


def _pmf(loss, weight, lat: Lattice) -> np.ndarray:
    """(rows, n) lattice weights; loss and weight are (rows, atoms). Indices wrap, which is the DFT's own rule."""
    r = np.arange(len(loss))[:, None]
    x = loss / lat.h
    lo = np.floor(x).astype(int)
    f = x - lo
    base = r * lat.n
    out = np.bincount((base + lo % lat.n).ravel(), (weight * (1 - f)).ravel(), minlength=len(loss) * lat.n)
    out += np.bincount((base + (lo + 1) % lat.n).ravel(), (weight * f).ravel(), minlength=len(loss) * lat.n)
    return out.reshape(len(loss), lat.n)


def _cubic(psi, points):
    """Sparse (scenarios, grid) matrix of 4-point Lagrange weights on the psi grid."""
    x = (np.clip(psi, -PSI_MAX + 2 * PSI_STEP, PSI_MAX - 2 * PSI_STEP) + PSI_MAX) / PSI_STEP
    j = np.floor(x).astype(int)
    f = x - j
    w = np.stack([-f * (f - 1) * (f - 2) / 6, (f + 1) * (f - 1) * (f - 2) / 2,
                  -(f + 1) * f * (f - 2) / 2, (f + 1) * f * (f - 1) / 6], 1)
    cols = j[:, None] + np.arange(-1, 3)
    return csr_array((w.ravel(), cols.ravel(), np.arange(0, 4 * len(x) + 1, 4)), shape=(len(x), points))


def _mixer(df, nodes):
    """Nodes sqrt(W/df) and probabilities, W chi-square: trapezoid in ln W, where the density is analytic."""
    if df is None:
        return np.ones(1), np.ones(1)
    s = np.linspace(np.log(chi2.ppf(1e-10, df)), np.log(chi2.isf(1e-13, df)), nodes)
    w = np.exp(s)
    p = chi2.pdf(w, df) * w
    return np.sqrt(w / df), p / p.sum()


def _slice(args):
    """Characteristic function on frequencies a..b, averaged over factor scenarios, per scramble."""
    m, df, lat, a, b, psi, weight, scr, nodes, want = args
    grid = np.arange(-PSI_MAX, PSI_MAX + PSI_STEP / 2, PSI_STEP)
    G, I, nf = len(grid), len(m.ids), b - a
    xi = ndtri((np.arange(XI_NODES) + 0.5) / XI_NODES)
    ft = lambda pmf: np.fft.rfft(pmf, axis=1)[:, a:b]
    mig, dflt, mig1, dflt1 = [], [], [], []
    for i in range(I):
        g = np.sqrt(m.rho_r) * grid[:, None] + np.sqrt(1 - m.rho_r) * xi
        L = np.full(g.shape, m.rec_const[i], float)
        for rb, cf in zip(m.rec_mean[i], m.rec_coef[i]):
            L += cf * ndtr(ndtri(rb) * np.sqrt(1 + m.sigma_r**2) + m.sigma_r * g)
        one = np.full(L.shape, 1 / XI_NODES)
        k = m.loss[i, 1:][:, None]
        dflt.append(ft(_pmf(L, one, lat)))
        mig.append(ft(_pmf(k, np.ones_like(k), lat)))
        if want:
            dflt1.append(ft(_pmf(L, one * L, lat)))
            mig1.append(ft(_pmf(k, k, lat)))
    thr = ndtri(m.cum) if df is None else student.ppf(m.cum, df)
    n_scr, per = scr.max() + 1, len(psi) // (scr.max() + 1)
    phi, deriv = np.zeros((n_scr, nf), complex), np.zeros((I, nf), complex)
    sectors = [s for s in range(psi.shape[1]) if (m.sector == s).any()]
    # one scramble at a time, in pieces, so memory does not grow with the number of scenarios
    pieces = [(q, slice(a0, min(a0 + 2048, (q + 1) * per))) for q in range(n_scr) for a0 in range(q * per, (q + 1) * per, 2048)]
    interp = [{s: _cubic(psi[k, s], G) for s in sectors} for _, k in pieces]
    for scale, prob in zip(*_mixer(df, nodes)):
        c = ndtr((thr[:, None, :] * scale - np.sqrt(m.rho)[:, None, None] * grid[:, None])
                 / np.sqrt(1 - m.rho)[:, None, None])
        c = np.concatenate([c, np.ones((I, G, 1))], 2)
        p = np.diff(c, axis=2, prepend=0.0)
        one = [p[i, :, 1:] @ mig[i] + p[i, :, :1] * dflt[i] for i in range(I)]
        members = {s: np.flatnonzero(m.sector == s) for s in sectors}
        table = {s: np.prod([one[i] for i in members[s]], axis=0) for s in sectors}
        if want:
            swapped = {i: (p[i, :, 1:] @ mig1[i] + p[i, :, :1] * dflt1[i])
                       * np.prod([one[r] for r in members[s] if r != i] or [np.ones((G, nf))], axis=0)
                       for s in sectors for i in members[s]}
        for (q, k), at in zip(pieces, interp):
            vals = {s: at[s] @ table[s] for s in sectors}
            phi[q] += prob * (weight[k] @ np.prod(list(vals.values()), axis=0)) / per
            if want:
                for s in sectors:
                    others = np.prod([vals[r] for r in sectors if r != s] or [np.ones_like(vals[s])], axis=0)
                    # move the interpolation matrix to the left: one small product per issuer
                    back = at[s].T @ (weight[k][:, None] * others)
                    for i in members[s]:
                        deriv[i] += prob * (back * swapped[i]).sum(0) / len(psi)
    return phi, deriv


@dataclass
class Tail:
    q: float           # 99.9% loss
    es: float
    q_se: float        # spread across independent scrambles, divided by sqrt(count)
    mean: float
    grid: np.ndarray   # lattice losses, increasing
    pmf: np.ndarray
    share: np.ndarray | None = None       # issuer contributions to ES, summing to ES
    var_share: np.ndarray | None = None   # E[L_i | L within 1% of q], scaled to sum to q


def _quantile(grid, pmf, tau):
    """P(L > x) by linear interpolation of the lattice tail between half-points, and ES at that level."""
    tail = np.cumsum(pmf[::-1])[::-1]             # P(L >= grid_k) = P(L > grid_k - h/2)
    k = np.flatnonzero(tail > tau)[-1]
    h = grid[1] - grid[0]
    f = (tail[k] - tau) / (tail[k] - tail[k + 1])
    q = grid[k] - h / 2 + f * h
    # mass of cell k above q sits at the middle of the remaining part of the cell
    es = ((grid[k + 1:] * pmf[k + 1:]).sum() + (1 - f) * pmf[k] * (q + grid[k] + h / 2) / 2) / tau
    return q, es, k, f


def loss_distribution(m: CreditModel, df=None, *, tau=0.001, log2_points=13, scrambles=8, nodes=40, lat=Lattice(),
                      shift=1.5, contributions=False, workers=None, seed=7, pool=None) -> Tail:
    """df=None is the Gaussian copula. `shift` moves half the scenarios towards bad years."""
    F, per = m.factors, 2**log2_points // scrambles
    u = np.concatenate([qmc.Sobol(F, seed=seed + s).random(per) for s in range(scrambles)])
    scr = np.repeat(np.arange(scrambles), per)
    z = ndtri(np.clip(u, 1e-15, 1 - 1e-15))
    # shift direction: every sector down together, which is where losses come from
    mu = -shift * m.chol.T @ np.ones(F) / np.linalg.norm(m.chol.T @ np.ones(F))
    # second half of each scramble. Not every other point: in a Sobol sequence the parity of the
    # index fixes which half of the unit interval a coordinate is in, so that would bias the average
    moved = np.arange(len(z)) % per >= per // 2
    z[moved] += mu
    weight = 1 / (0.5 + 0.5 * np.exp(z @ mu - 0.5 * mu @ mu))
    psi = z @ m.chol.T
    nf, W = lat.n // 2 + 1, workers or os.cpu_count()
    cuts = np.linspace(0, nf, 2 * W + 1).astype(int)
    jobs = [(m, df, lat, a, b, psi, weight, scr, nodes, contributions) for a, b in zip(cuts, cuts[1:])]
    if pool is None:
        with ProcessPoolExecutor(W) as ex:
            parts = list(ex.map(_slice, jobs))
    else:
        parts = list(pool.map(_slice, jobs))
    phi = np.concatenate([p[0] for p in parts], 1)
    phi /= phi[:, :1].real            # weights average to 1 only up to sampling error
    shiftn = int(round(lat.offset / lat.h))
    grid = (np.arange(lat.n) - shiftn) * lat.h
    to_pmf = lambda f: np.roll(np.fft.irfft(f, lat.n), shiftn)
    qs = [_quantile(grid, to_pmf(p**m.steps), tau)[0] for p in phi]
    mean_phi = phi.mean(0)
    pmf = to_pmf(mean_phi**m.steps)
    q, es, k, f = _quantile(grid, pmf, tau)
    share = var_share = None
    if contributions:
        d = np.concatenate([p[1] for p in parts], 1)
        share, var_share = np.empty(len(m.ids)), np.empty(len(m.ids))
        near = np.abs(grid - q) <= 0.01 * q
        for i in range(len(m.ids)):
            e = to_pmf(m.steps * d[i] * mean_phi**(m.steps - 1))
            share[i] = e[k + 1:].sum() + (1 - f) * e[k]
            var_share[i] = e[near].sum()
        share *= es / share.sum()
        var_share *= q / var_share.sum()
    return Tail(q, es, float(np.std(qs, ddof=1) / np.sqrt(scrambles)), float(grid @ pmf), grid, pmf, share, var_share)


def without(m: CreditModel, names) -> CreditModel:
    """The same model with some issuers taken out."""
    k = [i for i, n in enumerate(m.ids) if n not in set(names)]
    pick = lambda v: v[k] if isinstance(v, np.ndarray) else [v[i] for i in k]
    return CreditModel(pick(m.ids), pick(m.sector), pick(m.rho), pick(m.cum), m.chol, pick(m.loss), pick(m.rec_const),
                       pick(m.rec_coef), pick(m.rec_mean), m.steps, m.sigma_r, m.rho_r, m.name)
