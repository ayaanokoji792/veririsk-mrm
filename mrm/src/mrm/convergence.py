"""Numerical convergence of the 99.9% loss: naive Monte Carlo against importance sampling.

The error is measured, not assumed: 48 independent replications give a real spread, and the
standard error that each run reports about itself is checked against that spread.
"""
from __future__ import annotations

import numpy as np

from .credit import CreditModel, Sample, _job, estimate


def _one(args):
    m, kw, sizes, tau = args
    s = _job((m, kw))
    return [estimate(Sample(s.loss[:n], s.weight[:n]), tau) for n in sizes]


def replications(m: CreditModel, seed: int, stream: int, sizes, reps: int, tau: float, pool, tilt=None, **kw):
    """{(n, r): estimate}. Smaller runs are the first paths of the largest, as the contract says."""
    jobs = [(m, dict(seed=seed, stream=stream, first=0, n=max(sizes), replication=r, tilt=tilt, **kw), sizes, tau)
            for r in range(1, reps + 1)]
    return {(n, r + 1): e for r, es in enumerate(pool.map(_one, jobs)) for n, e in zip(sizes, es)}


def summary(naive: dict, is_: dict, sizes) -> dict:
    """naive, is_: {n: (values, reported SEs)} across replications."""
    out = {"n": list(map(int, sizes))}
    sd = {}
    for name, d in (("naive", naive), ("is", is_)):
        sd[name] = np.array([np.std(d[n][0], ddof=1) for n in sizes])
        out[name] = {"realised_sd": sd[name].tolist(), "mean_reported_se": [float(np.mean(d[n][1])) for n in sizes],
                     "mean": [float(np.mean(d[n][0])) for n in sizes],
                     "slope": float(np.polyfit(np.log(sizes), np.log(sd[name]), 1)[0])}
        out[name]["reported_over_realised"] = (np.array(out[name]["mean_reported_se"]) / sd[name]).tolist()
    out["variance_reduction"] = ((sd["naive"] / sd["is"])**2).tolist()
    out["variance_reduction_mean"] = float(np.mean((sd["naive"] / sd["is"])**2))
    return out


def variance_ratio_interval(ratio: float, reps: int, level=0.95) -> tuple[float, float]:
    """F interval for one variance ratio: 48 replications pin a ratio down only to within a factor."""
    from scipy.stats import f
    q = f.ppf((1 + level) / 2, reps - 1, reps - 1)
    return ratio / q, ratio * q


def group(rows, measure, method) -> dict:
    out = {}
    for r in rows:
        if r["measure"] == measure and r["method"] == method:
            v = out.setdefault(int(r["n"]), ([], []))
            v[0].append(float(r["var_9990"]))
            v[1].append(float(r["se"]))
    return out
