"""The challenger run: rebuild every number, compare it with a reference folder, measure what the
reference does not contain, and write the tables that the figures are drawn from.

Stages can be run alone (`--only market credit`), because the credit ones take minutes.
"""
from __future__ import annotations

from pathlib import Path
import time

import numpy as np

from . import analytic, backtests, compare, credit, market, scenarios
from . import convergence as cv
from .contract import CLASSES, Data, column, dump_json, load_json, read_csv, write_csv
from .corr_stress import class_corr_table
from .reprice import Book, quadrature_pv

STAGES = ["pricing", "market", "backtest", "explain", "credit", "copula", "concentration", "convergence", "stress"]
DFS = [3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 100]
FINE = dict(log2_points=16, scrambles=16)


class Challenge:
    def __init__(self, data_dir, run, contract, out):
        self.data, self.run, self.out = Data(data_dir), Path(run), Path(out)
        self.book = Book(self.data.market, self.data.portfolio)
        self.tol = load_json(Path(contract) / "tolerances.json")["files"]
        self.dates, self.H = self.data.history()
        self.seed, self.window = self.data.config["seed"], self.data.config["market_risk"]["window"]
        self.tau = 1 - self.data.config["credit"]["alpha_bp"] / 10000
        self.checks: list[dict] = []
        self._models: dict = {}

    # ---- bookkeeping
    def ref(self, name):
        return read_csv(self.run / name)

    def replicate(self, name: str, header: list[str], rows, method: str):
        """Write my version of a contract file, then hold it to the contract's own tolerances."""
        rebuilt = self.out / "rebuilt" / name
        write_csv(rebuilt, header, rows)
        t = self.tol[name]
        r = compare.compare_file(self.run / name, rebuilt, t["keys"], t["abs"], t["rel"])
        self.checks.append({"file": name, "method": method, "rows": r["rows"], "cells": r["cells"], "mismatches": len(r["failed"]),
                            "first_mismatches": r["failed"][:5], "worst_abs": r["worst_abs"],
                            "share_of_tolerance": r["used"], "status": "PASS" if not r["failed"] else "FAIL"})

    def table(self, name, header, rows):
        write_csv(self.out / name, header, rows)

    def model(self, measure, stress=None):
        key = (measure, stress["id"] if stress else None)
        if key not in self._models:
            self._models[key] = credit.build(self.data, self.book, measure, stress)
        return self._models[key]

    # ---- stages
    def pricing(self):
        d, b = self.data, self.book
        pv = b.pv(d.x0)[0]
        g = market.position_greeks(d, b)
        dv, cs = market.parallel_dv(d, b, "ir"), market.parallel_dv(d, b, "cr")
        g["a_dv01"], g["a_cs01"] = dv, cs
        opt = np.array([p["type"] == "EQOPT" for p in b.positions])
        h = d.config["greeks"]["rate_abs"]
        for i in np.flatnonzero(opt):  # b_ convention: the option's own vol stays put when the forward moves
            e = np.zeros(len(d.x0)); e[d.slices["ir"]] = h
            s = b.option(d.x0[None], i, parts=True)[1]["sigma"]
            v = b.option(np.vstack([d.x0 + e, d.x0 - e]), i, sigma=s)
            g["b_dv01"] = g["b_dv01"].copy()
            g["b_dv01"][i] = (v[0] - v[1]) / (2 * h) * 1e-4
        cols = [f"{p}_{k}" for p in "abr" for k in ("delta", "gamma", "vega", "dv01", "cs01")]
        self.replicate("positions.csv", ["id", "type", "book", "pv", *cols],
                       [[p["id"], p["type"], p["book"], pv[i], *(g[c][i] for c in cols)] for i, p in enumerate(b.positions)],
                       "vectorised repricing; analytic DV01 and CS01 replaced by Richardson extrapolation")
        B = market.bucket_sens(d, b, d.x0, range(len(b.positions)))
        self.replicate("buckets.csv", ["id", "factor", "sens"],
                       [[b.ids[i], d.names[j], B[i, j]] for i, j in zip(*np.nonzero(np.abs(B) >= 1e-6))], "central differences")
        L = market.ladder(d, b)
        self.replicate("ladder.csv", ["book", "grid", "x", "y", "pnl"], [[k[0], k[1], float(k[2]), float(k[3]), v] for k, v in L.items()],
                       "full revaluation")
        rows, ref = [], {r["id"]: float(r["pv"]) for r in self.ref("positions.csv")}
        states = [("base", d.x0, 0.0)] + [(s["id"], market.stressed_state(d, s), s["market"]["bond_basis_add_bp"]) for s in d.stress["scenarios"]]
        for name, x, basis in states:
            v = b.pv(x, basis_add_bp=basis)[0]
            for i, p in enumerate(b.positions):
                if p["type"] in ("BOND", "CDS"):
                    q = quadrature_pv(b, i, x, basis)
                    against = ref[p["id"]] if name == "base" else v[i]
                    rows.append([name, p["id"], p["type"], against, q, abs(q - against) / abs(p["notional"])])
        self.table("pricing_quadrature.csv", ["state", "id", "type", "reference_pv", "quadrature_pv", "abs_error_per_notional"], rows)

    def market(self):
        d, b = self.data, self.book
        risk, scen, by = [], [], {}
        for h in d.config["market_risk"]["horizons_days"]:
            s = by[h] = market.scenarios(d, b, self.dates, self.H, h, self.window)
            for bk in ("trading", "banking"):
                scen += [[bk, h, j + 1, s["from"][j], s["to"][j], *(s[bk][k][j] for k in ("total", *CLASSES))] for j in range(self.window)]
                L = -s[bk]["total"]
                for a in (9750, 9900):
                    risk.append([bk, h, "VaR", a, market.var(L, a), *market.var_interval(L, a)])
                    risk.append([bk, h, "ES", a, market.es(L, a), None, None])
        self.replicate("scenarios.csv", ["book", "horizon", "scenario", "date_from", "date_to", "pnl", *(f"pnl_{c}" for c in CLASSES)],
                       scen, "full revaluation of 500 overlapping historical shocks")
        self.replicate("market_risk.csv", ["book", "horizon", "measure", "alpha_bp", "value", "ci_lo", "ci_hi"], risk, "order statistics")
        cc = class_corr_table({h: np.column_stack([by[h]["trading"][c] for c in CLASSES]) for h in by}, d.stress)
        self.replicate("class_corr_stress.csv", ["scenario", "horizon", "var_9900", "es_9750"], cc, "Iman-Conover on rebuilt scenarios")
        self._sqrt10(by)

    def _sqrt10(self, by):
        """Why 10-day VaR is not 1-day x sqrt(10): split the gap, then ask whether 500 days can prove it."""
        d, b, n = self.data, self.book, self.window
        one = market.scenarios(d, b, self.dates, self.H, 1, n + 9)
        # the same ten daily shocks, each applied to today's book: keeps the real time aggregation, drops curvature
        roll = {bk: np.convolve(one[bk]["total"], np.ones(10), "valid") for bk in ("trading", "banking")}
        rng, rows = np.random.default_rng(20261224), []
        starts = rng.integers(0, n, size=(4000, n // 25))
        idx = ((starts[..., None] + np.arange(25)) % n).reshape(4000, -1)  # 25-day blocks, longer than the overlap
        for bk in ("trading", "banking"):
            L1, L10, LS = -by[1][bk]["total"], -by[10][bk]["total"], -roll[bk]
            for m, a, f in (("VaR", 9900, market.var), ("VaR", 9750, market.var), ("ES", 9750, market.es), ("ES", 9900, market.es)):
                v1, v10, vs = f(L1, a) * np.sqrt(10), f(L10, a), f(LS, a)
                ratio = np.array([f(L1[i], a) * np.sqrt(10) / f(L10[i], a) for i in idx])
                lo, hi = np.quantile(ratio, [0.025, 0.975])
                rows.append([bk, m, a, v10, v1, v1 / v10 - 1, vs, vs / v1 - 1, v10 / vs - 1, lo - 1, hi - 1, float(np.mean(ratio < 1))])
        self.table("sqrt10_comparison.csv",
                   ["book", "measure", "alpha_bp", "overlapping_10d", "one_day_sqrt10", "sqrt10_over_10d_minus_1", "sum_of_ten_1d",
                    "aggregation_effect", "curvature_effect", "boot_lo", "boot_hi", "boot_share_sqrt10_lower"], rows)

    def backtest(self):
        d, rows, rep = self.data, [], {}
        for w in ("main", "null"):
            r = market.backtest(d, w)
            rows += [[w, *t] for t in zip(r["date"], r["next_date"], r["var_9900"], r["var_9750"], r["es_9750"], r["pnl"])]
            rep[w] = backtests.full_report(r, d.config["backtest"], self.seed)
            if w == "main":
                bad = {**r, "var_9900": 0.7 * r["var_9900"], "var_9750": 0.7 * r["var_9750"], "es_9750": 0.7 * r["es_9750"]}
                rep["seeded_defect_70pct"] = backtests.full_report(bad, d.config["backtest"], self.seed)
        self.replicate("backtest.csv", ["history", "date", "next_date", "var_9900", "var_9750", "es_9750", "pnl"], rows,
                       "one million book revaluations")
        size = [backtests.size_and_power(T, 0.01) for T in (250, 1000)]
        for s in size:  # the same question for conditional coverage has no closed form
            hits = np.zeros(s["days"], bool)
            backtests.cc_simulated(hits, 0.01, self.seed, 19999)
            s["size_cc_chi2"] = float((backtests._CC_NULL[(s["days"], 0.01, self.seed, 19999)] > 5.991464547107979).mean())
        dump_json(self.out / "backtests.json", {"histories": rep, "size_and_power": size})

    def explain(self):
        r = market.explain(self.data)
        c = ["pnl"] + [f"alone_{k}" for k in CLASSES] + [f"expl_{k}" for k in CLASSES] + ["cross", "residual"]
        self.replicate("explain.csv", ["book", "date", "next_date", *c],
                       [["trading", *t] for t in zip(r["date"], r["next_date"], *(r[k] for k in c))], "bucket Greeks at each day")

    def credit(self):
        c, rows, contrib, hist, pil, extra = self.data.config["credit"], [], [], [], [], []
        head = ["measure", "copula", "scenario", "method", "n", "replication", "var_9990", "se", "ci_lo", "ci_hi", "es_9990", "el",
                "capital", "mean_loss", "mean_se"]
        with credit.make_pool() as pool:
            for ms, st in (("EC", 1), ("IRC", 2)):
                def add(e, cop, sc, meth, n, el):
                    cap = e["var"] - el if ms == "EC" else max(e["var"], 0.0)
                    rows.append([ms, cop, sc, meth, n, 0, *(e[k] for k in ("var", "se", "ci_lo", "ci_hi", "es")), el, cap, e["mean"], e["mean_se"]])
                m = self.model(ms)
                el = credit.expected_loss(m)
                for cop in ("gaussian", "student_t4"):
                    s = credit.run(m, self.seed, st, c["n_naive"], pool, copula=cop)
                    e = credit.estimate(s, self.tau)
                    add(e, cop, "base", "naive", c["n_naive"], el if cop == "gaussian" else e["mean"])
                    if cop == "gaussian":
                        naive_se, edges = e["se"], np.linspace(-10e6, 120e6, 66)
                        hist += [[ms, lo, hi, int(k)] for lo, hi, k in zip(edges, edges[1:], np.histogram(s.loss, edges)[0])]
                for sc in (None, *self.data.stress["scenarios"]):
                    q = self.model(ms, sc)
                    x, mu = credit.pilot(q, self.seed, st + 2, c["n_pilot"], self.tau, pool)
                    s = credit.run(q, self.seed, st, c["n_is"], pool, tilt=(x, mu), keep_issuers=sc is None)
                    e = credit.estimate(s, self.tau)
                    add(e, "gaussian", sc["id"] if sc else "base", "is", c["n_is"], credit.expected_loss(q))
                    if sc is None:
                        pil.append([ms, x, *mu])
                        contrib += [[ms, k, v] for k, v in zip(q.ids, credit.contributions(s, e))]
                        # the variant the specification rejects: factor shift without the tilt
                        xs, ms_ = credit.pilot(q, self.seed, st + 2, c["n_pilot"], self.tau, pool, twist=False)
                        t = credit.estimate(credit.run(q, self.seed, st, c["n_is"], pool, tilt=(xs, ms_), twist=False), self.tau)
                        gain = lambda se: (naive_se / se)**2 * c["n_naive"] / c["n_is"]
                        extra.append([ms, gain(t["se"]), gain(e["se"])])
            self.replicate("credit.csv", head, rows, "path-by-path replication on the contract's random numbers")
            self.replicate("pilot.csv", ["measure", "x", *(f"mu_{i}" for i in range(1, 7))], pil, "same")
            self.replicate("credit_contrib.csv", ["measure", "issuer", "es_9990"], contrib, "same")
            self.replicate("credit_hist.csv", ["measure", "bin_lo", "bin_hi", "count"], hist, "same")
            self.table("importance_sampling_variants.csv", ["measure", "gain_shift_only", "gain_shift_and_tilt"], extra)
            bench = []
            for ob in (75, 300, 1200):
                m = credit.benchmark_model(self.data, self.book, ob)
                x, mu = credit.pilot(m, self.seed, 7, 16384, self.tau, pool)
                e = credit.estimate(credit.run(m, self.seed, 6, 16384, pool, chunk=512, tilt=(x, mu)), self.tau)
                lim = credit.benchmark_limit(m, self.tau)
                bench.append([ob, 16384, e["var"], e["se"], e["ci_lo"], e["ci_hi"], lim, e["var"] / lim - 1])
            self.replicate("benchmark.csv", ["obligors", "n", "var_9990", "se", "ci_lo", "ci_hi", "limit", "gap"], bench, "same")

    def copula(self):
        """Gaussian against Student-t for every degree of freedom, by Fourier inversion."""
        rows, dens = [], []
        ref = {(r["measure"], r["copula"], r["scenario"], r["method"]): r for r in self.ref("credit.csv")}
        cross = []
        with credit.make_pool() as pool:
            for ms in ("EC", "IRC"):
                m = self.model(ms)
                el = credit.expected_loss(m)
                exact = analytic.loss_distribution(m, pool=pool, **FINE)
                # the comparison uses the same scenarios on both sides, so their error largely cancels
                kw = dict(log2_points=13, nodes=32, pool=pool)
                g = analytic.loss_distribution(m, **kw)
                cap = lambda q, e: q - e if ms == "EC" else max(q, 0.0)
                rows.append([ms, "inf", exact.q, exact.q_se, exact.es, el, cap(exact.q, el), 0.0, 0.0, 0.0])
                keep = {"gaussian": exact}
                for df in DFS:
                    t = analytic.loss_distribution(m, df=df, **kw)
                    up = t.q / g.q
                    q, es = exact.q * up, exact.es * t.es / g.es
                    e = t.mean * el / g.mean
                    rows.append([ms, str(df), q, t.q_se, es, e, cap(q, e), up - 1, es / exact.es - 1, cap(q, e) / cap(exact.q, el) - 1])
                    if df in (4, 10):
                        keep[f"t{df}"] = t
                for i in range(0, len(exact.grid), 1):
                    if -20e6 <= exact.grid[i] <= 250e6:
                        dens.append([ms, float(exact.grid[i]), *(float(v) for k in keep.values()
                                                                for v in (max(k.pmf[i], 0.0), max(k.pmf[i:].sum(), 0.0)))])
                cross.append([ms, "gaussian", "base", exact.q, exact.q_se, exact.es])
                t4 = next(r for r in rows if r[0] == ms and r[1] == "4")
                cross.append([ms, "student_t4", "base", t4[2], t4[3], t4[4]])
                for sc in self.data.stress["scenarios"]:
                    r = analytic.loss_distribution(self.model(ms, sc), pool=pool, **FINE)
                    cross.append([ms, "gaussian", sc["id"], r.q, r.q_se, r.es])
        self.table("copula_uplift.csv", ["measure", "df", "var_9990", "var_se", "es_9990", "el", "capital", "uplift_var", "uplift_es",
                                         "uplift_capital"], rows)
        self.table("loss_distribution.csv", ["measure", "loss", "pmf_gaussian", "tail_gaussian", "pmf_t4", "tail_t4", "pmf_t10", "tail_t10"], dens)
        out = []
        for ms, cop, sc, q, se, es in cross:
            r = ref[ms, cop, sc, "naive" if cop == "student_t4" else "is"]
            lo, hi, v, s = (float(r[k]) for k in ("ci_lo", "ci_hi", "var_9990", "se"))
            out.append([ms, cop, sc, v, s, lo, hi, q, se, v / q - 1, (v - q) / np.hypot(s, se), int(lo <= q <= hi), float(r["es_9990"]), es])
        self.table("fourier_vs_simulation.csv", ["measure", "copula", "scenario", "reference_var", "reference_se", "reference_ci_lo",
                                                 "reference_ci_hi", "fourier_var", "fourier_se", "relative_difference", "z",
                                                 "inside_reference_interval", "reference_es", "fourier_es"], out)

        self._fresh_simulation()

    def _fresh_simulation(self):
        """Third opinion on the t copula: plain simulation with another seed and stream, 8 times the paths."""
        rows, four = [], {(r["measure"], r["df"]): r for r in read_csv(self.out / "copula_uplift.csv")}
        with credit.make_pool() as pool:
            for ms in ("EC", "IRC"):
                L = np.concatenate([credit.run(self.model(ms), 987654321, 900, self.data.config["credit"]["n_naive"], pool, replication=r,
                                               copula="student_t4", chunk=8192).loss for r in range(8)])
                e = credit.estimate(credit.Sample(L, np.ones(len(L))), self.tau)
                q = float(four[ms, "4"]["var_9990"])
                rows.append([ms, len(L), e["var"], e["se"], e["es"], q, (e["var"] - q) / e["se"]])
        self.table("student_t_fresh_simulation.csv", ["measure", "paths", "var_9990", "se", "es_9990", "fourier_var", "z"], rows)

    def concentration(self):
        rows, info = [], {}
        ref = {(r["measure"], r["issuer"]): float(r["es_9990"]) for r in self.ref("credit_contrib.csv")}
        two = ["ISS10", "ISS19"]
        with credit.make_pool() as pool:
            for ms in ("EC", "IRC"):
                m = self.model(ms)
                t = analytic.loss_distribution(m, pool=pool, contributions=True, log2_points=15)
                tot = sum(ref[ms, i] for i in m.ids)
                for i, k in enumerate(m.ids):
                    pd = float(m.cum[i, 0])
                    rows.append([ms, k, pd, m.loss[i, 0], ref[ms, k], ref[ms, k] / tot, t.share[i], t.share[i] / t.es, t.var_share[i] / t.q])
                el = credit.expected_loss(m)
                pick = [m.ids.index(k) for k in two]
                d = info[ms] = {
                    "names": two, "es_9990": t.es, "var_9990": t.q, "el": el,
                    "reference_share_of_es": sum(ref[ms, k] for k in two) / tot,
                    "fourier_share_of_es": float(t.share[pick].sum() / t.es),
                    "fourier_share_of_var": float(t.var_share[pick].sum() / t.q),
                    "herfindahl_of_positive_shares": float((np.maximum(t.share, 0)**2).sum() / np.maximum(t.share, 0).sum()**2)}
                if ms == "EC":
                    d["prob_one_or_both_default"] = float(1 - self._no_default(m, pick))
                    for label, names in (("without_ISS10", ["ISS10"]), ("without_ISS19", ["ISS19"]), ("without_both", two)):
                        r = analytic.without(m, names)
                        q = analytic.loss_distribution(r, pool=pool, log2_points=15).q
                        d[label] = {"var_9990": q, "economic_capital": q - credit.expected_loss(r)}
        self.table("concentration.csv", ["measure", "issuer", "pd", "loss_in_default_at_mean_recovery", "reference_es", "reference_share",
                                         "fourier_es", "fourier_share", "fourier_var_share"], rows)
        dump_json(self.out / "concentration.json", info)

    @staticmethod
    def _no_default(m, pick) -> float:
        """P(neither defaults): one bivariate normal probability from the factor structure."""
        from scipy.special import ndtri
        from scipy.stats import multivariate_normal as mvn
        i, j = pick
        r = np.sqrt(m.rho[i] * m.rho[j]) * (m.chol @ m.chol.T)[m.sector[i], m.sector[j]]
        a = ndtri(m.cum[pick, 0])
        both = mvn.cdf(a, cov=[[1, r], [r, 1]])
        return float(1 - m.cum[i, 0] - m.cum[j, 0] + both)

    def convergence(self):
        c, k = self.data.config["convergence"], self.data.config["credit"]
        rows, info = [], {}
        with credit.make_pool() as pool:
            for ms, st in (("EC", 1), ("IRC", 2)):
                m, res = self.model(ms), {}
                x, mu = credit.pilot(m, self.seed, st + 2, k["n_pilot"], self.tau, pool)
                for meth, tilt in (("is", (x, mu)), ("naive", None)):
                    r = res[meth] = cv.replications(m, self.seed, st, c["n"], c["replications"], self.tau, pool, tilt)
                    rows += [[ms, "gaussian", "base", meth, n, rep, *(r[n, rep][q] for q in ("var", "se", "ci_lo", "ci_hi", "es"))]
                             for n in c["n"] for rep in range(1, c["replications"] + 1)]
                # factor shift without the tilt: measured by real spread, because its own SE is unreliable
                only = credit.pilot(m, self.seed, st + 2, k["n_pilot"], self.tau, pool, twist=False)
                shift = cv.replications(m, self.seed, st, c["n"], c["replications"], self.tau, pool, only, twist=False)
                g = {q: {n: ([r[n, i]["var"] for i in range(1, c["replications"] + 1)], [r[n, i]["se"] for i in range(1, c["replications"] + 1)])
                         for n in c["n"]} for q, r in res.items()}
                info[ms] = cv.summary(g["naive"], g["is"], c["n"])
                sd = [float(np.std([shift[n, i]["var"] for i in range(1, c["replications"] + 1)], ddof=1)) for n in c["n"]]
                info[ms]["shift_only"] = {"realised_sd": sd, "variance_reduction":
                                          [(a / b)**2 for a, b in zip(info[ms]["naive"]["realised_sd"], sd)]}
                info[ms]["variance_reduction_interval_each_n"] = [cv.variance_ratio_interval(v, c["replications"]) for v in info[ms]["variance_reduction"]]
                info[ms]["interval_coverage"] = {q: [float(np.mean([e["ci_lo"] <= info[ms]["is"]["mean"][-1] <= e["ci_hi"]
                                                                    for (nn, _), e in res[q].items() if nn == n])) for n in c["n"]] for q in res}
        order = {(r["measure"], r["copula"], r["scenario"], r["method"], int(r["n"]), int(r["replication"])): i
                 for i, r in enumerate(self.ref("convergence.csv"))}
        rows.sort(key=lambda r: order.get(tuple(r[:6]), 10**9))
        self.replicate("convergence.csv", ["measure", "copula", "scenario", "method", "n", "replication", "var_9990", "se", "ci_lo", "ci_hi", "es_9990"],
                       rows, "48 replications per method, rerun")
        dump_json(self.out / "convergence.json", info)

    def stress(self):
        d, b = self.data, self.book
        base = b.pv(d.x0)[0]
        rows = [[s["id"], b.ids[i], base[i], v] for s in d.stress["scenarios"]
                for i, v in enumerate(b.pv(market.stressed_state(d, s), basis_add_bp=s["market"]["bond_basis_add_bp"])[0])]
        self.replicate("stress_positions.csv", ["scenario", "id", "pv_base", "pv_stress"], rows, "full revaluation")
        r = scenarios.revalue(d, b)
        self.table("stress_scenarios.csv", list(r[0]), [list(x.values()) for x in r])
        self._credit_components()

    def _credit_components(self):
        """Which part of the stressed copula does the damage? Switch on one part at a time."""
        rows = []
        tr = self.data.market["transition"]
        with credit.make_pool() as pool:
            for ms in ("EC", "IRC"):
                base = analytic.loss_distribution(self.model(ms), pool=pool, log2_points=15)
                rows.append([ms, "base", "none", base.q, 1.0])
                for sc in self.data.stress["scenarios"]:
                    c = sc["copula"]
                    off = {"corr_lambda": 0.0, "rho_kappa": 0.0, "recovery_mult": 1.0, "p_1y": tr["p_1y"], "p_3m": tr["p_3m"]}
                    parts = {"correlation only": ("corr_lambda", "rho_kappa"), "default and downgrade rates only": ("p_1y", "p_3m"),
                             "recovery only": ("recovery_mult",), "all together": tuple(off)}
                    for label, on in parts.items():
                        cc = {**off, **{k: c[k] for k in on}}
                        q = analytic.loss_distribution(credit.build(self.data, self.book, ms, {"id": label, "copula": cc}), pool=pool, log2_points=15).q
                        rows.append([ms, sc["id"], label, q, q / base.q])
        self.table("credit_stress_components.csv", ["measure", "scenario", "part", "var_9990", "over_base"], rows)

    # ---- driver
    def execute(self, only=None, log=print):
        path = self.out / "replication.json"
        old = {c["file"]: c for c in load_json(path)["files"]} if path.exists() and only else {}
        for s in only or STAGES:
            t = time.time()
            getattr(self, s)()
            log(f"{s:14s} {time.time() - t:6.1f} s", flush=True)
            for c in self.checks:
                old[c["file"]] = c
            dump_json(path, {"schema": "veririsk.replication/1", "reference": self.run.name, "files": [old[f] for f in self.tol if f in old]})
        return [c for c in self.checks if c["status"] == "FAIL"]
