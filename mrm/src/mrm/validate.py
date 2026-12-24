"""The 42 tests of SPEC section 7: reads a run folder, writes validation.json.

integrity = the software or the validator is wrong, so the build stops.
finding   = the model describes the data badly; recorded, never fatal.
info      = a sensitivity without a verdict.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp, spearmanr

from . import backtests as bt
from . import convergence as cv
from .contract import Data, column, load_json, read_csv
from .reprice import Book, quadrature_pv


class Suite:
    def __init__(self, run_id: str):
        self.run_id, self.tests = run_id, []

    def add(self, id, model, component, kind, title, value, op="none", threshold=None, p_value=None, note=""):
        ok = {"<=": lambda: value <= threshold, ">=": lambda: value >= threshold, "none": lambda: None}[op]()
        self.tests.append({"id": id, "model": model, "component": component, "kind": kind, "title": title,
                           "value": float(value), "op": op, "threshold": threshold,
                           "p_value": None if p_value is None else float(p_value),
                           "status": "INFO" if ok is None else "PASS" if ok else "FAIL", "note": note})

    def result(self) -> dict:
        bad = lambda k: sum(t["kind"] == k and t["status"] == "FAIL" for t in self.tests)
        return {"schema": "veririsk.validation/1", "run_id": self.run_id, "tests": self.tests,
                "summary": {"integrity_failed": bad("integrity"), "findings": bad("finding")}}


CS, OA, OM = "conceptual_soundness", "outcomes_analysis", "ongoing_monitoring"


def calibration_tests(s: Suite, fit: dict):
    for id, key, title, thr in (("CAL-01", "ois_max_error", "OIS zeros recovered from par quotes, max abs error", 1e-10),
                                ("CAL-02", "credit_max_error", "Credit spreads recovered from par CDS quotes, max abs error", 1e-10),
                                ("CAL-03", "vol_max_error", "Implied vols recovered from option prices, max abs error", 1e-8)):
        s.add(id, "calibration", CS, "integrity", title, fit[key], "<=", thr)
    n, p = fit["generator_cells"], fit["generator_min_p"]
    s.add("CAL-04", "calibration", CS, "integrity",
          f"Generator estimate against the true one: smallest exact Poisson p-value over {n} cells", p, ">=", 0.01 / n, p)
    s.add("CAL-05", "calibration", CS, "integrity",
          f"Sector correlations against the true ones: largest Fisher z over {fit['corr_pairs']} pairs",
          fit["corr_max_fisher_z"], "<=", 3.402933)


def pricing_tests(s: Suite, data: Data, pos: list[dict]):
    book = Book(data.market, data.portfolio)
    pv = {r["id"]: float(r["pv"]) for r in pos}
    err = [abs(quadrature_pv(book, i, data.x0) - pv[p["id"]]) / abs(p["notional"])
           for i, p in enumerate(book.positions) if p["type"] in ("BOND", "CDS")]
    s.add("PRC-01", "pricing", CS, "integrity",
          "Bond and CDS closed forms against independent quadrature, max abs error per unit notional", max(err), "<=", 1e-10)

    def gap(*names):
        out = 0.0
        for n in names:
            a, b = column(pos, f"a_{n}"), column(pos, f"b_{n}")
            k = a != 0
            out = max(out, float(np.max(np.abs(b[k] / a[k] - 1))))
        return out
    for id, names, label, thr in (("GRK-01", ("dv01", "cs01"), "DV01 and CS01", 5e-6), ("GRK-02", ("delta",), "delta", 1e-3),
                                  ("GRK-03", ("gamma",), "gamma", 2e-3), ("GRK-04", ("vega",), "vega", 1e-3)):
        s.add(id, "greeks", CS, "integrity", f"Analytic against bumped {label}, max relative error", gap(*names), "<=", thr)


def explain_tests(s: Suite, rows: list[dict]):
    pnl, res = column(rows, "pnl"), column(rows, "residual")
    s.add("PLE-01", "greeks", OA, "finding",
          f"P&L explain: residual standard deviation over P&L standard deviation, {len(rows)} days", np.std(res) / np.std(pnl), "<=", 0.05)
    zone = "Basel green zone, MAR32"
    s.add("PLE-02", "greeks", OA, "finding", "P&L attribution: Spearman correlation", spearmanr(pnl, pnl - res).statistic, ">=", 0.8, note=zone)
    s.add("PLE-03", "greeks", OA, "finding", "P&L attribution: Kolmogorov-Smirnov distance", ks_2samp(pnl, pnl - res).statistic, "<=", 0.09, note=zone)


def load_backtest(rows, which) -> dict:
    q = [r for r in rows if r["history"] == which]
    return {"date": [r["date"] for r in q], "next_date": [r["next_date"] for r in q],
            **{k: column(q, k) for k in ("var_9900", "var_9750", "es_9750", "pnl")}}


def backtest_tests(s: Suite, rows: list[dict], cfg: dict, seed: int) -> dict:
    reports = {}
    for which, pre, kind in (("main", "BTM", "finding"), ("null", "BTN", "integrity")):
        b = load_backtest(rows, which)
        r = reports[which] = bt.full_report(b, cfg, seed)
        T, Z, n = r["days"], cfg["zone_days"], 0
        for a, label in ((9900, "99%"), (9750, "97.5%")):
            v = r[f"var_{a}"]
            s.add(f"{pre}-{n + 1:02d}", "market_risk", OA, kind, f"Kupiec POF, {label} VaR, {T} days: exact p-value",
                  v["p_pof_exact"], ">=", 0.05, v["p_pof_exact"], f"{v['exceptions']} exceptions, {v['expected']:.0f} expected")
            s.add(f"{pre}-{n + 2:02d}", "market_risk", OA, kind,
                  f"Christoffersen conditional coverage, {label} VaR, {T} days: simulated p-value", v["p_cc_simulated"], ">=", 0.05,
                  v["p_cc_simulated"], f"LR_cc {v['lr_cc']:.3f}, back-to-back exceptions {v['n11']}")
            n += 2
        tl = r["traffic_light"]
        s.add(f"{pre}-05", "market_risk", OM, kind, f"Basel traffic light: exceptions in the last {Z} days", tl["exceptions"], "<=", 4,
              note=f"zone {tl['zone']}")
        s.add(f"{pre}-06", "market_risk", OA, kind, f"Acerbi-Szekely Z2 for 97.5% ES, last {Z} days", r["z2_es_9750"], ">=", -0.7)
        if which == "main":  # a validator that cannot fail proves nothing
            x = int((-b["pnl"] > 0.7 * b["var_9900"]).sum())
            p = bt.kupiec_exact(T, x, 0.01)
            s.add("BTD-01", "market_risk", CS, "integrity", "Seeded defect, VaR understated by 30%: exact Kupiec p-value must reject",
                  p, "<=", 0.01, p, f"{x} exceptions")
    return reports


def credit_tests(s: Suite, rows, conv, bench) -> dict:
    get = {(r["measure"], r["copula"], r["scenario"], r["method"]): r for r in rows}
    f = lambda r, k: float(r[k])
    n, out = 0, {}

    def add(kind, title, value, op="none", thr=None, note=""):
        nonlocal n
        n += 1
        s.add(f"CRD-{n:02d}", "credit_risk", CS, kind, title, value, op, thr, note=note)
    for m in ("EC", "IRC"):
        nv, im, t4 = get[m, "gaussian", "base", "naive"], get[m, "gaussian", "base", "is"], get[m, "student_t4", "base", "naive"]
        add("integrity", f"{m}: importance sampling against naive, difference in standard errors",
            abs(f(nv, "var_9990") - f(im, "var_9990")) / np.hypot(f(nv, "se"), f(im, "se")), "<=", 4.0)
        add("integrity", f"{m}: simulated mean loss against closed-form EL, in standard errors",
            abs(f(nv, "mean_loss") - f(nv, "el")) / f(nv, "mean_se"), "<=", 4.0)
        g = {k: cv.group(conv, m, k) for k in ("naive", "is")}
        c = out[m] = cv.summary(g["naive"], g["is"], sorted(g["is"]))
        for k in ("naive", "is"):
            add("integrity", f"{m} {k}: slope of log error on log paths, distance from -0.5", abs(c[k]["slope"] + 0.5), "<=", 0.2)
        add("integrity", f"{m}: variance reduction factor, mean over path counts", c["variance_reduction_mean"], ">=", 10.0)
        ratio = c["is"]["reported_over_realised"][-1]
        add("integrity", f"{m}: reported over realised standard error, {c['n'][-1]} paths, distance from 1", abs(ratio - 1), "<=", 0.35,
            f"ratio {ratio:.3f}")
        add("info", f"{m}: Student-t copula over Gaussian copula, 99.9% loss", f(t4, "var_9990") / f(nv, "var_9990"))
        for sc in ("gfc_2008", "covid_2020"):
            add("info", f"{m}: 99.9% loss under {sc} over base", f(get[m, "gaussian", sc, "is"], "var_9990") / f(im, "var_9990"))
    last = bench[-1]
    add("integrity", f"Granular benchmark, {last['obligors']} obligors: gap to the closed-form limit", abs(f(last, "gap")), "<=", 0.02)
    return out


def run_suite(data: Data, run, calib) -> tuple[dict, dict]:
    run, s = Path(run), Suite(data.config["run_id"])
    calibration_tests(s, load_json(Path(calib) / "fit.json"))
    pricing_tests(s, data, read_csv(run / "positions.csv"))
    explain_tests(s, read_csv(run / "explain.csv"))
    reports = backtest_tests(s, read_csv(run / "backtest.csv"), data.config["backtest"], data.config["seed"])
    conv = credit_tests(s, read_csv(run / "credit.csv"), read_csv(run / "convergence.csv"), read_csv(run / "benchmark.csv"))
    cc = {(r["scenario"], r["horizon"]): float(r["var_9900"]) for r in read_csv(run / "class_corr_stress.csv")}
    for i, sc in enumerate(data.stress["scenarios"], 1):
        s.add(f"STR-{i:02d}", "market_risk", CS, "info", f"10-day VaR with {sc['id']} class correlations over base",
              cc[sc["id"], "10"] / cc["none", "10"])
    return s.result(), {"backtests": reports, "convergence": conv}
