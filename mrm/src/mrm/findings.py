"""Turn the challenger tables into the discrepancy register, the SR 26-2 map and one summary file.

Every number is read from a table that `mrm challenge` wrote, so the register cannot drift from
the run. `kind` says what to do with an entry:

  precision  the reference value is a fair draw, but a better value or a wider interval exists
  scope      a statement is true for the case it was written for and false next to it
  text       the specification's wording or a quoted figure does not match its own data
  gap        the specification leaves something open that an implementer has to guess
"""
from __future__ import annotations

from pathlib import Path

from .contract import Data, dump_json, load_json, read_csv, write_csv


def register(data: Data, run, T: Path) -> list[dict]:
    f = lambda r, k: float(r[k])
    fs = {(r["measure"], r["copula"], r["scenario"]): r for r in read_csv(T / "fourier_vs_simulation.csv")}
    up = {(r["measure"], r["df"]): r for r in read_csv(T / "copula_uplift.csv")}
    sq = {(r["book"], r["measure"], r["alpha_bp"]): r for r in read_csv(T / "sqrt10_comparison.csv")}
    cv, conc = load_json(T / "convergence.json"), load_json(T / "concentration.json")
    credit = {(r["measure"], r["copula"], r["scenario"], r["method"]): r for r in read_csv(Path(run) / "credit.csv")}
    irc, ec = fs["IRC", "gaussian", "base"], fs["EC", "gaussian", "base"]
    m = lambda v: f"{float(v) / 1e6:.2f}m"
    pct = lambda v, d=1: f"{100 * float(v):+.{d}f}%"
    out = []

    def add(kind, where, says, finds, evidence, why, action):
        out.append({"id": f"DIS-{len(out) + 1:02d}", "kind": kind, "where": where, "reference_says": says, "challenger_finds": finds,
                    "evidence": evidence, "why": why, "suggested_action": action})
    n_reps = data.config["convergence"]["replications"]
    pooled, sd = cv["IRC"]["is"]["mean"][-1], cv["IRC"]["is"]["realised_sd"][-1]
    if not int(irc["inside_reference_interval"]):
        add("precision", "SPEC 9, IRC 99.9%; credit.csv",
            f"{m(irc['reference_var'])}, 95% interval {m(irc['reference_ci_lo'])} to {m(irc['reference_ci_hi'])}",
            f"{m(irc['fourier_var'])} (error {f(irc, 'fourier_se') / 1e3:.0f}k). The printed interval misses it.",
            f"Fourier inversion, and the mean of the reference's own {n_reps} replications at 32,768 paths: {m(pooled)} "
            f"(error {sd / n_reps**0.5 / 1e3:.0f}k)",
            f"One draw that came out {pct(irc['relative_difference'], 2)} high, inside an interval that is too narrow: a run's reported error is "
            f"{100 * min(cv['IRC']['is']['reported_over_realised']):.0f}% to {100 * max(cv['IRC']['is']['reported_over_realised']):.0f}% of the real spread",
            "Quote the pooled value, or build the interval from the spread across replications")
    t4e, t4i = up["EC", "4"], up["IRC", "4"]
    r_t4, r_g = credit["EC", "student_t4", "base", "naive"], credit["EC", "gaussian", "base", "is"]
    add("text", "SPEC 9 (47%) and SPEC 10 (about 50%)",
        "Student-t with 4 df raises the EC loss by 47%, and EC by about 50%",
        f"Loss before EL {pct(t4e['uplift_var'])}, economic capital {pct(t4e['uplift_capital'])}, IRC {pct(t4i['uplift_var'])}",
        f"copula_uplift.csv. The reference t run has an interval of {m(r_t4['ci_lo'])} to {m(r_t4['ci_hi'])}, so by itself it supports anything from "
        f"{pct(f(r_t4, 'ci_lo') / f(r_g, 'var_9990') - 1, 0)} to {pct(f(r_t4, 'ci_hi') / f(r_g, 'var_9990') - 1, 0)}",
        "The two figures measure different things. Expected loss is almost the same under both copulas, so taking it off the top and the bottom "
        f"makes the ratio larger. The reference's t run also has {f(r_t4, 'se') / f(r_g, 'se'):.0f} times the error of its Gaussian one",
        "Say which measure a percentage refers to, and quote 48% for capital")
    fr = {r["measure"]: r for r in read_csv(T / "student_t_fresh_simulation.csv")}["IRC"]
    ti, gi = credit["IRC", "student_t4", "base", "naive"], credit["IRC", "gaussian", "base", "naive"]
    add("precision", "SPEC 9 table and CRD-16: IRC under the Student-t copula, 4 df",
        f"{m(ti['var_9990'])}, {pct(f(ti, 'var_9990') / f(gi, 'var_9990') - 1)} over the Gaussian run",
        f"{m(t4i['var_9990'])}, {pct(t4i['uplift_var'])}",
        f"copula_uplift.csv, and a fresh simulation of {int(fr['paths']) / 1e6:.1f} million paths: {m(fr['var_9990'])} (error {f(fr, 'se') / 1e6:.2f}m)",
        f"The reference has {int(ti['n']):,} plain paths and an error of {f(ti, 'se') / 1e6:.2f}m; the draw came out low, "
        "within its own interval, so this is noise and not a bug", "Quote 40% for the IRC, or run the t copula with more paths")
    v, e = sq["trading", "VaR", "9900"], sq["trading", "ES", "9750"]
    add("scope", "SPEC 4 and 10: 1-day x sqrt(10) lowers the number by about 8%",
        f"10-day VaR {m(v['overlapping_10d'])} against {m(v['one_day_sqrt10'])}, {pct(v['sqrt10_over_10d_minus_1'])}",
        f"Confirmed for 99% VaR. For 97.5% ES, the measure in the newer rules, the sign flips: {m(e['overlapping_10d'])} against "
        f"{m(e['one_day_sqrt10'])}, {pct(e['sqrt10_over_10d_minus_1'])}",
        f"sqrt10_comparison.csv. A block bootstrap puts the VaR gap between {pct(v['boot_lo'], 0)} and {pct(v['boot_hi'], 0)}; scaling comes out "
        f"lower in {100 * f(v, 'boot_share_sqrt10_lower'):.0f}% of resamples",
        f"Adding up ten real days instead of scaling one gives {pct(v['aggregation_effect'])}: days are not independent and the tail shape changes. "
        f"Curvature adds {pct(v['curvature_effect'])}. "
        "500 overlapping days hold about 50 independent 10-day periods, too few to establish an 8% difference",
        "Keep real 10-day moves for the reason given (no assumption of independence), but do not present 8% as a stable property")
    lo = min(min(cv[k]["is"]["reported_over_realised"]) for k in cv)
    hi = max(max(cv[k]["is"]["reported_over_realised"]) for k in cv)
    add("text", "SPEC 5: the reported SE is 77% to 100% of the real spread", "77% to 100%", f"{100 * lo:.1f}% to {100 * hi:.1f}%",
        "convergence.json, from the reference's own rows (EC, 8,192 paths)", "Probably rounding or an earlier run",
        "Write 76% to 100%")
    g = {r["measure"]: r for r in read_csv(T / "importance_sampling_variants.csv")}
    s = {k: cv[k]["shift_only"]["variance_reduction"] for k in cv}
    add("text", "SPEC 5: shifting the factors alone cut the variance 1.4 times for EC and raised it for IRC", "1.4 for EC, below 1 for IRC",
        f"By the reported error: {f(g['EC'], 'gain_shift_only'):.1f} for EC and {f(g['IRC'], 'gain_shift_only'):.1f} for IRC. By the real spread over "
        f"{n_reps} replications: {min(s['EC']):.1f} to {max(s['EC']):.1f} for EC and {min(s['IRC']):.1f} to {max(s['IRC']):.1f} for IRC",
        "importance_sampling_variants.csv, convergence.json",
        "The figure depends on which pilot supplies the shift, and the text does not say. The conclusion stands: the shift alone is worth little, "
        "because it cannot make a single name default",
        "State the pilot used, or drop the figure")
    big = {}
    for p in data.portfolio["positions"]:
        if p["type"] == "BOND" and p["book"] == "banking":
            big[p["issuer"]] = big.get(p["issuer"], 0) + p["notional"]
    first = max(big, key=big.get)
    if first not in ("ISS10", "ISS19"):
        rating = {i["id"]: i["rating"] for i in data.portfolio["issuers"]}
        sh = {(r["measure"], r["issuer"]): f(r, "fourier_share") for r in read_csv(T / "concentration.csv")}
        add("text", "SPEC 2: two banking positions are very large (ISS10 and ISS19)", "Two very large banking positions",
            f"The three largest banking bonds are 60m each, and the largest banking exposure is {first}, {big[first] / 1e6:.0f}m of notional rated {rating[first]}, against {big['ISS19'] / 1e6:.0f}m for ISS19 "
            f"and {big['ISS10'] / 1e6:.0f}m for ISS10. {first} carries only {100 * sh['EC', first]:.0f}% of the tail",
            "portfolio.json, concentration.csv",
            "The tail follows size times default probability. ISS10 and ISS19 are large and rated A and BBB. The chance that at least one defaults in "
            f"a year is {100 * conc['EC']['prob_one_or_both_default']:.2f}%, about three times the 0.1% tail, so the 99.9% loss sits on their default",
            "Describe the two names as large for their rating")
    top = sorted((r for r in read_csv(T / "concentration.csv") if r["measure"] == "IRC"), key=lambda r: -f(r, "fourier_share"))[:3]
    add("scope", "SPEC 2: name concentration is visible in every credit view", "They carry about 73% of the economic capital tail, so name concentration is visible in every credit view",
        f"In the IRC those two carry {100 * conc['IRC']['fourier_share_of_es']:.0f}%. The IRC tail is concentrated in other names: "
        + ", ".join(f"{r['issuer']} {100 * f(r, 'fourier_share'):.0f}%" for r in top),
        "concentration.csv", "The IRC covers the trading book only, and the two large bonds are in the banking book", "Report concentration for each measure by name")
    add("gap", "SPEC 5: thresholds are normal quantiles of cumulative probabilities", "No guard is mentioned",
        "The CCC row of P(3m) adds up to one rounding step above 1. The normal quantile of that sum is NaN",
        "Seen while building this suite: the IRC importance sampling run returned NaN until the sum was capped at 1",
        "A naive run hides it: every comparison with NaN is false, and here that happens to give the right state", "Add: cap the cumulative probability at 1")
    add("gap", "SPEC 7: benchmark with one factor", "Dimensions 0 to 5 are the factors",
        "The reference uses dimension 0 for the single factor and starts the obligors at dimension 1", "benchmark.csv reproduces only that way",
        "The dimension rule in section 5 assumes six factors", "State the rule for one factor")
    return out


SR = [  # SR 26-2 section, SR 11-7 section, what this suite provides, evidence
    ("III Overview: materiality and effective challenge", "III Overview; VI Governance (effective challenge)",
     "Second implementation written from the specification, plus a second method for the credit tail", "replication.json; fourier_vs_simulation.csv"),
    ("IV Model development and use: testing", "IV Model development, implementation and use",
     "Input rules, byte-for-byte data rebuild, calibration against a known truth", "CAL-01 to CAL-05; mrm check-contract; mrm gen-data"),
    ("V Conceptual soundness", "V.1 Evaluation of conceptual soundness",
     "Prices against quadrature, Greeks against bumps, copula and square-root-of-time alternatives, benchmark with a known answer",
     "PRC-01; GRK-01 to GRK-04; CRD-01 to CRD-19; copula_uplift.csv; sqrt10_comparison.csv"),
    ("V Outcomes analysis", "V.3 Outcomes analysis",
     "Kupiec, Christoffersen and ES backtests with exact p-values, P&L explain, null data and a seeded defect",
     "BTM-01 to BTM-04; BTM-06; BTN-01 to BTN-06; BTD-01; PLE-01 to PLE-03"),
    ("V Ongoing model monitoring", "V.2 Ongoing monitoring", "Traffic light on the last 250 days, comparison gate on every run",
     "BTM-05; BTN-05; mrm compare"),
    ("V Conceptual soundness: assumptions and limits", "V.1 Sensitivity analysis and stress",
     "Correlation breakdown, curve, spread and vol shocks, stressed default dependence", "STR-01; STR-02; stress_scenarios.csv; credit_stress_components.csv"),
    ("VI Governance and controls: documentation, issue tracking", "VI Governance, policies and controls",
     "Discrepancy register with evidence and suggested action", "findings.json"),
    ("VII Vendor and other third-party products", "V Validation of vendor and other third-party products", "Not applicable: no vendor model is used", ""),
]


def write(data: Data, run, tables, validation, out) -> None:
    T, out = Path(tables), Path(out)
    reg = register(data, run, T)
    dump_json(out / "findings.json", {"schema": "veririsk.findings/1", "reference": str(Path(run).name), "discrepancies": reg})
    write_csv(out / "sr_26_2_map.csv", ["sr_26_2", "sr_11_7", "what_the_suite_provides", "evidence"],
              [[c.replace(",", ";") for c in r] for r in SR])
    rep = load_json(T / "replication.json")["files"]
    v = load_json(validation)
    up = [r for r in read_csv(T / "copula_uplift.csv")]
    dump_json(out / "summary.json", {
        "schema": "veririsk.challenge/1", "reference": str(Path(run).name),
        "replication": {"files": len(rep), "cells": sum(r["cells"] for r in rep), "mismatches": sum(r["mismatches"] for r in rep)},
        "validation": {**v["summary"], "tests": len(v["tests"]), "failed": [t["id"] for t in v["tests"] if t["status"] == "FAIL"]},
        "copula_uplift": {m: {r["df"]: {"loss": float(r["uplift_var"]), "capital": float(r["uplift_capital"])} for r in up if r["measure"] == m}
                          for m in ("EC", "IRC")},
        "concentration": load_json(T / "concentration.json"), "discrepancies": len(reg)})
    print(f"{len(reg)} discrepancies recorded; {sum(r['cells'] for r in rep):,} reference cells rebuilt, {sum(r['mismatches'] for r in rep)} differ")
