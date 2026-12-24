#!/usr/bin/env python3
"""Refresh the generated blocks inside docs/mrm_report.tex and README.md from a set of results.

  python docs/make_numbers.py                                   reference results
  python docs/make_numbers.py --run out/run --validation out/validation.json

Every number in the memo's text comes from a macro in that block, so the memo cannot disagree
with the results, and mrm_report.tex stays one file that Overleaf compiles as it is.
Engine speeds come from engine/results, the challenger's figures from docs/figures/data, and
the two wall times from docs/benchmarks.json, which is filled in by hand.
A file is rewritten only if something changed. --check changes nothing and exits 1 if one is
out of date. Standard library only.
"""
import argparse, csv, json, math, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "docs/contract/golden"
BEGIN, END = "% BEGIN GENERATED NUMBERS (docs/make_numbers.py)", "% END GENERATED NUMBERS"
MD_BEGIN, MD_END = "<!-- BEGIN GENERATED TABLE (docs/make_numbers.py) -->", "<!-- END GENERATED TABLE -->"


def read(path):
    out = []
    for r in csv.DictReader(open(path)):
        for k, v in r.items():
            try:
                r[k] = float(v)
            except ValueError:
                pass
        out.append(r)
    return out


def sci(v):
    if v == 0:
        return "0"
    e = math.floor(math.log10(abs(v)))
    return f"${v / 10**e:.1f}\\times10^{{{e}}}$"


def build(run, validation, supplement, challenger, speeds, source):
    credit = {(r["measure"], r["copula"], r["scenario"], r["method"]): r for r in read(run / "credit.csv")}
    market = {(r["book"], r["horizon"], r["measure"], r["alpha_bp"]): r for r in read(run / "market_risk.csv")}
    cls = {(r["scenario"], r["horizon"]): r for r in read(run / "class_corr_stress.csv")}
    bench = {int(r["obligors"]): r for r in read(run / "benchmark.csv")}
    val = json.loads(validation.read_text())
    t = {x["id"]: x for x in val["tests"]}
    m = lambda v, d=1: f"{v / 1e6:.{d}f}"
    pct = lambda v, d=0: f"{100 * v:.{d}f}\\%"
    x = lambda i: t[i]["note"].split()[0]
    n = {}

    n["TestCount"], n["Findings"], n["IntegrityFailed"] = len(t), val["summary"]["findings"], val["summary"]["integrity_failed"]
    n["IntegrityCount"] = sum(v["kind"] == "integrity" for v in t.values())

    v10, v1 = market["trading", 10, "VaR", 9900], market["trading", 1, "VaR", 9900]
    e10, e1 = market["trading", 10, "ES", 9750]["value"], market["trading", 1, "ES", 9750]["value"]
    n["VarTen"], n["VarTenLo"], n["VarTenHi"] = m(v10["value"], 2), m(v10["ci_lo"], 1), m(v10["ci_hi"], 1)
    n["VarRoot"], n["EsTen"], n["EsRoot"] = m(v1["value"] * 10**.5, 2), m(e10, 2), m(e1 * 10**.5, 2)
    n["VarRootGap"], n["EsRootGap"] = pct(abs(v1["value"] * 10**.5 / v10["value"] - 1), 1), pct(abs(e1 * 10**.5 / e10 - 1), 1)
    for word, value in (("VaR", v1["value"] * 10**.5 < v10["value"]), ("Es", e1 * 10**.5 < e10)):
        n["Root" + word.title() + "Dir"] = "lower" if value else "higher"

    for tag, meas, tst in (("Ec", "EC", "CRD-07"), ("Irc", "IRC", "CRD-16")):
        g, s4, nv = credit[meas, "gaussian", "base", "is"], credit[meas, "student_t4", "base", "naive"], credit[meas, "gaussian", "base", "naive"]
        n[tag + "Cap"], n[tag + "Loss"], n[tag + "LossT"], n[tag + "CapT"] = m(g["capital"]), m(g["var_9990"]), m(s4["var_9990"]), m(s4["capital"])
        n[tag + "CapGap"], n[tag + "TRatio"], n[tag + "TUp"] = m(s4["capital"] - g["capital"]), f'{t[tst]["value"]:.2f}', pct(t[tst]["value"] - 1)
        n[tag + "Se"], n[tag + "Naive"] = m(g["se"], 2), m(nv["var_9990"])
        n[tag + "Gfc"], n[tag + "Covid"] = m(credit[meas, "gaussian", "gfc_2008", "is"]["var_9990"]), m(credit[meas, "gaussian", "covid_2020", "is"]["var_9990"])
    # the challenger's exact method: the loss distribution by Fourier inversion, no simulation
    exact = {(r["measure"], r["copula"], r["scenario"]): r["fourier_var"] for r in read(challenger / "fourier_vs_simulation.csv")}
    by_df = {(r["measure"], r["df"]): r for r in read(challenger / "copula_uplift.csv")}
    for tag, meas in (("Ec", "EC"), ("Irc", "IRC")):
        ex, sim = exact[meas, "gaussian", "base"], credit[meas, "gaussian", "base", "is"]
        n[tag + "Ex"], n[tag + "ExT"] = m(ex), m(exact[meas, "student_t4", "base"])
        n[tag + "ExGfc"], n[tag + "ExCovid"] = m(exact[meas, "gaussian", "gfc_2008"]), m(exact[meas, "gaussian", "covid_2020"])
        n[tag + "ExRatio"], n[tag + "ExUp"] = f'{1 + by_df[meas, 4]["uplift_var"]:.2f}', pct(by_df[meas, 4]["uplift_var"])
        n[tag + "ExGap"], n[tag + "ExTwo"] = pct(abs(sim["var_9990"] / ex - 1), 1), m(ex, 2)
        n[tag + "LossTwo"], n[tag + "LossLo"], n[tag + "LossHi"] = m(sim["var_9990"], 2), m(sim["ci_lo"], 2), m(sim["ci_hi"], 2)
    n["CapThree"], n["CapFour"], n["CapTen"] = (m(by_df["EC", d]["capital"], 0) for d in (3, 4, 10))
    n["CapUpFour"] = pct(by_df["EC", 4]["uplift_capital"])
    boot = next(r for r in read(challenger / "sqrt10_comparison.csv") if r["book"] == "trading" and r["measure"] == "VaR" and r["alpha_bp"] == 9900)
    n["BootLo"], n["BootHi"] = pct(abs(boot["boot_lo"])), pct(boot["boot_hi"])
    summary = json.loads((challenger / "summary.json").read_text())
    if summary["replication"]["mismatches"]:
        sys.exit("the challenger no longer reproduces every file: the memo's text needs a rewrite")
    n["Cells"], n["Files"] = f'{summary["replication"]["cells"]:,}', summary["replication"]["files"]
    conc = summary["concentration"]["EC"]
    n["PairDefault"], n["CapWithout"] = pct(conc["prob_one_or_both_default"], 2), m(conc["without_both"]["economic_capital"], 0)
    for r in read(speeds / "variance_reduction.csv"):
        if r["method"] == "is" and r["statistic"] == "var_9990":
            tag = r["measure"].title()
            n["Vr" + tag + "Big"], n["Vr" + tag + "Time"] = f'{r["variance_ratio"]:.0f}', f'{r["efficiency"]:.0f}'
    fast = {(r["workload"], int(r["threads"])): r for r in read(speeds / "throughput.csv")}
    ops = {(r["operation"], r["isa"]): r for r in read(speeds / "latency.csv")}
    top = max(k[1] for k in fast)
    n["Threads"], n["Cpu"] = top, read(speeds / "machine.csv")[0]["cpu"].replace("_", " ")
    million = lambda w: f'{fast[w, top]["items_per_second"] / 1e6:.1f}m'
    n["PathsNaive"], n["PathsIs"], n["Speedup"] = million("ec_naive_524288_paths"), million("ec_is_131072_paths"), f'{fast["ec_is_131072_paths", top]["speedup"]:.1f}'
    n["Bt"], n["BtSpeed"] = f'{fast["backtest_1000_days", top]["seconds"]:.2f}', million("backtest_1000_days")
    n["VarMs"] = f'{ops["var_es_500_scenarios", "avx512"]["p50_ns"] / 1e6:.1f}'
    g = credit["EC", "gaussian", "base", "is"]
    n["El"], n["EcEs"], n["EcSePct"] = m(g["el"], 2), m(g["es_9990"]), pct(g["se"] / g["var_9990"], 1)

    n["KupX"], n["KupP"], n["CcP"] = x("BTM-01"), f'{t["BTM-01"]["value"]:.2f}', f'{t["BTM-02"]["value"]:.4f}'
    n["KupXb"], n["KupPb"], n["CcPb"] = x("BTM-03"), f'{t["BTM-03"]["value"]:.2f}', f'{t["BTM-04"]["value"]:.4f}'
    n["Pairs"], n["ZoneX"], n["Zone"] = t["BTM-02"]["note"].split()[-1], f'{t["BTM-05"]["value"]:.0f}', t["BTM-05"]["note"].split()[-1].capitalize()
    n["Ztwo"] = f'${t["BTM-06"]["value"]:.2f}$'
    n["NullX"], n["NullP"], n["NullCcP"], n["NullZone"] = x("BTN-01"), f'{t["BTN-01"]["value"]:.2f}', f'{t["BTN-02"]["value"]:.2f}', f'{t["BTN-05"]["value"]:.0f}'
    n["NullZtwo"], n["SeedX"], n["SeedP"] = f'${t["BTN-06"]["value"]:.2f}$', x("BTD-01"), sci(t["BTD-01"]["value"])
    zx = int(t["BTM-05"]["value"])
    n["VarMult"] = f"{([3] * 5 + [3.4, 3.5, 3.65, 3.75, 3.85, 4])[min(zx, 10)]:.2f}"
    n["Spearman"], n["Ks"], n["PlResid"] = f'{t["PLE-02"]["value"]:.4f}', f'{t["PLE-03"]["value"]:.3f}', pct(t["PLE-01"]["value"], 1)

    n["Quad"], n["DvErr"] = sci(t["PRC-01"]["value"]), sci(t["GRK-01"]["value"])
    n["IsEc"], n["IsIrc"] = f'{t["CRD-01"]["value"]:.1f}', f'{t["CRD-10"]["value"]:.1f}'
    n["ElEc"], n["ElIrc"] = f'{t["CRD-02"]["value"]:.1f}', f'{t["CRD-11"]["value"]:.1f}'
    n["VrEc"], n["VrIrc"] = f'{t["CRD-05"]["value"]:.0f}', f'{t["CRD-14"]["value"]:.0f}'
    n["SeEc"], n["SeIrc"] = t["CRD-06"]["note"].split()[-1], t["CRD-15"]["note"].split()[-1]
    n["BenchA"], n["BenchB"], n["BenchC"] = (pct(bench[k]["gap"], 1) for k in (75, 300, 1200))
    n["StrGfc"], n["StrCovid"] = f'{t["STR-01"]["value"]:.2f}', f'{t["STR-02"]["value"]:.2f}'
    n["VarComon"] = m(cls["comonotone", 10]["var_9900"], 1)

    pf = json.loads((ROOT / "data/v1/portfolio.json").read_text())
    iss = {i["id"]: i for i in pf["issuers"]}
    n["Positions"], n["Issuers"] = len(pf["positions"]), len(iss)
    share = {}
    for r in read(run / "credit_contrib.csv"):
        share.setdefault((r["measure"], "gaussian"), {})[r["issuer"]] = r["es_9990"]
    for r in read(supplement / "copula_contrib.csv"):
        if r["copula"] == "student_t4":
            share.setdefault((r["measure"], "student_t4"), {})[r["issuer"]] = r["es_9990"]
    rank = lambda k: sorted(share[k], key=lambda i: -share[k][i])
    frac = lambda k, names: sum(share[k][i] for i in names) / sum(share[k].values())
    ge, te, gi = ("EC", "gaussian"), ("EC", "student_t4"), ("IRC", "gaussian")
    n["TopTwo"], n["TopTwoT"], n["TopA"], n["TopB"] = pct(frac(ge, rank(ge)[:2])), pct(frac(te, rank(te)[:2])), *rank(ge)[:2]
    n["IrcTopThree"], n["IrcNames"] = pct(frac(gi, rank(gi)[:3])), ", ".join(rank(gi)[:3])
    net = {}
    for p in pf["positions"]:
        if p["type"] in ("BOND", "CDS"):
            net[p["issuer"]] = net.get(p["issuer"], 0) + (p["notional"] if p["type"] == "BOND" else -p["notional"])
    # must match the red column of the monitoring table in the memo
    red = [name for name, hit in (
        ("exceptions", zx >= 10), ("conditional coverage", t["BTM-02"]["value"] < 0.01), ("the ES statistic", t["BTM-06"]["value"] < -1.8),
        ("P\\&L attribution", t["PLE-02"]["value"] < 0.7), ("the copula ratio", t["CRD-07"]["value"] > 1.6),
        ("name concentration", frac(ge, rank(ge)[:2]) > 0.7), ("the reported error", max(t["CRD-06"]["value"], t["CRD-15"]["value"]) > 0.35)) if hit]
    n["RedNow"] = " and ".join(red) if len(red) < 3 else ", ".join(red)
    if not red:
        n["RedNow"] = "none"
    table = " \\\\\n".join(f'{i} & {iss[i]["rating"]} & {iss[i]["sector"]} & {m(net[i], 0)} & {pct(frac(ge, [i]), 1)} & {pct(frac(te, [i]), 1)}' for i in rank(ge)[:5])

    bt = [r for r in read(run / "backtest.csv") if r["history"] == "main"]
    line = "".join(f"({k},{-r['var_9900'] / 1e6:.2f})" for k, r in enumerate(bt) if k % 8 == 0)
    pnl = "".join(f"({k},{r['pnl'] / 1e6:.2f})" for k, r in enumerate(bt) if k % 4 == 0)
    exc = "".join(f"({k},{r['pnl'] / 1e6:.2f})" for k, r in enumerate(bt) if -r["pnl"] > r["var_9900"])
    curves = {}
    summ = {(r["measure"], r["copula"]): r for r in read(supplement / "copula_summary.csv")}
    for cop in ("gaussian", "student_t4"):
        h, s = [r for r in read(supplement / "copula_hist.csv") if r["measure"] == "EC" and r["copula"] == cop], summ["EC", cop]
        run_sum, pts = s["above"], []
        for r in reversed(h):
            run_sum += r["count"]
            p = run_sum / s["n"]
            if r["bin_lo"] >= 0 and p >= 3e-5 and (r["bin_lo"] / 2e6) % 2 == 0 and r["bin_lo"] <= 2e8:
                pts.append(f"({r['bin_lo'] / 1e6:.0f},{p:.2e})")
        curves[cop] = "".join(reversed(pts))

    out = [BEGIN, f"% source: {source}. Edit the text below the block, never the block.",
           f"\\newif\\ifenginerun \\enginerun{'true' if source == 'run' else 'false'}"]
    out += [f"\\newcommand{{\\n{k}}}{{{v}}}" for k, v in n.items()]
    out += [f"\\newcommand{{\\tNames}}{{{table}}}"]
    out += [f"\\newcommand{{\\d{k}}}{{{v}}}" for k, v in
            (("Limit", line), ("Pnl", pnl), ("Exceptions", exc), ("Gauss", curves["gaussian"]), ("Student", curves["student_t4"]))]
    return "\n".join(out + [END]), n


def readme(n, bench, source):
    plain = lambda k: str(n[k]).replace("\\%", "%").replace("$", "")
    timed = lambda k: bench.get(k) or "*to be measured*"
    here = "C++ engine run" if source == "run" else "reference results"
    rows = [
        ("**Engineering**", "", ""),
        ("Economic capital simulation", f"{plain('PathsNaive')} plain or {plain('PathsIs')} importance-sampled paths per second", "engine/results/throughput.csv"),
        ("VaR and ES, 500 full revaluations of the trading book", f"{plain('VarMs')} ms on one thread", "engine/results/latency.csv, median"),
        ("Backtest, 1,000 days of 500 revaluations", f"{plain('Bt')} s, {plain('BtSpeed')} valuations per second", "engine/results/throughput.csv"),
        ("Thread scaling", f"{plain('Speedup')}x on {plain('Threads')} threads, same output bytes", "engine/results/throughput.csv"),
        ("Variance cut by importance sampling, 99.9% loss", f"{plain('VrEcBig')}x for EC and {plain('VrIrcBig')}x for IRC at equal paths; {plain('VrEcTime')}x and {plain('VrIrcTime')}x at equal computing time", "engine/results/variance_reduction.csv, 1,024 runs"),
        ("Full credit run, 10 simulations", timed("credit_run"), "`veririsk credit`, wall time"),
        ("`make reproduce` from a clean copy", timed("reproduce_time"), "`time make reproduce`"),
        ("Agreement of three separate programs", f"engine within tolerance on all its files; challenger on {plain('Cells')} values in {plain('Files')} files", "`mrm compare`, docs/figures/data/replication.json"),
        ("Closed-form bond and CDS prices", "largest error " + plain("Quad").replace("\\times10^{", "e").replace("}", "") + " against quadrature", "PRC-01, per unit notional"),
        ("Validation suite", f"{plain('TestCount')} tests, {plain('IntegrityFailed')} integrity failures, {plain('Findings')} findings", "validation.json"),
        ("**Risk**", "", ""),
        ("10-day VaR, 99%, trading book", f"${plain('VarTen')}m (95% interval {plain('VarTenLo')} to {plain('VarTenHi')})", "market_risk.csv"),
        ("The same by 1-day x sqrt(10)", f"${plain('VarRoot')}m, {plain('VarRootGap')} {plain('RootVarDir')}; for ES {plain('EsRootGap')} {plain('RootEsDir')}", "market_risk.csv"),
        ("Economic capital, 99.9%, one year", f"${plain('EcCap')}m, or ${plain('CapTen')}m to ${plain('CapThree')}m under a Student-t copula with 10 to 3 degrees of freedom", "credit.csv, copula_uplift.csv"),
        ("Incremental risk charge", f"${plain('IrcCap')}m simulated, ${plain('IrcEx')}m by the exact method; ${plain('IrcExT')}m with a Student-t copula", "credit.csv, fourier_vs_simulation.csv"),
        ("Share of the capital tail in two names", f"{plain('TopTwo')}, or {plain('TopTwoT')} with a Student-t copula", "credit_contrib.csv, supplement"),
        ("99% VaR backtest, 1,000 days", f"{plain('KupX')} exceptions, 10 expected, but clustered (p = {plain('CcP')})", "BTM-01, BTM-02"),
        ("Basel traffic light, 250 days", f"{plain('Zone')}, {plain('ZoneX')} exceptions", "BTM-05"),
    ]
    body = "\n".join(f"| {a} | {b} | {c} |" for a, b, c in rows)
    return f"{MD_BEGIN}\n| | Result | Where it comes from |\n| --- | --- | --- |\n{body}\n\nRisk numbers: {here}. Engine speeds: {plain('Cpu')}, {plain('Threads')} threads, a shared virtual machine whose speed varied by up to 40%.\n{MD_END}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=Path, default=GOLDEN)
    ap.add_argument("--validation", type=Path, default=GOLDEN / "validation.json")
    ap.add_argument("--supplement", type=Path, default=ROOT / "dashboard/supplement")
    ap.add_argument("--challenger", type=Path, default=ROOT / "docs/figures/data")
    ap.add_argument("--speeds", type=Path, default=ROOT / "engine/results")
    ap.add_argument("--tex", type=Path, default=ROOT / "docs/mrm_report.tex")
    ap.add_argument("--readme", type=Path, default=ROOT / "README.md")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    source = "golden" if a.run.resolve() == GOLDEN.resolve() else "run"
    block, n = build(a.run, a.validation, a.supplement, a.challenger, a.speeds, source)
    bench = json.loads((ROOT / "docs/benchmarks.json").read_text())
    for path, first, last, new_block in ((a.tex, BEGIN, END, block), (a.readme, MD_BEGIN, MD_END, readme(n, bench, source))):
        text = path.read_text()
        if text.count(first) != 1 or text.count(last) != 1:
            sys.exit(f"{path}: generated block not found")
        new = text.split(first)[0] + new_block + text.split(last)[1]
        if a.check and new != text:
            sys.exit(f"{path} is out of date: run python docs/make_numbers.py")
        if new != text:
            path.write_text(new)
        print(f"{path.name}: numbers from {source}{'' if new != text else ', already current'}")


if __name__ == "__main__":
    main()
