#!/usr/bin/env python3
"""Refresh dashboard/data from a set of results. Copies files; calculates nothing.

  python dashboard/publish.py                          reference results (docs/contract/golden)
  python dashboard/publish.py --run out/run --validation out/validation.json   an engine run

The page itself needs no build. This writes data/<files>, data/manifest.json (where they came
from, with SHA-256) and data/bundle.js (the same bytes for opening index.html from disk).
Exits 1, and writes nothing, if a supplement curve misses the contract number it must hit.
Standard library only.
"""
import argparse, csv, hashlib, io, json, math, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUN = ["market_risk.csv", "scenarios.csv", "backtest.csv", "credit.csv", "credit_contrib.csv",
       "class_corr_stress.csv", "stress_positions.csv", "ladder.csv"]
CHALLENGER = ["fourier_vs_simulation.csv", "copula_uplift.csv"]
EXTRA = ["copula_hist.csv", "copula_summary.csv", "copula_contrib.csv", "class_corr_grid.csv", "credit_corr_grid.csv"]


def rows(text):
    return list(csv.DictReader(io.StringIO(text)))


def anchors(t, hist):
    """Every supplement run or curve shares at least one number with the contract files."""
    key = lambda name, *cols: {tuple(r[c] for c in cols): r for r in rows(t[name])}
    credit = key("credit.csv", "measure", "copula", "scenario", "method")
    for r in rows(t["copula_summary.csv"]):
        ref = credit[r["measure"], r["copula"], "base", "naive"]
        for col in ("var_9990", "es_9990", "mean_loss"):
            yield f'{r["measure"]} {r["copula"]} {col}', float(r[col]), float(ref[col])
    ours = key("copula_hist.csv", "measure", "copula", "bin_lo")
    for r in hist:
        yield f'{r["measure"]} histogram at {r["bin_lo"]}', float(ours[r["measure"], "gaussian", r["bin_lo"]]["count"]), float(r["count"])
    for r in rows(t["credit_corr_grid.csv"]):
        if float(r["lambda"]) == 0:
            yield f'{r["measure"]} correlation curve at 0', float(r["var_9990"]), float(credit[r["measure"], "gaussian", "base", "is"]["var_9990"])
    ends = key("class_corr_stress.csv", "scenario", "horizon")
    for r in rows(t["class_corr_grid.csv"]):
        end = {0.0: "none", 1.0: "comonotone"}.get(float(r["lambda"]))
        for col in ("var_9900", "es_9750") if end else ():
            yield f'class correlation {r["horizon"]}-day {end} {col}', float(r[col]), float(ends[end, r["horizon"]][col])


def main():
    ap = argparse.ArgumentParser()
    golden = ROOT / "docs/contract/golden"
    ap.add_argument("--run", type=Path, default=golden)
    ap.add_argument("--validation", type=Path, default=golden / "validation.json")
    ap.add_argument("--data", type=Path, default=ROOT / "data/v1")
    ap.add_argument("--supplement", type=Path, default=ROOT / "dashboard/supplement")
    ap.add_argument("--challenger", type=Path, default=ROOT / "docs/figures/data")
    ap.add_argument("--out", type=Path, default=ROOT / "dashboard/data")
    a = ap.parse_args()

    t = {n: (a.run / n).read_text() for n in RUN}
    t |= {n: (a.supplement / n).read_text() for n in EXTRA}
    t |= {n: (a.challenger / n).read_text() for n in CHALLENGER}
    t |= {"validation.json": a.validation.read_text(), "portfolio.json": (a.data / "portfolio.json").read_text()}
    for n in RUN + EXTRA + CHALLENGER:
        for r in rows(t[n]):
            for col, v in r.items():
                if col != "df" and v.lower() in ("nan", "inf", "-inf"):   # df = inf is the Gaussian row
                    sys.exit(f"{n}: {col} is {v}")
    checks = list(anchors(t, rows((a.run / "credit_hist.csv").read_text())))
    bad = [c for c in checks if not math.isclose(c[1], c[2], rel_tol=1e-7, abs_tol=1e-3)]
    for name, got, want in bad:
        print(f"anchor missed: {name}: supplement {got!r}, contract {want!r}", file=sys.stderr)
    if bad:
        sys.exit("dashboard/supplement does not belong to these results: run make supplement")

    source = "golden" if a.run.resolve() == golden.resolve() else "run"
    manifest = {"schema": "veririsk.dashboard/1", "source": source,
                "asof": json.loads((a.data / "market.json").read_text())["asof"],
                "files": {n: hashlib.sha256(t[n].encode()).hexdigest() for n in sorted(t)}}
    t["manifest.json"] = json.dumps(manifest, indent=1) + "\n"
    a.out.mkdir(parents=True, exist_ok=True)
    bundle = json.dumps(t, ensure_ascii=True, sort_keys=True).replace("</", "<\\/")
    for n, text in {**t, "bundle.js": f"window.VERIRISK_BUNDLE = {bundle};\n"}.items():
        (a.out / n).write_text(text)
    print(f"dashboard/data: {len(t)} files from {source}, {len(checks)} anchors agree")


if __name__ == "__main__":
    main()
