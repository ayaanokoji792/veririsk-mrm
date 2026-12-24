"""Charts for docs/figures. They read the tables that `mrm challenge` wrote and compute no risk number."""
from __future__ import annotations

from datetime import date
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from .contract import column, load_json, read_csv  # noqa: E402

BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RED, INK, SOFT, GRID, MID = "#dc3c3d", "#191919", "#666666", "#e4e4e4", "#efefef"
DPI = 300

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": SOFT, "text.color": INK,
    "xtick.color": SOFT, "ytick.color": SOFT, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "legend.frameon": False, "lines.solid_capstyle": "round", "svg.hashsalt": "mrm"})


def _save(fig, out, name, title, sub):
    fig.suptitle(title, x=0.012, y=0.985, ha="left", va="top", fontsize=13, fontweight="bold")
    h = fig.get_figheight()
    fig.text(0.012, 1 - 0.40 / h, sub, ha="left", va="top", fontsize=9, color=SOFT)
    fig.savefig(Path(out) / f"{name}.png", dpi=DPI, facecolor="white", metadata={"Software": None})
    plt.close(fig)


def backtest(tables, run, out):
    rep = load_json(Path(tables) / "backtests.json")["histories"]
    rows = read_csv(Path(run) / "backtest.csv")
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.4), sharex=True, sharey=True)
    names = {"main": "Main history: volatility switches between calm and stress",
             "null": "Null history: the regime switch is off, so the model is right by construction"}
    for ax, w in zip(axes, ("main", "null")):
        q = [r for r in rows if r["history"] == w]
        t = np.array([date.fromisoformat(r["next_date"]) for r in q])
        loss, v, e = -column(q, "pnl") / 1e6, column(q, "var_9900") / 1e6, column(q, "es_9750") / 1e6
        hit = loss > v
        ax.vlines(t, 0, loss, color="#b9b9b9", lw=0.6, zorder=1)
        ax.plot(t, v, color=BLUE, lw=1.8, label="99% 1-day VaR")
        ax.plot(t, e, color=ORANGE, lw=1.4, label="97.5% 1-day ES")
        ax.scatter(t[hit], loss[hit], s=42, color=RED, edgecolor="white", linewidth=1.2, zorder=4, label="Exception: loss above 99% VaR")
        r, tl = rep[w]["var_9900"], rep[w]["traffic_light"]
        ax.axvspan(t[-tl["days"]], t[-1], color=SOFT, alpha=0.06, lw=0)
        ax.set_title(f"{names[w]}\n{r['exceptions']} exceptions in {len(q):,} days (10 expected). Kupiec p = {r['p_pof_exact']:.2f}, "
                     f"conditional coverage p = {r['p_cc_simulated']:.4f}", fontsize=9.5)
        ax.text(t[-tl["days"] // 2], 0.02, f"last 250 days: {tl['exceptions']} exceptions, {tl['zone']} zone", ha="center", va="bottom",
                fontsize=8.5, color=INK, transform=ax.get_xaxis_transform())
        ax.set_ylabel("Loss, USD millions")
        ax.axhline(0, color=SOFT, lw=0.8)
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    axes[1].xaxis.set_major_locator(mdates.YearLocator())
    fig.subplots_adjust(left=0.07, right=0.985, top=0.815, bottom=0.05, hspace=0.30)
    h = [Line2D([], [], color=BLUE, lw=2), Line2D([], [], color=ORANGE, lw=2),
         Line2D([], [], color=RED, marker="o", ls="", ms=6), Line2D([], [], color="#b9b9b9", lw=1.5)]
    fig.legend(h, ["99% 1-day VaR", "97.5% 1-day ES", "Exception: loss above 99% VaR", "Daily loss"], ncol=4, loc="upper left",
               bbox_to_anchor=(0.005, 0.915), fontsize=8.5)
    _save(fig, out, "var_es_backtest", "The number of VaR exceptions is right, but they arrive in clusters",
          "Trading book, plain historical simulation with a 500-day window. Synthetic data.")


def distribution(tables, run, out):
    r = [x for x in read_csv(Path(tables) / "loss_distribution.csv") if x["measure"] == "EC"]
    up = read_csv(Path(tables) / "copula_uplift.csv")
    x = column(r, "loss") / 1e6
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.45, 1]})
    q = {k: float(next(u for u in up if u["measure"] == "EC" and u["df"] == k)["var_9990"]) / 1e6 for k in ("inf", "4", "10")}
    for key, k, c, label in (("gaussian", "inf", BLUE, "Gaussian"), ("t10", "10", AQUA, "Student-t, 10 df"), ("t4", "4", ORANGE, "Student-t, 4 df")):
        a.semilogy(x, column(r, f"tail_{key}"), color=c, lw=2, label=label)
        a.scatter([q[k]], [1e-3], s=48, color=c, edgecolor="white", linewidth=1.4, zorder=5)
    a.axhline(1e-3, color=SOFT, lw=1.2, ls=(0, (5, 3)))
    a.text(208, 1.12e-3, "0.1% tail", ha="right", va="bottom", fontsize=8.5, color=SOFT)
    a.set_xlim(-10, 210); a.set_ylim(1e-5, 1.2)
    for k, dx, dy in (("inf", -44, -34), ("4", 12, 14)):
        a.annotate(f"{q[k]:.1f}m", (q[k], 1e-3), xytext=(dx, dy), textcoords="offset points", fontsize=9, fontweight="bold",
                   arrowprops=dict(arrowstyle="-", color=SOFT, lw=0.7))
    a.set_xlabel("One-year credit loss, USD millions"); a.set_ylabel("Probability of a larger loss (log scale)")
    a.set_title("Economic capital book: loss distribution"); a.legend(loc="upper right", fontsize=8.5)
    for ms, c, col, label in (("EC", BLUE, "uplift_capital", "Economic capital"), ("IRC", ORANGE, "uplift_var", "IRC")):
        u = [z for z in up if z["measure"] == ms and z["df"] != "inf"]
        d, y = np.array([float(z["df"]) for z in u]), 100 * column(u, col)
        b.plot(d, y, color=c, lw=2, marker="o", ms=6, mec="white", mew=1.2, label=label)
        i = list(d).index(4)
        b.annotate(f"+{y[i]:.0f}%", (d[i], y[i]), xytext=(9, 4) if ms == "EC" else (-34, -10), textcoords="offset points", fontsize=9, fontweight="bold")
    b.set_xscale("log"); b.set_xticks([3, 4, 6, 10, 20, 50, 100], ["3", "4", "6", "10", "20", "50", "100"]); b.minorticks_off()
    b.set_ylim(0, None); b.set_xlabel("Degrees of freedom of the Student-t copula (log scale)"); b.set_ylabel("Increase over Gaussian, %")
    b.set_title("Uplift by degrees of freedom"); b.legend(loc="upper right", fontsize=8.5)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.80, bottom=0.11, wspace=0.22)
    _save(fig, out, "loss_distribution_copula", f"Tail dependence raises economic capital by about "
          f"{100 * float(next(u for u in up if u['measure'] == 'EC' and u['df'] == '4')['uplift_capital']):.0f}% at 4 degrees of freedom",
          "Same default probabilities and correlations in every curve; only the joint tail changes. Computed by Fourier inversion, no simulated losses.")


def waterfall(tables, run, out):
    r = [x for x in read_csv(Path(tables) / "concentration.csv") if x["measure"] == "EC"]
    info = load_json(Path(tables) / "concentration.json")["EC"]
    m = {x["issuer"]: float(x["fourier_es"]) / 1e6 for x in r}
    top = sorted(m, key=m.get, reverse=True)[:6]
    rest = [k for k in m if k not in top]
    steps = [(k, m[k]) for k in top] + [(f"{sum(m[k] > 0 for k in rest)} other\nissuers", sum(m[k] for k in rest if m[k] > 0)),
                                       (f"{sum(m[k] <= 0 for k in rest)} net\nhedges", sum(m[k] for k in rest if m[k] <= 0))]
    es, q, el = info["es_9990"] / 1e6, info["var_9990"] / 1e6, info["el"] / 1e6
    fig, ax = plt.subplots(figsize=(11, 5.6))
    labels, level = [], 0.0
    bars = [(n, level_, v, BLUE if n in info["names"] else "#9dc8f7") for n, v, level_ in _running(steps)]
    bars += [("Expected\nshortfall", 0.0, es, SOFT), ("ES beyond\nVaR", es, q - es, "#c9c9c9"), ("Expected\nloss", q, -el, "#c9c9c9"),
             ("Economic\ncapital", 0.0, q - el, SOFT)]
    for i, (n, base, v, c) in enumerate(bars):
        ax.bar(i, v, bottom=base, width=0.56, color=c, lw=0)
        ax.text(i, max(base, base + v) + 1.0, f"{v:+.1f}" if c != SOFT else f"{v:.1f}", ha="center", va="bottom", fontsize=9,
                fontweight="bold" if c in (BLUE, SOFT) else "normal")
        if i + 1 < len(bars):
            y = base + v if c != SOFT or n.startswith("Expected") else None
            if y is not None:
                ax.plot([i + 0.28, i + 0.72], [y, y], color=SOFT, lw=0.8)
        labels.append(n)
    ax.set_xticks(range(len(bars)), labels, fontsize=8.5); ax.grid(axis="x", visible=False)
    ax.set_ylabel("USD millions"); ax.set_ylim(0, es * 1.14)
    names = " and ".join(info["names"][::-1])
    fig.subplots_adjust(left=0.06, right=0.985, top=0.85, bottom=0.12)
    _save(fig, out, "concentration_waterfall", f"Two issuers make up {100 * info['fourier_share_of_es']:.0f}% of the economic capital tail",
          f"Contribution of each issuer to the 99.9% expected shortfall. Without {names}, economic capital falls from "
          f"{q - el:.1f}m to {info['without_both']['economic_capital'] / 1e6:.1f}m.")


def _running(steps):
    level = 0.0
    for n, v in steps:
        yield n, v, level
        level += v


def convergence(tables, run, out):
    info = load_json(Path(tables) / "convergence.json")
    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
    for ax, ms, label in zip(axes, ("EC", "IRC"), ("99.9% loss, economic capital", "99.9% loss, IRC")):
        c, n = info[ms], np.array(info[ms]["n"])
        for key, col, name in (("naive", ORANGE, "Naive Monte Carlo"), ("shift_only", AQUA, "Factor shift only"), ("is", BLUE, "Shift and tilt (the model)")):
            y = np.array(c[key]["realised_sd"]) / 1e6
            ax.loglog(n, y, color=col, lw=2, marker="o", ms=7, mec="white", mew=1.4, label=name, zorder=3)
            if "mean_reported_se" in c[key]:
                ax.loglog(n, np.array(c[key]["mean_reported_se"]) / 1e6, color=col, lw=0, marker="_", ms=14, mew=2, zorder=4)
            if key != "shift_only":
                ax.loglog(n, y[0] * (n / n[0])**-0.5, color=SOFT, lw=1.2, ls=(0, (5, 3)), zorder=1)
        ax.set_xticks(n, [f"{v:,}" for v in n]); ax.minorticks_off()
        ax.set_yticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.set_xlabel("Simulated paths")
        ax.set_title(f"{label}\nVariance {c['variance_reduction_mean']:.0f}x lower; slopes {c['naive']['slope']:.2f} and {c['is']['slope']:.2f}")
    axes[0].set_ylabel("Standard error of the estimate, USD millions")
    h = [Line2D([], [], color=c, lw=2, marker="o", mec="white", ms=7) for c in (ORANGE, AQUA, BLUE)]
    h += [Line2D([], [], color=SOFT, marker="_", lw=0, ms=12, mew=2), Line2D([], [], color=SOFT, lw=1.2, ls=(0, (5, 3)))]
    fig.legend(h, ["Naive Monte Carlo", "Factor shift only", "Shift and tilt (the model)", "Error the run reports about itself", "1/√n reference"],
               ncol=5, loc="upper left", bbox_to_anchor=(0.005, 0.90), fontsize=8.5)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.735, bottom=0.11, wspace=0.08)
    _save(fig, out, "convergence_error", "Importance sampling cuts the error, and only because it tilts single names",
          "Dots: spread of the estimate across 48 independent replications.")


def heatmap(tables, run, out):
    r = read_csv(Path(tables) / "stress_scenarios.csv")
    t = [x for x in r if x["book"] == "trading"]
    bk = {x["scenario"]: x for x in r if x["book"] == "banking"}
    cols = ["ir", "cr", "eq", "vol", "basis", "cross", "total"]
    M = np.array([[float(x[c]) for c in cols] + [float(bk[x["scenario"]]["total"])] for x in t]) / 1e6
    cmap = LinearSegmentedColormap.from_list("d", [RED, "#f3a9a0", MID, "#9dc8f7", "#1757ac"])
    norm = SymLogNorm(linthresh=5, linscale=0.8, vmin=-75, vmax=75, base=10)
    fig, ax = plt.subplots(figsize=(11, 7.2))
    xs = [0, 1, 2, 3, 4, 5, 6.25, 7.5]
    y, ys, prev, groups = 0.0, [], None, {}
    for x in t:
        y += 0.45 if prev and x["group"] != prev else 0.0
        prev = x["group"]
        groups.setdefault(prev, []).append(y); ys.append(y); y += 1
    for i, yy in enumerate(ys):
        for j, xx in enumerate(xs):
            v = M[i, j]
            zero = abs(v) < 0.005
            c = "#fafafa" if zero else cmap(norm(v))
            ax.add_patch(plt.Rectangle((xx + 0.02, yy + 0.03), 0.96, 0.94, color=c, lw=0))
            lum = 0.2126 * matplotlib.colors.to_rgb(c)[0] + 0.7152 * matplotlib.colors.to_rgb(c)[1] + 0.0722 * matplotlib.colors.to_rgb(c)[2]
            ax.text(xx + 0.5, yy + 0.5, "0" if zero else f"{v:+.1f}", ha="center", va="center", fontsize=8.5,
                    color="#b0b0b0" if zero else "white" if lum < 0.45 else INK, fontweight="bold" if j >= 6 else "normal")
    ax.set_xlim(-0.05, 8.55); ax.set_ylim(y + 0.05, -0.05); ax.grid(False)
    ax.set_xticks([v + 0.5 for v in xs], ["Rates", "Spreads", "Equity", "Vol", "Bond basis", "Interaction", "Trading\nbook total", "Banking\nbook total"])
    ax.xaxis.tick_top(); ax.tick_params(length=0)
    ax.set_yticks([v + 0.5 for v in ys], [x["label"].replace(";", ",") for x in t], fontsize=8.5, color=INK)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.subplots_adjust(left=0.375, right=0.985, top=0.835, bottom=0.03)
    for g, v in groups.items():
        fig.text(0.012, ax.transData.transform((0, (v[0] + v[-1] + 1) / 2))[1] / fig.bbox.height, g.replace(" (contract)", ""), ha="left", va="center",
                 fontsize=9, color=SOFT, fontweight="bold")
    _save(fig, out, "stress_heatmap", "A 2008-style crisis costs the trading book about "
          f"{-M[[x['scenario'] for x in t].index('gfc_2008'), 6]:.0f}m; no single-driver shock comes close",
          "P&L in USD millions. Class columns move one risk class alone; interaction is what appears only when they move together.\n"
          "Red is a loss, blue a gain. Shocks are stylised, not taken from market data.")


FIGURES = {"backtest": backtest, "distribution": distribution, "waterfall": waterfall, "convergence": convergence, "heatmap": heatmap}


def draw_all(tables, run, out, only=None):
    Path(out).mkdir(parents=True, exist_ok=True)
    for name, f in FIGURES.items():
        if only is None or name in only:
            f(tables, run, out)
            print(f"drew {name}")
