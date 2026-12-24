"""Extra stress scenarios that stress.json does not hold: single-driver shocks and one joint shock.

stress.json is frozen and holds the two crises. These shocks are authored here, stylised, and not
taken from market data. The single-driver ones say which exposure hurts; the joint ones say whether
the exposures still offset each other when they move together.
"""
from __future__ import annotations

import numpy as np

from .contract import CLASSES, Data
from .market import stressed_state
from .reprice import Book

TWIST_PIVOT = 5.0


def _twist(tenors, bp):
    """bp at 30 years, -bp at 3 months, zero at the 5-year pivot, linear in ln(T) on each side."""
    x = np.log(np.asarray(tenors, float) / TWIST_PIVOT)
    return np.where(x < 0, x / -x[0], x / x[-1]) * bp * 1e-4


def library(data: Data) -> list[dict]:
    ot = data.market["ois"]["tenors"]
    p = lambda bp: np.full(len(ot), bp * 1e-4)
    row = lambda id, group, label, **kw: {"id": id, "group": group, "label": label, **kw}
    out = [row(f"parallel_{bp:+d}", "Parallel shift", f"Rates {bp:+d} bp", ois=p(bp)) for bp in (-200, -100, 100, 200)]
    out += [row("steepener_75", "Curve twist", "Steepener, 75 bp around 5y", ois=_twist(ot, 75)),
            row("flattener_75", "Curve twist", "Flattener, 75 bp around 5y", ois=_twist(ot, -75)),
            row("spread_x1.5", "Spread widening", "Spreads x 1.5", cr_mult=1.5),
            row("spread_x2", "Spread widening", "Spreads x 2", cr_mult=2.0),
            row("spread_+100", "Spread widening", "Spreads +100 bp, all ratings", cr_add=0.01),
            row("vol_+10", "Vol spike", "Vol +10 points", iv_add=0.10),
            row("vol_x2", "Vol spike", "Vol x 2", iv_mult=2.0),
            row("crash_vol", "Vol spike", "Equity -25% with vol x 1.75", eq_mult=0.75, iv_mult=1.75),
            row("hedge_failure", "Correlation breakdown", "All classes fall together",
                ois=p(150), cr_mult=1.75, eq_mult=0.80, iv_mult=1.5)]
    return out


def state(data: Data, sc: dict) -> np.ndarray:
    x, s = data.x0.copy(), data.slices
    x[s["ir"]] += sc.get("ois", 0.0)
    x[s["cr"]] = x[s["cr"]] * sc.get("cr_mult", 1.0) + sc.get("cr_add", 0.0)
    x[s["eq"]] *= sc.get("eq_mult", 1.0)
    x[s["vol"]] = x[s["vol"]] * sc.get("iv_mult", 1.0) + sc.get("iv_add", 0.0)
    return x


def revalue(data: Data, book: Book) -> list[dict]:
    """P&L by risk class (one class moves at a time), basis, interaction and total, for each book."""
    base = book.pv(data.x0)[0]
    cases = [(sc, state(data, sc), 0.0) for sc in library(data)]
    names = {"gfc_2008": "2008-style crisis", "covid_2020": "2020-style crisis"}
    cases += [({"id": sc["id"], "group": "Crisis replay (contract)", "label": names.get(sc["id"], sc["id"])},
               stressed_state(data, sc), sc["market"]["bond_basis_add_bp"]) for sc in data.stress["scenarios"]]
    rows = []
    for sc, x, basis in cases:
        parts = {}
        for c in CLASSES:
            y = data.x0.copy()
            y[data.slices[c]] = x[data.slices[c]]
            parts[c] = book.pv(y)[0] - base
        parts["basis"] = book.pv(data.x0, basis_add_bp=basis)[0] - base
        total = book.pv(x, basis_add_bp=basis)[0] - base
        parts["cross"] = total - sum(parts.values())
        parts["total"] = total
        for b in ("trading", "banking"):
            k = book.books == b
            rows.append({"scenario": sc["id"], "group": sc["group"], "label": sc["label"].replace(",", ";"), "book": b,
                         **{n: float(v[k].sum()) for n, v in parts.items()}})
    return rows
