"""Loading, CSV conventions, schema checks and the semantic rules of SPEC section 2."""
from __future__ import annotations

import json
import math
import re
from datetime import date
from pathlib import Path

import numpy as np

RATINGS = ["AAA", "AA", "A", "BBB", "BB", "B", "CCC"]
STATES = RATINGS + ["D"]
CLASSES = ["ir", "cr", "eq", "vol"]


class ContractError(ValueError):
    """Malformed input: exit code 2."""


class NumericalError(ArithmeticError):
    """NaN or infinity where a number is required: exit code 3."""


# ---------------------------------------------------------------- files
def load_json(path) -> dict:
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError) as e:
        raise ContractError(f"{path}: {e}") from e


def fmt(v) -> str:
    """Shortest text that reads back to the same double. Refuses NaN and infinity."""
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        if not math.isfinite(v):
            raise NumericalError("NaN or infinity in output")
        return repr(float(v))
    return str(v)


def write_csv(path, header: list[str], rows) -> None:
    text = [",".join(header)]
    text += [",".join(fmt(v) for v in r) for r in rows]
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_bytes(("\n".join(text) + "\n").encode("ascii"))


def dump_json(path, obj) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    try:
        text = json.dumps(obj, indent=1, allow_nan=False)
    except ValueError as e:
        raise NumericalError(str(e)) from e
    Path(path).write_text(text + "\n")


def read_csv(path) -> list[dict[str, str]]:
    try:
        lines = Path(path).read_text("ascii").splitlines()
    except (OSError, UnicodeDecodeError) as e:
        raise ContractError(f"{path}: {e}") from e
    if not lines:
        raise ContractError(f"{path}: empty")
    head = lines[0].split(",")
    out = []
    for n, line in enumerate(lines[1:], 2):
        cells = line.split(",")
        if len(cells) != len(head):
            raise ContractError(f"{path}:{n}: {len(cells)} cells, header has {len(head)}")
        out.append(dict(zip(head, cells)))
    return out


def column(rows, name) -> np.ndarray:
    return np.array([float(r[name]) for r in rows])


# ---------------------------------------------------------------- market state
def factor_names(market: dict) -> list[str]:
    """The 129 market factors, in the order of the header of history.csv."""
    names = [f"ois:{t:g}" for t in market["ois"]["tenors"]]
    names += [f"cr:{r}:{t:g}" for r in RATINGS for t in market["credit"]["tenors"]]
    names += [f"eq:{e['id']}" for e in market["equity"]]
    for e in market["equity"]:
        names += [f"iv:{e['id']}:{t:g}:{k:g}" for t in e["vol"]["expiries"] for k in e["vol"]["logm"]]
    return names


def state_vector(market: dict) -> np.ndarray:
    x = list(market["ois"]["zero"])
    x += [s for r in RATINGS for s in market["credit"]["spread"][r]]
    x += [e["spot"] for e in market["equity"]]
    x += [v for e in market["equity"] for row in e["vol"]["sigma"] for v in row]
    return np.array(x, float)


def class_slices(names: list[str]) -> dict[str, slice]:
    out = {}
    for cls, prefix in zip(CLASSES, ["ois:", "cr:", "eq:", "iv:"]):
        idx = [i for i, n in enumerate(names) if n.startswith(prefix)]
        out[cls] = slice(idx[0], idx[-1] + 1)
    return out


def load_history(path, market: dict) -> tuple[list[str], np.ndarray]:
    lines = Path(path).read_text("ascii").splitlines()
    head = lines[0].split(",")
    if head[1:] != factor_names(market):
        raise ContractError(f"{path}: header differs from the market's factors")
    dates, rows = [], []
    for line in lines[1:]:
        d, rest = line.split(",", 1)
        dates.append(d)
        rows.append(np.array(rest.split(","), dtype=float))
    return dates, np.vstack(rows)


class Data:
    """Everything in data/v1 that the suite needs, loaded once."""

    def __init__(self, folder):
        p = self.path = Path(folder)
        self.config = load_json(p / "config.json")
        self.market = load_json(p / "market.json")
        self.portfolio = load_json(p / "portfolio.json")
        self.stress = load_json(p / "stress.json")
        self.quotes = load_json(p / "quotes.json")
        self.generator = load_json(p / "generator.json")
        self.names = factor_names(self.market)
        self.slices = class_slices(self.names)
        self.x0 = state_vector(self.market)

    def history(self, which: str = "main"):
        return load_history(self.path / {"main": "history.csv", "null": "history_null.csv"}[which], self.market)


# ---------------------------------------------------------------- checks
def _corr_ok(c) -> bool:
    c = np.asarray(c, float)
    return (np.array_equal(c, c.T) and np.array_equal(np.diag(c), np.ones(len(c)))
            and np.linalg.eigvalsh(c)[0] >= 1e-8)


def _transition_problems(p1, p3, label) -> list[str]:
    bad = []
    p1, p3 = np.asarray(p1, float), np.asarray(p3, float)
    for name, p in (("p_1y", p1), ("p_3m", p3)):
        if np.abs(p.sum(1) - 1).max() > 1e-12:
            bad.append(f"{label}.{name}: a row does not sum to 1")
        if (p < 0).any():
            bad.append(f"{label}.{name}: negative probability")
        if not np.array_equal(p[-1], np.eye(len(p))[-1]):
            bad.append(f"{label}.{name}: D is not absorbing")
        # P(end at k or worse) must grow as the starting rating gets worse
        worse = np.cumsum(p[:, ::-1], axis=1)
        if (np.diff(worse, axis=0) < -1e-12).any():
            bad.append(f"{label}.{name}: not stochastically monotone")
    if np.abs(np.linalg.matrix_power(p3, 4) - p1).max() > 1e-10:
        bad.append(f"{label}: four quarters do not multiply to the year")
    return bad


def _curve_problems(market) -> list[str]:
    bad = []
    cr = market["credit"]
    for label, t in (("ois", market["ois"]["tenors"]), ("credit", cr["tenors"])):
        if any(b <= a for a, b in zip(t, t[1:])):
            bad.append(f"{label}: tenors do not increase")
    s = np.array([cr["spread"][r] for r in RATINGS])
    if (np.diff(s * np.array(cr["tenors"]), axis=1) < 0).any():
        bad.append("credit: s(T)*T decreases, so a forward default probability is negative")
    if (np.diff(s, axis=0) <= 0).any():
        bad.append("credit: spreads do not rise strictly from AAA to CCC")
    return bad


def _vol_problems(market) -> list[str]:
    from scipy.special import ndtr
    bad = []
    for e in market["equity"]:
        T, k = np.array(e["vol"]["expiries"], float), np.array(e["vol"]["logm"], float)
        sig = np.array(e["vol"]["sigma"], float)
        if (np.diff(sig**2 * T[:, None], axis=0) < 0).any():
            bad.append(f"{e['id']}: total variance decreases, a calendar arbitrage")
        K = np.exp(k)  # forward = 1, so undiscounted call prices per unit forward
        sd = sig * np.sqrt(T[:, None])
        call = ndtr(-k / sd + sd / 2) - K * ndtr(-k / sd - sd / 2)
        slope = np.diff(call, axis=1) / np.diff(K)
        if (np.diff(slope, axis=1) < 0).any() or (slope > 0).any() or (slope < -1).any():
            bad.append(f"{e['id']}: call prices not convex in strike, a butterfly arbitrage")
    return bad


def _portfolio_problems(market, pf) -> list[str]:
    from .reprice import months_back
    bad, asof = [], date.fromisoformat(market["asof"])
    ids = [i["id"] for i in pf["issuers"]] + [p["id"] for p in pf["positions"]]
    if len(set(ids)) != len(ids):
        bad.append("ids are not unique")
    issuers = {i["id"]: i for i in pf["issuers"]}
    spots = {e["id"] for e in market["equity"]}
    for i in pf["issuers"]:
        if i["sector"] not in market["sectors"]:
            bad.append(f"{i['id']}: unknown sector {i['sector']}")
    for p in pf["positions"]:
        end = date.fromisoformat(p.get("maturity") or p["expiry"])
        if end <= asof:
            bad.append(f"{p['id']}: maturity is not after asof")
        if "issuer" in p and p["issuer"] not in issuers:
            bad.append(f"{p['id']}: unknown issuer {p['issuer']}")
        elif p["type"] == "CDS" and issuers[p["issuer"]]["rating"] == "D":
            bad.append(f"{p['id']}: CDS on an issuer already in default")
        if "underlying" in p and p["underlying"] not in spots:
            bad.append(f"{p['id']}: unknown underlying {p['underlying']}")
        if p["type"] == "IRS":
            start, n = date.fromisoformat(p["start"]), 0
            while months_back(end, n * 12 // p["freq"]) > start:
                n += 1
            if months_back(end, n * 12 // p["freq"]) != start:
                bad.append(f"{p['id']}: start is not a whole number of periods before maturity")
            if start > asof and p["float_accrued"] != 1:
                bad.append(f"{p['id']}: not started, so float_accrued must be 1")
    return bad


def semantic_problems(market, pf, stress) -> list[str]:
    """Rules 1 to 7. Each one is something a JSON schema cannot say."""
    bad = _curve_problems(market)
    if not bad:
        bad += _vol_problems(market)
    if not _corr_ok(market["sector_corr"]):
        bad.append("sector_corr is not a valid correlation matrix")
    tr = market["transition"]
    bad += _transition_problems(tr["p_1y"], tr["p_3m"], "transition")
    for s in stress["scenarios"]:
        if not _corr_ok(s["class_corr"]):
            bad.append(f"{s['id']}: class_corr is not a valid correlation matrix")
        bad += _transition_problems(s["copula"]["p_1y"], s["copula"]["p_3m"], s["id"])
    return bad + _portfolio_problems(market, pf)


def check_contract(schemas, data) -> list[str]:
    import jsonschema
    data, schemas, bad = Path(data), Path(schemas), []
    docs = {}
    for name in ("config", "market", "portfolio", "stress", "quotes"):
        docs[name] = load_json(data / f"{name}.json")
        v = jsonschema.Draft202012Validator(load_json(schemas / f"{name}.schema.json"))
        bad += [f"{name}.json {'/'.join(map(str, e.absolute_path))}: {e.message}" for e in v.iter_errors(docs[name])]
    if bad:
        return bad  # semantic rules assume the right shape
    bad = semantic_problems(docs["market"], docs["portfolio"], docs["stress"])
    dates, X = load_history(data / "history.csv", docs["market"])
    if dates[-1] != docs["market"]["asof"] or not np.array_equal(X[-1], state_vector(docs["market"])):
        bad.append("the last row of history.csv differs from market.json")
    if any(not re.fullmatch(r"\d{4}-\d\d-\d\d", d) for d in dates) or dates != sorted(set(dates)):
        bad.append("history.csv dates are not strictly increasing")
    return bad
