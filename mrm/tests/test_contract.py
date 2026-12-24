"""Inputs, generated data, file comparison and exit codes."""
import copy
import shutil

import numpy as np
import pytest

from mrm import calibrate, compare, generator
from mrm.__main__ import main
from mrm.contract import NumericalError, check_contract, fmt, semantic_problems


def test_contract_is_clean(root):
    assert check_contract(root / "docs/contract/schemas", root / "data/v1") == []


def test_data_rebuilds_byte_for_byte(root):
    assert generator.check(root / "data/v1/generator.json", root / "data/v1") == []


def _break(name):
    def f(m, p, s):
        if name == "tenor": m["ois"]["tenors"][1] = 0.2
        if name == "spread order": m["credit"]["spread"]["AA"][2] = m["credit"]["spread"]["A"][2]
        if name == "forward hazard": m["credit"]["spread"]["CCC"][4] = 0.05
        if name == "calendar": m["equity"][0]["vol"]["sigma"][0] = [0.9] * 5
        if name == "butterfly": m["equity"][0]["vol"]["sigma"][0][2] = 0.5
        if name == "correlation": m["sector_corr"][0][1] = m["sector_corr"][1][0] = -0.99
        if name == "asymmetric": s["scenarios"][0]["class_corr"][0][1] = 0.3
        if name == "row sum": m["transition"]["p_1y"][0][0] += 1e-9
        if name == "quarter": m["transition"]["p_3m"][3][3] -= 1e-6; m["transition"]["p_3m"][3][2] += 1e-6
        if name == "duplicate": p["positions"][1]["id"] = p["positions"][0]["id"]
        if name == "issuer": p["positions"][0]["issuer"] = "NOPE"
        if name == "matured": p["positions"][0]["maturity"] = "2020-01-01"
        if name == "cds in default":
            dead = next(i["id"] for i in p["issuers"] if i["rating"] == "D")
            next(q for q in p["positions"] if q["type"] == "CDS")["issuer"] = dead
        if name == "swap start": next(q for q in p["positions"] if q["type"] == "IRS")["start"] = "2025-04-11"
        if name == "future accrual": [q for q in p["positions"] if q["type"] == "IRS" and q["start"] > "2026-07"][0]["float_accrued"] = 1.01
    return f


@pytest.mark.parametrize("name", ["tenor", "spread order", "forward hazard", "calendar", "butterfly", "correlation", "asymmetric", "row sum",
                                  "quarter", "duplicate", "issuer", "matured", "cds in default", "swap start", "future accrual"])
def test_broken_inputs_are_rejected(data, name):
    m, p, s = copy.deepcopy(data.market), copy.deepcopy(data.portfolio), copy.deepcopy(data.stress)
    assert semantic_problems(m, p, s) == []
    _break(name)(m, p, s)
    assert semantic_problems(m, p, s)


def test_calibration_recovers_the_truth(data):
    f = calibrate.calibrate(data, None)
    assert f["ois_max_error"] < 1e-10 and f["credit_max_error"] < 1e-10 and f["vol_max_error"] < 1e-8
    assert f["generator_cells"] == 26 and f["generator_min_p"] > 0.01 / 26 and f["corr_max_fisher_z"] < 3.403


def test_correlation_repair():
    c = np.array([[1, .9, -.9], [.9, 1, .9], [-.9, .9, 1.0]])
    r = calibrate.repair_correlation(c)
    assert np.linalg.eigvalsh(r)[0] > -1e-12 and np.allclose(np.diag(r), 1)


def test_compare_catches_one_changed_cell(golden, tmp_path):
    keys = ["scenario", "horizon"]
    f = golden / "class_corr_stress.csv"
    assert not compare.compare_file(f, f, keys, 1e-3, 1e-9)["failed"]
    t = f.read_text().replace("9473769.162213564", "9473769.262213564")
    (tmp_path / "x.csv").write_text(t)
    assert len(compare.compare_file(f, tmp_path / "x.csv", keys, 1e-3, 1e-9)["failed"]) == 1
    (tmp_path / "y.csv").write_text("\n".join(f.read_text().splitlines()[:-1]) + "\n")
    assert compare.compare_file(f, tmp_path / "y.csv", keys, 1e-3, 1e-9)["failed"]


def test_nan_is_refused():
    assert fmt(0.1) == "0.1" and fmt(1e22) == "1e+22"
    with pytest.raises(NumericalError):
        fmt(float("nan"))


def test_exit_codes(root, golden, tmp_path):
    g = ["--golden", str(golden), "--tol", str(root / "docs/contract/tolerances.json")]
    assert main(["compare", *g, "--run", str(golden)]) == 0
    run = tmp_path / "run"
    shutil.copytree(golden, run)
    (run / "pilot.csv").unlink()
    assert main(["compare", *g, "--run", str(run)]) == 1
    (run / "pilot.csv").write_text("a,b\n1\n")
    assert main(["compare", *g, "--run", str(run)]) == 2


def test_validate_reproduces_the_reference_verdicts(root, golden, tmp_path):
    from mrm.contract import load_json
    assert main(["calibrate", "--data", str(root / "data/v1"), "--out", str(tmp_path)]) == 0
    out = tmp_path / "validation.json"
    assert main(["validate", "--data", str(root / "data/v1"), "--run", str(golden), "--calib", str(tmp_path), "--out", str(out)]) == 0
    a, b = load_json(out), load_json(golden / "validation.json")
    assert a["summary"] == b["summary"]
    for x, y in zip(a["tests"], b["tests"], strict=True):
        assert {k: x[k] for k in x if k not in ("value", "p_value")} == {k: y[k] for k in y if k not in ("value", "p_value")}
        assert x["value"] == pytest.approx(y["value"], rel=1e-9, abs=1e-11)


def test_an_integrity_failure_stops_the_build(root, golden, tmp_path):
    run = tmp_path / "run"
    shutil.copytree(golden, run)
    t = (run / "benchmark.csv").read_text().replace("0.0053644998664905685", "0.03")
    (run / "benchmark.csv").write_text(t)
    main(["calibrate", "--data", str(root / "data/v1"), "--out", str(tmp_path)])
    assert main(["validate", "--data", str(root / "data/v1"), "--run", str(run), "--calib", str(tmp_path), "--out", str(tmp_path / "v.json")]) == 1
