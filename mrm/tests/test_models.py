"""The challenger models against the reference results and against each other."""
import numpy as np
import pytest

from mrm import analytic, corr_stress, credit, market, scenarios
from mrm.contract import column, read_csv
from mrm.reprice import quadrature_pv


def test_prices_match_the_reference(data, book, golden):
    np.testing.assert_allclose(book.pv(data.x0)[0], column(read_csv(golden / "positions.csv"), "pv"), rtol=1e-12)


@pytest.mark.parametrize("stress", [None, 0, 1])
def test_closed_form_against_quadrature(data, book, stress):
    s = None if stress is None else data.stress["scenarios"][stress]
    x = data.x0 if s is None else market.stressed_state(data, s)
    b = s["market"]["bond_basis_add_bp"] if s else 0
    v = book.pv(x, basis_add_bp=b)[0]
    for i, p in enumerate(book.positions):
        if p["type"] in ("BOND", "CDS"):
            assert abs(quadrature_pv(book, i, x, b) - v[i]) / abs(p["notional"]) < 1e-13


def test_hazard_is_never_negative(data, book):
    x = data.x0.copy()
    a = book.i_cr + 5 * 3
    x[a:a + 5] = [0.05, 0.01, 0.01, 0.01, 0.01]  # an inverted BBB curve that would imply falling default probability
    H = book.hazard_knots(x[None], "BBB", 1.0)[0]
    assert (np.diff(H) >= 0).all()


def test_ten_day_var_and_the_square_root_rule(data, book, golden):
    dates, H = data.history()
    v = {h: market.var(-market.scenarios(data, book, dates, H, h, 500)["trading"]["total"], 9900) for h in (1, 10)}
    ref = {r["horizon"]: float(r["value"]) for r in read_csv(golden / "market_risk.csv")
           if r["book"] == "trading" and r["measure"] == "VaR" and r["alpha_bp"] == "9900"}
    assert v[1] == pytest.approx(ref["1"], rel=1e-10) and v[10] == pytest.approx(ref["10"], rel=1e-10)
    assert v[1] * np.sqrt(10) / v[10] - 1 == pytest.approx(-0.0787, abs=5e-5)


def test_iman_conover_keeps_marginals_and_hits_the_target(data, golden):
    rows = [r for r in read_csv(golden / "scenarios.csv") if r["book"] == "trading" and r["horizon"] == "10"]
    X = np.column_stack([column(rows, f"pnl_{c}") for c in ("ir", "cr", "eq", "vol")])
    C = np.array(data.stress["scenarios"][1]["class_corr"], float)
    Y = corr_stress.reorder(X, C)
    assert np.array_equal(np.sort(X, axis=0), np.sort(Y, axis=0))
    from scipy.stats import spearmanr
    assert np.abs(spearmanr(Y).statistic - C).max() < 0.06


def test_simulation_does_not_depend_on_the_chunk_size(data, book):
    m = credit.build(data, book, "IRC")
    a = credit.run(m, 5, 2, 8192, chunk=1000, tilt=(3e7, np.full(6, -0.3)))
    b = credit.run(m, 5, 2, 8192, chunk=4096, tilt=(3e7, np.full(6, -0.3)))
    np.testing.assert_allclose(a.loss, b.loss, rtol=1e-12, atol=1e-6)  # BLAS may round the last digit by batch shape
    np.testing.assert_allclose(a.weight, b.weight, rtol=1e-9)
    assert a.weight.max() <= 8  # the plain paths bound every weight


@pytest.mark.parametrize("measure", ["EC", "IRC"])
def test_fourier_mean_is_the_closed_form_expected_loss(data, book, measure):
    m = credit.build(data, book, measure)
    r = analytic.loss_distribution(m, log2_points=12, workers=2)
    assert r.pmf.sum() == pytest.approx(1, abs=1e-9)
    assert r.mean == pytest.approx(credit.expected_loss(m), rel=0.01)


def test_fourier_against_an_exact_binomial(data, book):
    """No factor, no migration, constant recovery: the loss is a scaled binomial count."""
    from scipy.stats import binom
    n, p, unit = 40, 0.02, 1e6
    m = credit.CreditModel([str(i) for i in range(n)], np.zeros(n, int), np.zeros(n), np.tile([p] * 7, (n, 1)), np.eye(1),
                           np.tile([unit] + [0.0] * 7, (n, 1)), [unit] * n, [np.zeros(1)] * n, [np.full(1, .4)] * n, 1, 0.5, 0.3)
    r = analytic.loss_distribution(m, log2_points=6, scrambles=4, workers=1, contributions=True)
    mass = r.pmf[np.abs(r.grid / unit - np.round(r.grid / unit)) < 1e-9]
    at0 = np.flatnonzero(r.grid == 0)[0]
    step = int(unit / (r.grid[1] - r.grid[0]))
    np.testing.assert_allclose(r.pmf[at0:at0 + 8 * step:step], binom.pmf(np.arange(8), n, p), atol=1e-12)
    np.testing.assert_allclose(r.share, r.es / n, rtol=1e-6)  # equal names, equal contributions
    assert mass.sum() == pytest.approx(1, abs=1e-9)


def test_copula_uplift_shrinks_with_degrees_of_freedom(data, book):
    m = credit.build(data, book, "EC")
    kw = dict(log2_points=10, scrambles=4, nodes=24, workers=2)
    q = [analytic.loss_distribution(m, df=d, **kw).q for d in (4, 10, 50)] + [analytic.loss_distribution(m, **kw).q]
    assert q[0] > q[1] > q[2] > q[3]


def test_extra_scenarios_have_the_right_sign(data, book):
    r = {(x["scenario"], x["book"]): x["total"] for x in scenarios.revalue(data, book)}
    assert r["parallel_+100", "trading"] < 0 < r["parallel_-100", "trading"]
    assert r["parallel_+200", "banking"] < r["parallel_+100", "banking"]
    assert r["vol_x2", "trading"] < 0 and r["vol_x2", "banking"] == 0
    twist = scenarios._twist(data.market["ois"]["tenors"], 75)
    assert twist[0] == pytest.approx(-0.0075) and twist[-1] == pytest.approx(0.0075) and twist[5] == 0
