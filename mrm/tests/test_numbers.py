"""Building blocks against the frozen vectors and against independent implementations."""
import numpy as np
import pytest
from scipy.special import ndtr
from scipy.stats import multivariate_normal, t as student

from mrm import backtests as bt, credit, market, philox
from mrm.reprice import m0_m1


def test_philox_vectors(vectors):
    for v in vectors["philox4x64_10"]:
        out = philox.philox(*(int(c) for c in v["counter"]), *(int(k) for k in v["key"]))
        assert [int(x[0]) for x in out] == [int(h, 16) for h in v["out"]]


def test_philox_against_numpy():
    # NumPy advances its counter before the first draw, so counter c gives our block c + 1
    raw = np.random.Philox(counter=[4, 3, 2, 0], key=np.array([11, 13], np.uint64)).random_raw(4)
    assert [int(x[0]) for x in philox.philox(5, 3, 2, 0, 11, 13)] == [int(x) for x in raw]


def test_uniforms_and_normals(vectors):
    u = philox.uniforms(20261224, 1, [0], 0, 8)[0]
    assert u.tolist() == vectors["uniform_stream1_path0_step0"]
    np.testing.assert_allclose(philox.normals(20261224, 1, [0], 0, 8)[0], vectors["normal_stream1_path0_step0"], rtol=1e-14)
    assert 0 < philox.uniforms(1, 1, np.arange(1000), 0, 8).min()


def test_moments(vectors):
    for k, x, m in vectors["moments_M"]:
        if k < 2:
            assert m0_m1(np.array([x]))[k][0] == pytest.approx(m, rel=1e-14)


def test_t4_inverse(vectors):
    p = np.array([v[0] for v in vectors["t4_inv"]])
    np.testing.assert_allclose(credit.t4_inv(p), [v[1] for v in vectors["t4_inv"]], rtol=1e-13)
    np.testing.assert_allclose(credit.t4_inv(np.array([1e-5, .2, .7])), student.ppf([1e-5, .2, .7], 4), rtol=1e-10)
    assert credit.t4_inv(np.array([1.0]))[0] == np.inf


def test_phi2(vectors):
    for a, b, r, v in vectors["phi2"]:
        assert credit.phi2(a, b, r) == pytest.approx(v, rel=1e-13)
        assert v == pytest.approx(multivariate_normal.cdf([a, b], cov=[[1, r], [r, 1]]), abs=1e-7)


def test_backtest_vectors(vectors):
    for v in vectors["backtests"]:
        h = np.zeros(v["T"], bool)
        h[v["exception_index"]] = True
        n = bt.counts(h)
        assert list(map(int, n)) == [v["n00"], v["n01"], v["n10"], v["n11"]]
        assert float(bt.lr_pof(v["T"], v["x"], v["p"])) == pytest.approx(v["lr_pof"], abs=1e-10)
        assert float(bt.lr_independence(*n)) == pytest.approx(v["lr_ind"], abs=1e-10)
        assert float(bt.lr_cc(h, v["p"])) == pytest.approx(v["lr_cc"], abs=1e-10)
        assert bt.kupiec_exact(v["T"], v["x"], v["p"]) == pytest.approx(v["p_pof_exact"], rel=1e-10)


def test_quantiles(vectors):
    for v in vectors["quantiles"]:
        assert market.var(np.array(v["loss"]), v["alpha_bp"]) == v["var_pred"]
        assert market.es(np.array(v["loss"]), v["alpha_bp"]) == pytest.approx(v["es"], rel=1e-14)
    w = vectors["weighted_tail"]
    assert credit.tail_quantile(np.array(w["loss"]), np.array(w["weight"]), w["tail"]) == w["var"]


@pytest.mark.parametrize("x,zone,mult", [(0, "green", 3.0), (4, "green", 3.0), (5, "yellow", 3.4), (6, "yellow", 3.5),
                                         (9, "yellow", 3.85), (10, "red", 4.0), (30, "red", 4.0)])
def test_traffic_light(x, zone, mult):
    r = bt.traffic_light(x)
    assert (r["zone"], r["var_multiplier"]) == (zone, mult)


def test_backtests_reject_a_bad_model_and_accept_a_good_one():
    good = np.zeros(1000, bool); good[::100] = True
    clustered = np.zeros(1000, bool); clustered[500:510] = True
    assert bt.kupiec_exact(1000, 10, 0.01) > 0.9 and bt.kupiec_exact(1000, 25, 0.01) < 0.001
    assert bt.cc_simulated(good, 0.01, 1, 999) > 0.5
    assert bt.cc_simulated(clustered, 0.01, 1, 999) == 0.001  # right count, wrong timing


def test_theta_solver_hits_the_root():
    rng = np.random.default_rng(1)
    l = np.sort(rng.normal(1e6, 5e6, (12, 8)))[:, ::-1]
    p = rng.dirichlet([0.05] * 7 + [5], (300, 3, 12))
    x = 6e7
    th, psi, q = credit.solve_theta(p, l, x)
    d1 = (q * l).sum((1, 2, 3))
    free = th > 0
    capped = th == 500 / x
    assert np.all(np.abs(d1[free & ~capped] / x - 1) < 1e-11)
    assert np.all(d1[th == 0] >= x)
    direct = np.log((p * np.exp(th[:, None, None, None] * l)).sum(3)).sum((1, 2))
    np.testing.assert_allclose(psi, direct, rtol=1e-9, atol=1e-9)


def test_normal_cdf(vectors):
    for x, v in vectors["norm_cdf"]:
        assert ndtr(x) == pytest.approx(v, rel=1e-13)
