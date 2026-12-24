#include <random>

#include "check.hpp"
#include "fixture.hpp"
#include "veririsk/batch.hpp"
#include "veririsk/dates.hpp"
#include "veririsk/pricers.hpp"
#include "veririsk/scenario.hpp"

using namespace veririsk;

namespace {

double per_unit(const Position& p) { return p.type == PosType::EqOpt ? p.notional * p.strike : p.notional; }

/// Default legs by brute force: 8-point Gauss-Legendre on tiny pieces of the defining integrals. It
/// uses the curves, but none of the closed forms in the pricers.
double by_quadrature(const MarketStatics& ms, const Portfolio& pf, const Position& p, StateView state) {
    static constexpr double x[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static constexpr double w[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const Issuer& is = pf.issuers[static_cast<std::size_t>(p.issuer)];
    const DiscountCurve dc(ms, state);
    const CreditCurve cc(ms, state, is.rating, is.spread_mult);
    const bool cds = p.type == PosType::Cds;
    const auto survival_value = [&](double t) { return std::exp(-dc.ell(t) - p.basis * t - cc.hazard(t)); };
    double protection = 0, accrued = 0, coupons = 0;
    for (std::size_t i = 1; i < p.u.size(); ++i)
        coupons += (cds ? p.u[i] - p.u[i - 1] : 1.0) * survival_value(p.u[i]);
    const auto knots = integration_knots(ms, p);
    for (std::size_t s = 1; s < knots.size(); ++s) {
        const double a = knots[s - 1], b = knots[s];
        const double hazard_rate = (cc.hazard(b) - cc.hazard(a)) / (b - a);
        double start = 0;
        for (const double u : p.u)
            if (u < b) start = u;
        constexpr int kPieces = 16;
        const double h = (b - a) / kPieces;
        for (int j = 0; j < kPieces; ++j)
            for (int q = 0; q < 8; ++q) {
                const double node = q < 4 ? -x[q] : x[q - 4], weight = w[q % 4];
                const double t = a + (j + 0.5 + 0.5 * node) * h;
                const double mass = 0.5 * h * weight * hazard_rate * survival_value(t);
                protection += mass;
                accrued += mass * (t - start);
            }
    }
    if (cds)
        return p.notional *
               ((1 - p.recovery) * protection - p.coupon * kCdsAccrual * (coupons + accrued));
    return p.notional * (p.coupon / p.freq * coupons + survival_value(p.T) + p.recovery * protection);
}

/// A market that no history contains: large independent moves in every factor.
MarketState wild(const MarketState& base, std::mt19937_64& rng) {
    std::normal_distribution<double> g;
    MarketState x = base;
    const double level = 0.03 * g(rng), wide = std::exp(1.2 * g(rng));
    for (int f = 0; f < kFactors; ++f) {
        double& v = x[static_cast<std::size_t>(f)];
        switch (class_of(f)) {
            case RiskClass::IR: v += level + 0.003 * g(rng); break;
            case RiskClass::CR: v *= wide * std::exp(0.5 * g(rng)); break;  // often a falling hazard
            case RiskClass::EQ: v *= std::exp(0.6 * g(rng)); break;
            case RiskClass::VOL: v *= std::exp(0.3 * g(rng)); break;
        }
    }
    return x;
}

}  // namespace

TEST("bond and CDS values equal the reference values to rounding") {
    const auto& in = fixture::inputs();
    const auto t = fixture::read_table(fixture::golden / "positions.csv");
    CHECK(t.rows.size() == in.portfolio.positions.size());
    int credit = 0;
    double worst = 0;
    for (std::size_t i = 0; i < t.rows.size(); ++i) {
        const Position& p = in.portfolio.positions[i];
        CHECK(p.id == t.text(i, "id"));
        const double got = price(in.market.statics, in.portfolio, p, in.market.state), want = t.number(i, "pv");
        const double per = std::abs(got - want) / std::abs(per_unit(p));
        // 1e-14 of notional is a ten-millionth of a dollar on 10m, some 50 times machine precision.
        NEAR(got, want, 0, 1e-14 * std::abs(per_unit(p)));
        if (!p.is_credit()) continue;
        ++credit;
        worst = std::max(worst, per);
    }
    CHECK(credit == 48);
    std::printf("      36 bonds and 12 CDS: worst difference %.1e per unit of notional\n", worst);
}

TEST("closed-form default legs equal numerical integration") {
    const auto& in = fixture::inputs();
    std::mt19937_64 rng(1);
    for (int trial = 0; trial < 20; ++trial) {
        const MarketState x = trial == 0 ? in.market.state : wild(in.market.state, rng);
        for (const Position& p : in.portfolio.positions) {
            if (!p.is_credit() || in.portfolio.issuers[static_cast<std::size_t>(p.issuer)].rating == kDefaultRating)
                continue;
            NEAR(price(in.market.statics, in.portfolio, p, x) / p.notional,
                 by_quadrature(in.market.statics, in.portfolio, p, x) / p.notional, 0, 1e-12);
        }
    }
}

TEST("batch valuation equals the scalar pricers, in ordinary and extreme markets") {
    const auto& in = fixture::inputs();
    const History h = read_history(fixture::data / "history.csv", in.market.statics);
    std::mt19937_64 rng(2);
    std::vector<MarketState> states{in.market.state};
    for (std::size_t d = 0; d < h.rows; d += 60) states.push_back(h.row(d));
    for (const auto& s : load_stress(fixture::data / "stress.json", in.market.statics))
        states.push_back(stressed_state(in.market, s));
    for (int i = 0; i < 200; ++i) states.push_back(wild(in.market.state, rng));
    while (states.size() % kLanes != 0) states.push_back(in.market.state);

    for (const char* isa : {"baseline", "avx2", "avx512"}) {
        const Kernels* k = kernels_named(isa);
        if (k == nullptr) continue;
        BatchPricer pricer(in.market.statics, in.portfolio, BatchPricer::all(in.portfolio));
        pricer.use(*k);
        const std::size_t n = in.portfolio.positions.size();
        std::vector<double> pv(n * kLanes);
        StateBlock block;
        for (std::size_t s = 0; s < states.size(); s += kLanes) {
            for (int l = 0; l < kLanes; ++l)
                for (int f = 0; f < kFactors; ++f)
                    block.at(f, l) = states[s + static_cast<std::size_t>(l)][static_cast<std::size_t>(f)];
            pricer.value(block, pv.data());
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t l = 0; l < kLanes; ++l) {
                    const Position& p = in.portfolio.positions[i];
                    NEAR(pv[i * kLanes + l], price(in.market.statics, in.portfolio, p, states[s + l]), 1e-13,
                         1e-14 * std::abs(per_unit(p)));
                }
        }
    }
}

TEST("every instruction set values the book to the same bits") {
    const auto& in = fixture::inputs();
    BatchPricer pricer(in.market.statics, in.portfolio, BatchPricer::all(in.portfolio));
    pricer.use(*kernels_named("baseline"));
    const auto want = pricer.value(in.market.state);
    for (const char* isa : {"avx2", "avx512"})
        if (const Kernels* k = kernels_named(isa)) {
            pricer.use(*k);
            CHECK(pricer.value(in.market.state) == want);
        }
}

TEST("identities that need no reference") {
    const auto& in = fixture::inputs();
    const MarketStatics& ms = in.market.statics;
    // Put-call parity.
    const double S = 100, K = 95, T = 0.7, r = 0.03, q = 0.01, v = 0.25;
    NEAR(black(1, S, K, T, r, q, v) - black(-1, S, K, T, r, q, v), S * std::exp(-q * T) - K * std::exp(-r * T), 1e-14, 0);
    // A swap at its own par rate is worth nothing.
    Position swap;
    swap.type = PosType::Irs;
    swap.notional = 1;
    swap.freq = 2;
    swap.started = false;
    for (int i = 2; i <= 12; ++i) swap.u.push_back(0.5 * i);
    swap.T = swap.u.back();
    const DiscountCurve dc(ms, in.market.state);
    double annuity = 0;
    for (std::size_t i = 1; i < swap.u.size(); ++i) annuity += 0.5 * dc.df(swap.u[i]);
    swap.coupon = (dc.df(swap.u[0]) - dc.df(swap.T)) / annuity;
    NEAR(price_swap(swap, dc), 0, 0, 1e-16);
    // Recovery of 1 makes default harmless apart from lost coupons; no coupon makes the bond a
    // default-free zero paid early, so it is worth at least the discount factor.
    Position bond = in.portfolio.positions[0];
    bond.coupon = 0;
    bond.recovery = 1;
    bond.basis = 0;
    bond.notional = 1;
    CHECK(price(ms, in.portfolio, bond, in.market.state) > dc.df(bond.T));
}

TEST("a hazard knot that would fall is raised to the one before") {
    const auto& in = fixture::inputs();
    MarketState x = in.market.state;
    x[static_cast<std::size_t>(f_cr(6, 0))] = 0.9;  // CCC, one year: 90%
    const CreditCurve cc(in.market.statics, x, 6, 1.0);
    double last = 0;
    for (double t = 0.1; t < 15; t += 0.1) {
        CHECK(cc.hazard(t) >= last - 1e-15);
        last = cc.hazard(t);
    }
    NEAR(cc.hazard(1.0), 0.9 / 0.6, 1e-15, 0);
    NEAR(cc.hazard(3.0), cc.hazard(1.0), 1e-15, 0);
}

TEST("schedules") {
    const auto days = [](const char* m, int freq, const char* stop) {
        std::string s;
        for (const int d : schedule(parse_date(m), freq, parse_date(stop))) s += format_date(d) + " ";
        return s;
    };
    CHECK(days("2027-08-31", 4, "2026-06-30") ==
          "2026-05-31 2026-08-31 2026-11-30 2027-02-28 2027-05-31 2027-08-31 ");
    CHECK(days("2027-06-30", 2, "2026-06-30") == "2026-06-30 2026-12-30 2027-06-30 ");  // paid on asof
    CHECK(days("2028-02-29", 1, "2026-06-30") == "2026-02-28 2027-02-28 2028-02-29 ");
    CHECK(format_date(parse_date("2000-02-29")) == "2000-02-29");
    for (const char* bad : {"2026-02-29", "2026-13-01", "2026-00-10", "2026-6-30", "20260630", "2026-06-31", ""})
        THROWS(InputError, parse_date(bad));
    for (int d = -200000; d < 200000; d += 37) CHECK(parse_date("2026-06-30") == 20634 && step_back(d, 0) == d);
}
