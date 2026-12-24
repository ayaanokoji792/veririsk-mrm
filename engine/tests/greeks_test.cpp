#include "check.hpp"
#include "fixture.hpp"
#include "veririsk/batch.hpp"
#include "veririsk/greeks.hpp"
#include "veririsk/scenario.hpp"

using namespace veririsk;

TEST("analytic Greeks equal bumped ones within the limits of GRK-01 to 04") {
    const auto& in = fixture::inputs();
    for (const Position& p : in.portfolio.positions) {
        const Greeks a = analytic_greeks(in.market.statics, in.portfolio, p, in.market.state);
        const Greeks b = bumped_greeks(in.market.statics, in.portfolio, p, in.market.state, in.config.greeks);
        NEAR(a.dv01, b.dv01, 5e-6, 1e-6);
        NEAR(a.cs01, b.cs01, 5e-6, 1e-6);
        NEAR(a.delta, b.delta, 1e-3, 1e-9);
        NEAR(a.gamma, b.gamma, 2e-3, 1e-9);
        NEAR(a.vega, b.vega, 1e-3, 1e-9);
    }
}

TEST("the bump error is the h^2 term and nothing else") {
    // Richardson: (4 D(h/2) - D(h)) / 3 removes h^2, so it must sit far closer to the analytic value.
    const auto& in = fixture::inputs();
    GreekBumps h = in.config.greeks, half = h;
    half.spot_rel /= 2;
    half.vol_abs /= 2;
    // 1 bp is so small that rounding hides h^2, so start wider. Spreads can only go to 4 bp: the
    // AAA one-year spread is 11 bp, and a bump past zero meets the floor on the hazard.
    h.rate_abs = 2e-3;
    half.rate_abs = 1e-3;
    h.spread_abs = 4e-4;
    half.spread_abs = 2e-4;
    for (const Position& p : in.portfolio.positions) {
        const auto g = [&](const GreekBumps& b) { return bumped_greeks(in.market.statics, in.portfolio, p, in.market.state, b); };
        const Greeks a = analytic_greeks(in.market.statics, in.portfolio, p, in.market.state), b1 = g(h), b2 = g(half);
        const auto rich = [](double coarse, double fine) { return (4 * fine - coarse) / 3; };
        NEAR(rich(b1.dv01, b2.dv01), a.dv01, 1e-7, 1e-7);
        NEAR(rich(b1.cs01, b2.cs01), a.cs01, 1e-8, 1e-6);
        NEAR(rich(b1.delta, b2.delta), a.delta, 2e-6, 1e-9);
        NEAR(rich(b1.vega, b2.vega), a.vega, 2e-5, 1e-9);
    }
}

TEST("bucket sensitivities add up to the parallel ones") {
    const auto& in = fixture::inputs();
    const BatchPricer pricer(in.market.statics, in.portfolio, BatchPricer::all(in.portfolio));
    const Sensitivities s = sensitivities(pricer, in.market.state, in.config.greeks, true);
    for (std::size_t i = 0; i < s.n; ++i) {
        const Position& p = in.portfolio.positions[i];
        const Greeks r = factor_greeks(in.market.statics, in.portfolio, p, in.market.state, in.config.greeks);
        std::array<double, kClasses> sum{};
        for (int f = 0; f < kFactors; ++f) sum[static_cast<std::size_t>(class_of(f))] += s.at(i, f);
        // Equal up to third-order terms of a 1 bp bump. A 1-point vol bump is not small: 1e-3.
        NEAR(sum[0], r.dv01, 1e-6, 1e-3);
        NEAR(sum[1], r.cs01, 1e-6, 1e-3);
        NEAR(sum[2], r.delta, 1e-9, 1e-6);
        NEAR(sum[3], r.vega, 2e-3, 1e-3);
    }
}

TEST("P&L explain: the residual is what the identity says") {
    const auto& in = fixture::inputs();
    const History h = read_history(fixture::data / "history.csv", in.market.statics);
    Config cfg = in.config;
    cfg.explain_days = 40;
    double residual = 0, pnl = 0;
    for (const ExplainRow& r : explain(in.market.statics, in.portfolio, h, cfg)) {
        double gap = r.cross;
        for (std::size_t c = 0; c < kClasses; ++c) gap += r.alone[c] - r.explained[c];
        NEAR(r.residual, gap, 0, 1e-6);
        residual += r.residual * r.residual;
        pnl += r.pnl * r.pnl;
    }
    CHECK(std::sqrt(residual / pnl) < 0.05);
}
