#include <cstring>

#include "check.hpp"
#include "fixture.hpp"
#include "reference_credit.hpp"
#include "veririsk/credit.hpp"
#include "veririsk/importance.hpp"
#include "veririsk/quantile.hpp"

using namespace veririsk;

namespace {

struct Setup {
    std::vector<ObligorSpec> obligors;
    CopulaSpec copula;
    CreditModel model;
    Setup(std::vector<ObligorSpec> o, const CopulaSpec& c) : obligors(std::move(o)), copula(c), model(obligors, c) {}
};
Setup measure(const CreditMeasure& m, const StressScenario* stress = nullptr, bool t = false) {
    const auto& in = fixture::inputs();
    return {build_obligors(in.market, in.portfolio, m, stress), build_copula(in.market, in.config, m, stress, t)};
}

/// Every path in `picks`: kernel against the plain scalar implementation, on every instruction set.
void compare(const Setup& s, const CreditRun& run, const std::vector<std::uint64_t>& picks) {
    reference::Settings plain;
    plain.key = run.key;
    plain.importance = run.x > 0;
    plain.antithetic = run.antithetic;
    std::copy_n(run.mu, 6, plain.mu.begin());
    plain.x = run.x;
    plain.defensive = run.defensive;
    const auto n = static_cast<std::size_t>(s.model.size());
    for (const std::uint64_t i : picks) {
        const reference::Path want = reference::simulate(s.obligors, s.copula, plain, i);
        double first_loss = 0, first_weight = 0;
        bool have = false;
        for (const char* isa : {"baseline", "avx2", "avx512"}) {
            const Kernels* k = kernels_named(isa);
            if (k == nullptr) continue;
            std::vector<double> issuer(n);
            double loss = 0, weight = 1, theta = 0;
            CreditDetail d;
            d.issuer_loss = issuer.data();
            d.theta = &theta;
            k->credit_paths(s.model.program(), run, i, 1, &loss, &weight, &d);
            NEAR(loss, want.loss, 1e-11, 1e-5);
            NEAR(weight, want.weight, 1e-9, 1e-14);
            // The solver stops on the residual, so theta itself is good to about residual / slope.
            NEAR(theta, want.theta, 1e-10, 1e-22);
            for (std::size_t j = 0; j < n; ++j) NEAR(issuer[j], want.issuer[j], 1e-10, 1e-5);
            if (have) CHECK(loss == first_loss && weight == first_weight);
            first_loss = loss;
            first_weight = weight;
            have = true;
        }
    }
}
std::vector<std::uint64_t> spread_picks(int n) {
    std::vector<std::uint64_t> p;
    for (int i = 0; i < n; ++i) p.push_back(static_cast<std::uint64_t>(i) * 997 % 131072);
    return p;
}

}  // namespace

TEST("kernel paths equal the plain scalar implementation") {
    const auto& in = fixture::inputs();
    const auto stresses = load_stress(fixture::data / "stress.json", in.market.statics);
    const CreditConfig& cc = in.config.credit;
    for (const CreditMeasure* m : {&cc.ec, &cc.irc}) {
        CreditRun naive;
        naive.key = StreamKey::of(in.config.seed, m->stream);
        const auto picks = spread_picks(m->steps == 1 ? 400 : 150);
        compare(measure(*m), naive, picks);
        compare(measure(*m, nullptr, true), naive, picks);  // Student-t
        naive.antithetic = true;
        compare(measure(*m), naive, picks);
        for (const StressScenario* stress : {static_cast<const StressScenario*>(nullptr), &stresses[0]}) {
            const Setup s = measure(*m, stress);
            const Pilot pilot = run_pilot(s.model, StreamKey::of(in.config.seed, m->pilot_stream), 4096, 0.001, 0.125);
            CreditRun run = importance_run(s.model, naive.key, pilot, cc.defensive);
            compare(s, run, picks);
            run.antithetic = true;
            compare(s, run, picks);
        }
    }
}

TEST("the tilt solver at its limits") {
    const auto& in = fixture::inputs();
    const Setup s = measure(in.config.credit.ec);
    const Pilot pilot{68e6, {-1.3, -0.4, -0.6, -1.0, -0.5, -0.1}};
    CreditRun run = importance_run(s.model, StreamKey::of(in.config.seed, 1), pilot, 0.125);
    // Levels from far inside the distribution to beyond the largest possible loss.
    for (const double x : {1.0, 1e3, 1e5, 1e6, 5e6, 2e7, 1.5e8, 4e8, 8e8, 3e9}) {
        run.x = x;
        for (const double guess : {0.0, 1e-9, 0.3, 1e6}) {  // a bad starting table must only cost time
            for (double& g : run.guess_theta) g = guess / x;
            const Kernels& k = kernels();
            for (std::uint64_t i = 0; i < 64; ++i) {
                double loss = 0, weight = 0, theta = 0;
                std::int32_t evals = 0;
                CreditDetail d;
                d.theta = &theta;
                d.iterations = &evals;
                k.credit_paths(s.model.program(), run, i * 131, 1, &loss, &weight, &d);
                CHECK(evals < 120);
                CHECK(theta >= 0 && theta <= 500 / x);
                CHECK(std::isfinite(loss) && weight >= 0 && weight <= 8.0);
            }
        }
        run.x = x;
        for (int i = 0; i < kGuessNodes; ++i) run.guess_theta[i] = 1e-3 / x;
        compare(s, run, spread_picks(12));
    }
}

TEST("weights are bounded by 8 and average to 1") {
    const auto& in = fixture::inputs();
    for (const CreditMeasure* m : {&in.config.credit.ec, &in.config.credit.irc}) {
        const Setup s = measure(*m);
        const Pilot pilot = run_pilot(s.model, StreamKey::of(in.config.seed, m->pilot_stream), 16384, 0.001, 0.125);
        for (const bool antithetic : {false, true}) {
            CreditRun run = importance_run(s.model, StreamKey::of(in.config.seed, 9, 77), pilot, 0.125);
            run.antithetic = antithetic;
            const Paths p = simulate(s.model, run, 0, 65536);
            // Averages over blocks of 4,096: blocks are independent and each has its plain paths.
            double sum = 0, sum2 = 0, top = 0;
            for (std::size_t b = 0; b < 16; ++b) {
                double block = 0;
                for (std::size_t i = b * 4096; i < (b + 1) * 4096; ++i) {
                    block += p.weight[i] / 4096;
                    top = std::max(top, p.weight[i]);
                }
                sum += block;
                sum2 += block * block;
            }
            const double mean = sum / 16, se = std::sqrt((sum2 / 16 - mean * mean) / 15);
            CHECK(top <= 8.0);
            NEAR(mean, 1, 0, 4.5 * se);
        }
    }
}

TEST("all four sampling methods estimate the same tail") {
    const auto& in = fixture::inputs();
    for (const CreditMeasure* m : {&in.config.credit.ec, &in.config.credit.irc}) {
        const Setup s = measure(*m);
        const Pilot pilot = run_pilot(s.model, StreamKey::of(in.config.seed, m->pilot_stream), 16384, 0.001, 0.125);
        struct Estimate {
            TailStats t;
            MeanStats mean;
        };
        std::vector<Estimate> e;
        for (const bool is : {false, true})
            for (const bool antithetic : {false, true}) {
                CreditRun run;
                if (is) run = importance_run(s.model, {}, pilot, 0.125);
                run.key = StreamKey::of(in.config.seed, 9, 500 + static_cast<int>(e.size()));
                run.antithetic = antithetic;
                const Paths p = simulate(s.model, run, 0, is ? 65536 : 262144);
                e.push_back({tail_stats(p.loss, p.weight, 0.001, antithetic), mean_loss(p, antithetic)});
            }
        for (const Estimate& a : e) {
            NEAR(a.mean.mean, s.model.expected_loss(), 0, 4.5 * a.mean.se);
            NEAR(a.t.var, e.back().t.var, 0, 4.5 * std::hypot(a.t.se, e.back().t.se));
        }
    }
}

TEST("antithetic partners mirror the draws") {
    // With one issuer and migration only, the mirrored path must move the other way.
    const auto& in = fixture::inputs();
    const Setup s = measure(in.config.credit.ec);
    CreditRun run;
    run.key = StreamKey::of(in.config.seed, 1);
    CreditRun mirrored = run;
    mirrored.antithetic = true;
    double z0[6], z1[6], z2[6], loss = 0, weight = 0, plain = 0;
    CreditDetail d;
    for (std::uint64_t j = 0; j < 50; ++j) {
        d.z_mean = z0;
        kernels().credit_paths(s.model.program(), run, j, 1, &plain, &weight, &d);
        d.z_mean = z1;
        kernels().credit_paths(s.model.program(), mirrored, 2 * j, 1, &loss, &weight, &d);
        CHECK(loss == plain);
        d.z_mean = z2;
        kernels().credit_paths(s.model.program(), mirrored, 2 * j + 1, 1, &loss, &weight, &d);
        for (int k = 0; k < 6; ++k) {
            CHECK(z0[k] == z1[k]);
            NEAR(z2[k], -z0[k], 1e-14, 1e-16);
        }
    }
}

TEST("contributions add up to the shortfall and replays are exact") {
    const auto& in = fixture::inputs();
    const Setup s = measure(in.config.credit.irc);
    const Pilot pilot = run_pilot(s.model, StreamKey::of(in.config.seed, 4), 16384, 0.001, 0.125);
    const CreditRun run = importance_run(s.model, StreamKey::of(in.config.seed, 2), pilot, 0.125);
    const Paths p = simulate(s.model, run, 0, 8192);
    const TailStats t = tail_stats(p.loss, p.weight, 0.001);
    double sum = 0;
    for (const double x : issuer_contributions(s.model, run, p, t.var, t.es)) sum += x;
    NEAR(sum, t.es, 1e-12, 0);
    std::vector<double> issuer(static_cast<std::size_t>(s.model.size()));
    for (std::uint64_t i = 0; i < 8192; i += 111) {
        double loss = 0, weight = 0, total = 0;
        CreditDetail d;
        d.issuer_loss = issuer.data();
        kernels().credit_paths(s.model.program(), run, i, 1, &loss, &weight, &d);
        CHECK(loss == p.loss[i] && weight == p.weight[i]);
        for (const double x : issuer) total += x;
        NEAR(total, loss, 1e-12, 1e-6);
    }
}

TEST("expected loss: closed form against section 9 and against no recovery risk") {
    const auto& in = fixture::inputs();
    NEAR(measure(in.config.credit.ec).model.expected_loss(), 2513157.5638724067, 1e-11, 0);
    NEAR(measure(in.config.credit.irc).model.expected_loss(), 1239760.9090055542, 1e-11, 0);
    // With constant recovery the expected loss is a plain probability-weighted sum.
    Setup s = measure(in.config.credit.ec);
    CopulaSpec c = s.copula;
    c.sigma_r = 0;
    const CreditModel fixed(s.obligors, c);
    double want = 0;
    for (const ObligorSpec& o : s.obligors) {
        const auto& row = c.transition[static_cast<std::size_t>(o.rating)];
        for (std::size_t k = 1; k < 8; ++k) want += row[7 - k] * o.loss[k];
        for (const auto& leg : o.legs) want += row[7] * (leg.a + leg.b * leg.recovery);
    }
    NEAR(fixed.expected_loss(), want, 1e-12, 0);
}

TEST("an asset correlation of 1 is refused, not divided by") {
    const auto& in = fixture::inputs();
    auto o = build_obligors(in.market, in.portfolio, in.config.credit.ec, nullptr);
    o[0].rho = 1.0;
    THROWS(InputError, CreditModel(o, build_copula(in.market, in.config, in.config.credit.ec, nullptr, false)));
}

TEST("a transition row that rounds to just above 1 still gives a finite threshold") {
    // The CCC row of p_3m adds up to 1 + 2^-52. Unclamped, the inverse normal of that is NaN.
    const auto& in = fixture::inputs();
    double sum = 0;
    for (std::size_t j = kStates; j-- > 1;) sum += in.market.statics.p_3m[6][j];
    CHECK(sum > 1.0);
    const Setup s = measure(in.config.credit.irc);
    const CreditProgram& p = s.model.program();
    for (int i = 0; i < p.groups * 7 * kLanes; ++i) CHECK(std::isfinite(p.a[i]));
}
