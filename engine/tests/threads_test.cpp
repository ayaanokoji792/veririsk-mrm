#include <atomic>
#include <stdexcept>

#include "check.hpp"
#include "fixture.hpp"
#include "veririsk/credit.hpp"
#include "veririsk/importance.hpp"
#include "veririsk/parallel.hpp"
#include "veririsk/scenario.hpp"

using namespace veririsk;

TEST("results do not depend on the number of threads") {
    const auto& in = fixture::inputs();
    const History h = read_history(fixture::data / "history.csv", in.market.statics);
    Config cfg = in.config;
    cfg.backtest_days = 24;
    cfg.explain_days = 16;
    const CreditMeasure& m = cfg.credit.irc;
    const CreditModel model(build_obligors(in.market, in.portfolio, m, nullptr),
                            build_copula(in.market, cfg, m, nullptr, false));
    struct Result {
        Pilot pilot;
        Paths paths;
        MeanStats mean;
        std::vector<double> numbers;
    };
    const auto run = [&](int threads) {
        set_threads(threads);
        Result r;
        r.pilot = run_pilot(model, StreamKey::of(cfg.seed, 4), 8192, 0.001, 0.125);
        r.paths = simulate(model, importance_run(model, StreamKey::of(cfg.seed, 2), r.pilot, 0.125), 0, 20480);
        r.mean = mean_loss(r.paths);
        for (const auto& x : backtest(in.market.statics, in.portfolio, h, cfg))
            r.numbers.insert(r.numbers.end(), {x.var, x.var_low, x.es, x.pnl});
        for (const auto& x : explain(in.market.statics, in.portfolio, h, cfg))
            r.numbers.insert(r.numbers.end(), {x.pnl, x.cross, x.residual});
        for (const auto& book : historical_scenarios(in.market.statics, in.portfolio, h, in.market.state, 10, 500))
            for (const auto& x : book) r.numbers.insert(r.numbers.end(), {x.pnl, x.alone[0], x.alone[3]});
        set_threads(0);
        return r;
    };
    const Result one = run(1);
    for (const int threads : {2, 3, 8}) {
        const Result r = run(threads);
        CHECK(r.pilot.x == one.pilot.x && r.pilot.mu == one.pilot.mu);
        CHECK(r.paths.loss == one.paths.loss && r.paths.weight == one.paths.weight);
        CHECK(r.mean.mean == one.mean.mean && r.mean.se == one.mean.se);
        CHECK(r.numbers == one.numbers);
    }
}

TEST("every index runs once, and an exception reaches the caller") {
    set_threads(4);
    std::vector<std::atomic<int>> hits(1003);
    parallel_for(hits.size(), 7, [&](std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i) ++hits[i];
    });
    bool once = true;
    for (const auto& x : hits) once = once && x == 1;
    CHECK(once);
    THROWS(std::runtime_error, parallel_for(100, 1, [](std::size_t lo, std::size_t) {
               if (lo == 37) throw std::runtime_error("x");
           }));
    parallel_for(0, 1, [](std::size_t, std::size_t) { throw std::runtime_error("never called"); });
    set_threads(0);
}
