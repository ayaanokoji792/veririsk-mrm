#include "veririsk/study.hpp"

#include <array>
#include <chrono>
#include <cmath>

#include "veririsk/credit.hpp"
#include "veririsk/importance.hpp"
#include "veririsk/parallel.hpp"
#include "veririsk/quantile.hpp"

namespace veririsk {
namespace {

struct Method {
    const char* name;
    bool importance, antithetic;
};
constexpr std::array<Method, 4> kMethods{
    {{"naive", false, false}, {"antithetic", false, true}, {"is", true, false}, {"is_antithetic", true, true}}};

struct Spread {
    double mean = 0, sd = 0;
};
Spread spread(const std::vector<double>& x) {
    Spread s;
    for (const double v : x) s.mean += v;
    s.mean /= static_cast<double>(x.size());
    for (const double v : x) s.sd += (v - s.mean) * (v - s.mean);
    s.sd = std::sqrt(s.sd / static_cast<double>(x.size() - 1));
    return s;
}

/// One-thread cost of a path under each method: the fastest of 40 rounds, the methods taking turns so
/// that a busy moment on the machine cannot fall on one of them alone.
std::array<double, 4> microseconds_per_path(const CreditModel& model, const std::array<CreditRun, 4>& runs) {
    constexpr std::int64_t kPaths = 4096;
    std::vector<double> loss(kPaths), weight(kPaths);
    std::array<double, 4> best;
    best.fill(1e300);
    for (int round = 0; round < 40; ++round)
        for (std::size_t k = 0; k < runs.size(); ++k) {
            const auto t0 = std::chrono::steady_clock::now();
            kernels().credit_paths(model.program(), runs[k], 0, kPaths, loss.data(), weight.data(), nullptr);
            const std::chrono::duration<double, std::micro> dt = std::chrono::steady_clock::now() - t0;
            best[k] = std::min(best[k], dt.count() / static_cast<double>(kPaths));
        }
    return best;
}

}  // namespace

std::vector<StudyRow> variance_study(const Market& m, const Portfolio& pf, const Config& cfg, std::int64_t n,
                                     int replications) {
    std::vector<StudyRow> out;
    const double tau = static_cast<double>(10000 - cfg.credit.alpha_bp) / 10000.0;
    const std::string bp = std::to_string(cfg.credit.alpha_bp);
    const auto reps = static_cast<std::size_t>(replications);
    int stream = 8;
    for (const CreditMeasure* measure : {&cfg.credit.ec, &cfg.credit.irc}) {
        const CreditModel model(build_obligors(m, pf, *measure, nullptr),
                                build_copula(m, cfg, *measure, nullptr, false));
        const Pilot pilot = run_pilot(model, StreamKey::of(cfg.seed, measure->pilot_stream), cfg.credit.n_pilot, tau,
                                      cfg.credit.defensive);
        std::array<CreditRun, 4> runs;
        for (std::size_t k = 0; k < runs.size(); ++k) {
            if (kMethods[k].importance) runs[k] = importance_run(model, {}, pilot, cfg.credit.defensive);
            runs[k].antithetic = kMethods[k].antithetic;
        }
        const std::array<double, 4> cost = microseconds_per_path(model, runs);
        std::array<Spread, 3> plain{};
        for (std::size_t k = 0; k < runs.size(); ++k) {
            const Method& method = kMethods[k];
            CreditRun& run = runs[k];
            std::array<std::vector<double>, 3> value, se;
            for (auto& v : value) v.resize(reps);
            for (auto& v : se) v.resize(reps);
            for (std::size_t r = 0; r < reps; ++r) {
                run.key = StreamKey::of(cfg.seed, stream, static_cast<int>(r) + 1);
                const Paths p = simulate(model, run, 0, n);
                const TailStats t = tail_stats(p.loss, p.weight, tau, method.antithetic);
                const MeanStats mean = mean_loss(p, method.antithetic);
                value[0][r] = t.var;
                se[0][r] = t.se;
                value[1][r] = t.es;
                value[2][r] = mean.mean;
                se[2][r] = mean.se;
            }
            for (std::size_t s = 0; s < 3; ++s) {
                const Spread v = spread(value[s]);
                if (k == 0) plain[s] = v;
                StudyRow row;
                row.measure = measure->name;
                row.method = method.name;
                row.statistic = s == 0 ? "var_" + bp : s == 1 ? "es_" + bp : "mean_loss";
                row.n = n;
                row.replications = replications;
                row.mean = v.mean;
                row.sd = v.sd;
                row.reported_se = spread(se[s]).mean;
                row.se_ratio = v.sd / plain[s].sd;
                row.variance_ratio = 1.0 / (row.se_ratio * row.se_ratio);
                // The log of a sample standard deviation has standard error 1 / sqrt(2 (R - 1)); the two
                // runs use the same draws, so treating them as independent is conservative.
                const double half = k == 0
                                        ? 0.0
                                        : 1.96 * 2.0 * std::sqrt(2.0 / (2.0 * static_cast<double>(replications - 1)));
                row.ratio_lo = row.variance_ratio * std::exp(-half);
                row.ratio_hi = row.variance_ratio * std::exp(half);
                row.us_per_path = cost[k];
                row.efficiency = row.variance_ratio * cost[0] / cost[k];
                out.push_back(row);
            }
        }
        ++stream;
    }
    return out;
}

}  // namespace veririsk
