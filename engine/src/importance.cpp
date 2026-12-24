#include "veririsk/importance.hpp"

#include <numeric>

#include "veririsk/parallel.hpp"
#include "veririsk/quantile.hpp"

namespace veririsk {
namespace {

/// Weighted mean, over paths with loss >= x, of whatever `width` numbers replaying a path gives.
/// Partial sums are kept per block and added in block order.
template <class Replay>
std::vector<double> tail_mean(const Paths& p, double x, std::size_t width, Replay&& replay) {
    constexpr std::size_t kBlock = 4096;
    const std::size_t n = p.loss.size(), blocks = (n + kBlock - 1) / kBlock;
    std::vector<double> part(blocks * (width + 1), 0.0);
    parallel_for(n, kBlock, [&](std::size_t lo, std::size_t hi) {
        std::vector<double> v(width);
        double* sum = &part[lo / kBlock * (width + 1)];
        for (std::size_t i = lo; i < hi; ++i) {
            if (!(p.loss[i] >= x)) continue;
            replay(i, v.data());
            const double w = p.weight.empty() ? 1.0 : p.weight[i];
            for (std::size_t j = 0; j < width; ++j) sum[j] += w * v[j];
            sum[width] += w;
        }
    });
    std::vector<double> total(width + 1, 0.0);
    for (std::size_t b = 0; b < blocks; ++b)
        for (std::size_t j = 0; j <= width; ++j) total[j] += part[b * (width + 1) + j];
    for (std::size_t j = 0; j < width; ++j) total[j] /= total[width];
    total.pop_back();
    return total;
}

std::array<double, kSectors> tail_factors(const CreditModel& model, const CreditRun& run, std::uint64_t first,
                                          const Paths& p, double x) {
    const auto mean = tail_mean(p, x, kSectors, [&](std::size_t i, double* v) {
        double loss = 0, weight = 0;
        CreditDetail d;
        d.z_mean = v;
        kernels().credit_paths(model.program(), run, first + i, 1, &loss, &weight, &d);
    });
    std::array<double, kSectors> out{};
    std::copy(mean.begin(), mean.end(), out.begin());
    return out;
}

}  // namespace

CreditRun importance_run(const CreditModel& model, StreamKey key, const Pilot& pilot, double defensive) {
    CreditRun run;
    run.key = key;
    for (std::size_t d = 0; d < kSectors; ++d) run.mu[d] = pilot.mu[d];
    run.x = pilot.x;
    run.defensive = defensive;
    if (!(pilot.x > 0.0)) throw InputError("the pilot found no positive tail loss, so there is nothing to tilt towards");
    model.tabulate_guess(run);
    return run;
}

Pilot run_pilot(const CreditModel& model, StreamKey key, std::int64_t n, double tail, double defensive) {
    CreditRun plain;
    plain.key = key;
    const Paths a = simulate(model, plain, 0, n);
    Pilot first;
    first.x = tail_quantile(a.loss, {}, 0.01);
    first.mu = tail_factors(model, plain, 0, a, first.x);

    const CreditRun shifted = importance_run(model, key, first, defensive);
    const auto start = static_cast<std::uint64_t>(n);
    const Paths b = simulate(model, shifted, start, n);
    Pilot second;
    second.x = tail_quantile(b.loss, b.weight, tail);
    second.mu = tail_factors(model, shifted, start, b, second.x);
    return second;
}

std::vector<double> issuer_contributions(const CreditModel& model, const CreditRun& run, const Paths& paths,
                                         double q, double es) {
    const auto n = static_cast<std::size_t>(model.size());
    std::vector<double> share = tail_mean(paths, q, n, [&](std::size_t i, double* v) {
        double loss = 0, weight = 0;
        CreditDetail d;
        d.issuer_loss = v;
        kernels().credit_paths(model.program(), run, i, 1, &loss, &weight, &d);
    });
    const double total = std::accumulate(share.begin(), share.end(), 0.0);
    for (double& x : share) x *= es / total;
    return share;
}

}  // namespace veririsk
