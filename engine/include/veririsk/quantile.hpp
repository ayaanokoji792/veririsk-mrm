// Order-statistic risk measures. Every rank is computed in integers: 0.99 * 500 is not reliably 495.
#pragma once

#include <cstdint>
#include <span>
#include <vector>

namespace veririsk {

/// 1-based rank of the predictive VaR: ((n+1) a + 9999) div 10000, so that a new loss exceeds it
/// with probability at most 1 - a.
std::int64_t var_rank(std::int64_t n, int alpha_bp);

/// `sorted` holds losses in increasing order.
double hist_var(std::span<const double> sorted, int alpha_bp);
/// Acerbi-Tasche expected shortfall, coherent when n * alpha is not whole.
double hist_es(std::span<const double> sorted, int alpha_bp);
/// Distribution-free 95% interval from binomial ranks.
void hist_var_interval(std::span<const double> sorted, int alpha_bp, double& lo, double& hi);

struct TailStats {
    double var = 0, se = 0, lo = 0, hi = 0, es = 0;
};

/// Weighted tail quantile, expected shortfall and quantile interval at tail probability tau
/// (section 5, "Estimators and errors"). An empty `weight` means equal weights.
/// With `paired`, paths 2j and 2j+1 are an antithetic pair: they are dependent, so the error is
/// computed from the n/2 pair averages. Using the n paths instead would misstate it.
TailStats tail_stats(std::span<const double> loss, std::span<const double> weight, double tau,
                     bool paired = false);

/// First loss, from the largest down, at which the running sum of w/n exceeds tail.
double tail_quantile(std::span<const double> loss, std::span<const double> weight, double tail);

}  // namespace veririsk
