#include "veririsk/quantile.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace veririsk {
namespace {

constexpr std::int64_t kBase = 10000;

double at_rank(std::span<const double> sorted, std::int64_t k) {
    const auto n = static_cast<std::int64_t>(sorted.size());
    return sorted[static_cast<std::size_t>(std::clamp<std::int64_t>(k, 1, n) - 1)];
}

/// Smallest k with P(Binomial(n, p) <= k) >= q.
std::int64_t binomial_quantile(std::int64_t n, double p, double q) {
    const double dn = static_cast<double>(n);
    double cdf = 0;
    for (std::int64_t k = 0; k <= n; ++k) {
        const double dk = static_cast<double>(k);
        cdf += std::exp(std::lgamma(dn + 1) - std::lgamma(dk + 1) - std::lgamma(dn - dk + 1) +
                        dk * std::log(p) + (dn - dk) * std::log1p(-p));
        if (cdf >= q) return k;
    }
    return n;
}

/// Largest losses first, sorted only as deep as anyone asks. A 99.9% quantile of 524,288 losses
/// needs the top thousand in order; sorting the rest would be most of the work for nothing.
class DescendingTail {
public:
    DescendingTail(std::span<const double> loss, std::span<const double> weight) {
        if (loss.empty()) throw std::invalid_argument("tail statistics need at least one path");
        items_.resize(loss.size());
        for (std::size_t i = 0; i < loss.size(); ++i)
            items_[i] = {loss[i], weight.empty() ? 1.0 : weight[i]};
        extend(std::max<std::size_t>(4096, loss.size() / 256));
    }
    /// First loss at which the running sum of w/n exceeds `tail`.
    double quantile(double tail) {
        const double n = static_cast<double>(items_.size());
        double sum = 0;
        for (std::size_t j = 0;; ++j) {
            if (j == items_.size()) return items_.back().loss;  // tail >= total weight
            if (j == sorted_) extend(2 * sorted_);
            sum += items_[j].weight;
            if (sum / n > tail) return items_[j].loss;
        }
    }

private:
    struct Item {
        double loss, weight;
    };
    void extend(std::size_t m) {
        m = std::min(m, items_.size());
        const auto bigger = [](const Item& a, const Item& b) { return a.loss > b.loss; };
        const auto from = items_.begin() + static_cast<std::ptrdiff_t>(sorted_);
        const auto to = items_.begin() + static_cast<std::ptrdiff_t>(m);
        if (to != items_.end()) std::nth_element(from, to, items_.end(), bigger);
        std::sort(from, to, bigger);
        sorted_ = m;
    }
    std::vector<Item> items_;
    std::size_t sorted_ = 0;
};

}  // namespace

std::int64_t var_rank(std::int64_t n, int alpha_bp) { return ((n + 1) * alpha_bp + kBase - 1) / kBase; }

double hist_var(std::span<const double> sorted, int alpha_bp) {
    return at_rank(sorted, var_rank(static_cast<std::int64_t>(sorted.size()), alpha_bp));
}

double hist_es(std::span<const double> sorted, int alpha_bp) {
    const auto n = static_cast<std::int64_t>(sorted.size());
    const std::int64_t k = (n * alpha_bp + kBase - 1) / kBase;
    double sum = 0;
    for (std::int64_t i = k + 1; i <= n; ++i) sum += at_rank(sorted, i);
    // k - n alpha and n (1 - alpha), both exact in ten-thousandths
    const auto part = static_cast<double>(k * kBase - n * alpha_bp) / kBase;
    const auto mass = static_cast<double>(n * (kBase - alpha_bp)) / kBase;
    return (sum + part * at_rank(sorted, k)) / mass;
}

void hist_var_interval(std::span<const double> sorted, int alpha_bp, double& lo, double& hi) {
    const auto n = static_cast<std::int64_t>(sorted.size());
    const double p = static_cast<double>(alpha_bp) / static_cast<double>(kBase);
    lo = at_rank(sorted, binomial_quantile(n, p, 0.025));
    hi = at_rank(sorted, binomial_quantile(n, p, 0.975) + 1);
}

double tail_quantile(std::span<const double> loss, std::span<const double> weight, double tail) {
    return DescendingTail(loss, weight).quantile(tail);
}

TailStats tail_stats(std::span<const double> loss, std::span<const double> weight, double tau,
                     bool paired) {
    const std::size_t n = loss.size();
    const double dn = static_cast<double>(n);
    DescendingTail tail(loss, weight);
    TailStats t;
    t.var = tail.quantile(tau);

    // One pass for the ES and for the error of the exceedance probability.
    double excess = 0, y1 = 0, y2 = 0;
    const std::size_t step = paired ? 2 : 1;
    if (n % step != 0) throw std::invalid_argument("antithetic runs need an even number of paths");
    for (std::size_t i = 0; i < n; i += step) {
        double y = 0;
        for (std::size_t j = i; j < i + step; ++j) {
            if (!(loss[j] > t.var)) continue;
            const double w = weight.empty() ? 1.0 : weight[j];
            excess += w * (loss[j] - t.var);
            y += w;
        }
        y /= static_cast<double>(step);
        y1 += y;
        y2 += y * y;
    }
    const double m = dn / static_cast<double>(step);
    const double mean = y1 / m;
    const double s = std::sqrt(std::max(0.0, y2 / m - mean * mean) / m);
    t.es = t.var + excess / (tau * dn);
    t.lo = tail.quantile(tau + 1.96 * s);
    t.hi = tail.quantile(tau - 1.96 * s);
    t.se = (t.hi - t.lo) / 3.92;
    return t;
}

}  // namespace veririsk
