#include "veririsk/curves.hpp"

#include <algorithm>
#include <cmath>

namespace veririsk {

KnotWeights knot_weights(std::span<const double> knots, double t) {
    const int n = static_cast<int>(knots.size());
    if (t <= knots[0]) return {-1, 0, 0.0, t / knots[0]};
    if (t >= knots[knots.size() - 1]) return {-1, n - 1, 0.0, t / knots[knots.size() - 1]};
    const auto hi = static_cast<int>(std::lower_bound(knots.begin(), knots.end(), t) - knots.begin());
    const double a = knots[static_cast<std::size_t>(hi - 1)], b = knots[static_cast<std::size_t>(hi)];
    const double w = (t - a) / (b - a);
    return {hi - 1, hi, 1.0 - w, w};
}

namespace {
double interpolate(std::span<const double> knots, std::span<const double> v, double t) {
    const KnotWeights k = knot_weights(knots, t);
    return (k.i0 >= 0 ? k.w0 * v[static_cast<std::size_t>(k.i0)] : 0.0) +
           k.w1 * v[static_cast<std::size_t>(k.i1)];
}
}  // namespace

DiscountCurve::DiscountCurve(const MarketStatics& ms, StateView state) : t_(&ms.ois_t) {
    for (std::size_t i = 0; i < kOis; ++i) l_[i] = state[i] * ms.ois_t[i];
}
double DiscountCurve::ell(double t) const { return interpolate(*t_, l_, t); }
double DiscountCurve::df(double t) const { return std::exp(-ell(t)); }

CreditCurve::CreditCurve(const MarketStatics& ms, StateView state, int rating, double spread_mult)
    : t_(&ms.cr_t), kappa_(spread_mult / (1.0 - ms.recovery_quote)) {
    double floor = 0.0;
    for (int i = 0; i < kCr; ++i) {
        const auto s = static_cast<std::size_t>(i);
        floor = std::max(floor, kappa_ * state[static_cast<std::size_t>(f_cr(rating, i))] * ms.cr_t[s]);
        h_[s] = floor;
    }
}
double CreditCurve::hazard(double t) const { return interpolate(*t_, h_, t); }

}  // namespace veririsk
