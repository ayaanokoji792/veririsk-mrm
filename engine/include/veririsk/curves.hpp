// Discount and survival curves, linear in their knots.
#pragma once

#include <array>

#include "veririsk/types.hpp"

namespace veririsk {

/// P(t) = exp(-ell(t)); ell is piecewise linear through (0,0) and (T_k, z_k T_k), flat zero beyond.
class DiscountCurve {
public:
    DiscountCurve(const MarketStatics& ms, StateView state);
    [[nodiscard]] double ell(double t) const;
    [[nodiscard]] double df(double t) const;
    [[nodiscard]] double zero(double t) const { return ell(t) / t; }

private:
    const std::array<double, kOis>* t_;
    std::array<double, kOis> l_{};
};

/// Q(t) = exp(-H(t)); H is piecewise linear through (0,0) and (T_k, m s_k T_k / (1 - R_q)).
/// A knot that falls below the one before it is raised to it, so the hazard is never negative.
class CreditCurve {
public:
    CreditCurve(const MarketStatics& ms, StateView state, int rating, double spread_mult);
    [[nodiscard]] double hazard(double t) const;
    [[nodiscard]] double kappa() const { return kappa_; }  // dH/ds per unit time

private:
    const std::array<double, kCr>* t_;
    std::array<double, kCr> h_{};
    double kappa_ = 0;
};

/// Position of t between knots: value(t) = w0 * v[i0] + w1 * v[i1], where index -1 is the origin.
/// The batch engine stores these once per cash flow, because times never change with the market.
struct KnotWeights {
    int i0, i1;
    double w0, w1;
};
KnotWeights knot_weights(std::span<const double> knots, double t);

}  // namespace veririsk
