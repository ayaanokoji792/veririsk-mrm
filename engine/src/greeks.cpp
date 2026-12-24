#include "veririsk/greeks.hpp"

#include <cmath>
#include <functional>

#include "veririsk/moments.hpp"
#include "veririsk/normal.hpp"
#include "veririsk/pricers.hpp"

namespace veririsk {
namespace {

struct OptionInputs {
    double S, r, q, sigma;
};
OptionInputs option_inputs(const MarketStatics& ms, const Position& p, StateView state) {
    const DiscountCurve dc(ms, state);
    OptionInputs o{};
    o.S = state[static_cast<std::size_t>(f_eq(p.underlying))];
    o.q = ms.div_yield[static_cast<std::size_t>(p.underlying)];
    o.r = dc.zero(p.T);
    const double k = std::log(p.strike / (o.S * std::exp((o.r - o.q) * p.T)));
    o.sigma = implied_vol(ms, state, p.underlying, p.T, k);
    return o;
}

/// The segment sums I, A, B, E, J of section 6, plus the coupon sums.
struct LegSums {
    double A = 0, B = 0, E = 0, J = 0;
    double u_d = 0;      // sum of U_i D_i (bond) or tau_i U_i D_i (CDS)
    double t_dn = 0;     // T D_n
};
LegSums leg_sums(const MarketStatics& ms, const Position& p, const DiscountCurve& dc,
                 const CreditCurve& cc) {
    const auto exponent = [&](double t) { return dc.ell(t) + p.basis * t + cc.hazard(t); };
    const bool cds = p.type == PosType::Cds;
    LegSums s;
    for (std::size_t i = 1; i < p.u.size(); ++i) {
        const double tau = cds ? kCdsAccrual * (p.u[i] - p.u[i - 1]) : 1.0;
        s.u_d += tau * p.u[i] * std::exp(-exponent(p.u[i]));
    }
    s.t_dn = p.T * std::exp(-exponent(p.T));
    const std::vector<double> knots = integration_knots(ms, p);
    std::size_t period = 1;
    for (std::size_t k = 0; k + 1 < knots.size(); ++k) {
        const double a = knots[k], b = knots[k + 1], d = b - a;
        const double e0 = exponent(a), e1 = exponent(b);
        const double D = std::exp(-e0), mass = (cc.hazard(b) - cc.hazard(a)) * D;
        const Moments m = moments(e1 - e0);
        s.A += mass * (a * m.m0 + d * m.m1);
        s.B += D * d * m.m0;
        if (!cds) continue;
        while (p.u[period] < b) ++period;
        const double us = p.u[period - 1];
        s.E += D * d * ((a - us) * m.m0 + d * m.m1);
        s.J += mass * (a * (a - us) * m.m0 + d * (2.0 * a - us) * m.m1 + d * d * m.m2);
    }
    return s;
}

}  // namespace

Greeks analytic_greeks(const MarketStatics& ms, const Portfolio& pf, const Position& p,
                       StateView state) {
    Greeks g;
    const DiscountCurve dc(ms, state);
    const double N = p.notional, T = p.T, c = p.coupon, R = p.recovery;
    switch (p.type) {
        case PosType::Bond: {
            const Issuer& is = pf.issuers[static_cast<std::size_t>(p.issuer)];
            if (is.rating == kDefaultRating) return g;
            const CreditCurve cc(ms, state, is.rating, is.spread_mult);
            const LegSums s = leg_sums(ms, p, dc, cc);
            const double common = -c / p.freq * s.u_d - s.t_dn;
            g.dv01 = kBp * N * (common - R * s.A);
            g.cs01 = kBp * N * cc.kappa() * (common + R * (s.B - s.A));
            return g;
        }
        case PosType::Cds: {
            const Issuer& is = pf.issuers[static_cast<std::size_t>(p.issuer)];
            const CreditCurve cc(ms, state, is.rating, is.spread_mult);
            const LegSums s = leg_sums(ms, p, dc, cc);
            const double y = kCdsAccrual;
            g.dv01 = kBp * N * (-(1.0 - R) * s.A + c * (s.u_d + y * s.J));
            g.cs01 = kBp * N * cc.kappa() * ((1.0 - R) * (s.B - s.A) + c * (s.u_d - y * (s.E - s.J)));
            return g;
        }
        case PosType::Irs: {
            double sum = 0;
            for (std::size_t i = 1; i < p.u.size(); ++i) sum += p.u[i] * dc.df(p.u[i]);
            double v = T * dc.df(T) + c / p.freq * sum;
            if (!p.started) v -= p.u[0] * dc.df(p.u[0]);
            g.dv01 = kBp * N * v;
            return g;
        }
        case PosType::EqOpt: {
            const OptionInputs o = option_inputs(ms, p, state);
            const double sd = o.sigma * std::sqrt(T);
            const double d1 = std::log(o.S * std::exp((o.r - o.q) * T) / p.strike) / sd + 0.5 * sd;
            const double carry = std::exp(-o.q * T);
            g.delta = N * p.w * carry * norm_cdf(p.w * d1);
            g.gamma = N * carry * norm_pdf(d1) / (o.S * sd);
            g.vega = 0.01 * N * o.S * carry * norm_pdf(d1) * std::sqrt(T);
            g.dv01 = kBp * N * p.w * p.strike * T * std::exp(-o.r * T) * norm_cdf(p.w * (d1 - sd));
            return g;
        }
    }
    return g;
}

Greeks factor_greeks(const MarketStatics& ms, const Portfolio& pf, const Position& p,
                     StateView state, const GreekBumps& b) {
    // Shift factors [from, to) by h and revalue.
    const auto value = [&](int from, int to, double h) {
        MarketState x{};
        for (std::size_t f = 0; f < kFactors; ++f) x[f] = state[f];
        for (int f = from; f < to; ++f) x[static_cast<std::size_t>(f)] += h;
        return price(ms, pf, p, x);
    };
    const auto central = [&](int from, int to, double h) {
        return (value(from, to, h) - value(from, to, -h)) / (2.0 * h);
    };
    Greeks g;
    g.dv01 = kBp * central(f_ois(0), f_ois(kOis), b.rate_abs);
    if (p.is_credit()) g.cs01 = kBp * central(f_cr(0, 0), f_cr(kRatings, 0), b.spread_abs);
    if (p.type == PosType::EqOpt) {
        const int e = f_eq(p.underlying), v = f_iv(p.underlying, 0, 0);
        const double h = b.spot_rel * state[static_cast<std::size_t>(e)];
        const double up = value(e, e + 1, h), mid = value(e, e, 0), dn = value(e, e + 1, -h);
        g.delta = (up - dn) / (2.0 * h);
        g.gamma = (up - 2.0 * mid + dn) / (h * h);
        g.vega = 0.01 * central(v, v + kExp * kMny, b.vol_abs);
    }
    return g;
}

Greeks bumped_greeks(const MarketStatics& ms, const Portfolio& pf, const Position& p,
                     StateView state, const GreekBumps& b) {
    if (p.type != PosType::EqOpt) return factor_greeks(ms, pf, p, state, b);
    const OptionInputs o = option_inputs(ms, p, state);
    const auto v = [&](double dS, double dr, double ds) {
        return p.notional * black(p.w, o.S + dS, p.strike, p.T, o.r + dr, o.q, o.sigma + ds);
    };
    const double h = b.spot_rel * o.S;
    Greeks g;
    g.delta = (v(h, 0, 0) - v(-h, 0, 0)) / (2.0 * h);
    g.gamma = (v(h, 0, 0) - 2.0 * v(0, 0, 0) + v(-h, 0, 0)) / (h * h);
    g.vega = 0.01 * (v(0, 0, b.vol_abs) - v(0, 0, -b.vol_abs)) / (2.0 * b.vol_abs);
    g.dv01 = kBp * (v(0, b.rate_abs, 0) - v(0, -b.rate_abs, 0)) / (2.0 * b.rate_abs);
    return g;
}

}  // namespace veririsk
