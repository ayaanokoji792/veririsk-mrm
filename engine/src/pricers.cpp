#include "veririsk/pricers.hpp"

#include <algorithm>
#include <cmath>

#include "veririsk/moments.hpp"
#include "veririsk/normal.hpp"

namespace veririsk {

double implied_vol(const MarketStatics& ms, StateView state, int underlying, double T, double k) {
    const auto u = static_cast<std::size_t>(underlying);
    const auto& ks = ms.vol_k[u];
    const auto& ts = ms.vol_t[u];
    const auto smile = [&](int e) {
        const double* v = &state[static_cast<std::size_t>(f_iv(underlying, e, 0))];
        if (k <= ks[0]) return v[0];
        if (k >= ks[kMny - 1]) return v[kMny - 1];
        std::size_t i = 1;
        while (k > ks[i]) ++i;
        const double w = (k - ks[i - 1]) / (ks[i] - ks[i - 1]);
        return (1.0 - w) * v[i - 1] + w * v[i];
    };
    if (T <= ts[0]) return smile(0);
    if (T >= ts[kExp - 1]) return smile(kExp - 1);
    int e = 1;
    while (T > ts[static_cast<std::size_t>(e)]) ++e;
    const double t0 = ts[static_cast<std::size_t>(e - 1)], t1 = ts[static_cast<std::size_t>(e)];
    const double w = (T - t0) / (t1 - t0);
    const double s0 = smile(e - 1), s1 = smile(e);
    return std::sqrt(((1.0 - w) * s0 * s0 * t0 + w * s1 * s1 * t1) / T);
}

std::vector<double> integration_knots(const MarketStatics& ms, const Position& p) {
    std::vector<double> k{0.0, p.T};
    for (const double t : ms.ois_t)
        if (t < p.T) k.push_back(t);
    for (const double t : ms.cr_t)
        if (t < p.T) k.push_back(t);
    if (p.type == PosType::Cds)
        for (const double t : p.u)
            if (t > 0.0) k.push_back(t);
    std::sort(k.begin(), k.end());
    k.erase(std::unique(k.begin(), k.end()), k.end());
    return k;
}

double price_bond(const MarketStatics& ms, const Position& p, const DiscountCurve& dc,
                  const CreditCurve& cc) {
    const auto exponent = [&](double t) { return dc.ell(t) + p.basis * t + cc.hazard(t); };
    double coupons = 0;
    for (std::size_t i = 1; i < p.u.size(); ++i) coupons += std::exp(-exponent(p.u[i]));
    double protection = 0;
    const std::vector<double> knots = integration_knots(ms, p);
    for (std::size_t s = 0; s + 1 < knots.size(); ++s) {
        const double e0 = exponent(knots[s]), e1 = exponent(knots[s + 1]);
        const double dh = cc.hazard(knots[s + 1]) - cc.hazard(knots[s]);
        protection += dh * std::exp(-e0) * moments(e1 - e0).m0;
    }
    return p.notional *
           (p.coupon / p.freq * coupons + std::exp(-exponent(p.T)) + p.recovery * protection);
}

double price_cds(const MarketStatics& ms, const Position& p, const DiscountCurve& dc,
                 const CreditCurve& cc) {
    const auto exponent = [&](double t) { return dc.ell(t) + cc.hazard(t); };
    double premium = 0;
    for (std::size_t i = 1; i < p.u.size(); ++i)
        premium += (p.u[i] - p.u[i - 1]) * std::exp(-exponent(p.u[i]));
    double protection = 0, accrued = 0;
    const std::vector<double> knots = integration_knots(ms, p);
    std::size_t period = 1;
    for (std::size_t s = 0; s + 1 < knots.size(); ++s) {
        const double a = knots[s], b = knots[s + 1];
        while (p.u[period] < b) ++period;  // the coupon period (u[period-1], u[period]] holds (a, b]
        const double e0 = exponent(a), e1 = exponent(b);
        const double mass = (cc.hazard(b) - cc.hazard(a)) * std::exp(-e0);
        const Moments m = moments(e1 - e0);
        protection += mass * m.m0;
        accrued += mass * ((a - p.u[period - 1]) * m.m0 + (b - a) * m.m1);
    }
    return p.notional *
           ((1.0 - p.recovery) * protection - p.coupon * kCdsAccrual * (premium + accrued));
}

double price_swap(const Position& p, const DiscountCurve& dc) {
    double fixed = 0;
    for (std::size_t i = 1; i < p.u.size(); ++i) fixed += dc.df(p.u[i]);
    const double floating = p.started ? p.float_accrued : dc.df(p.u[0]);
    return p.notional * (floating - dc.df(p.T) - p.coupon / p.freq * fixed);
}

double black(double w, double S, double K, double T, double r, double q, double sigma) {
    const double F = S * std::exp((r - q) * T);
    const double sd = sigma * std::sqrt(T);
    const double d1 = std::log(F / K) / sd + 0.5 * sd;
    return w * std::exp(-r * T) * (F * norm_cdf(w * d1) - K * norm_cdf(w * (d1 - sd)));
}

double price(const MarketStatics& ms, const Portfolio& pf, const Position& p, StateView state,
             int rating_override) {
    const DiscountCurve dc(ms, state);
    switch (p.type) {
        case PosType::Bond:
        case PosType::Cds: {
            const Issuer& is = pf.issuers[static_cast<std::size_t>(p.issuer)];
            const int rating = rating_override >= 0 ? rating_override : is.rating;
            if (rating == kDefaultRating) return p.notional * p.recovery;  // bonds only, rule 6
            const CreditCurve cc(ms, state, rating, is.spread_mult);
            return p.type == PosType::Bond ? price_bond(ms, p, dc, cc) : price_cds(ms, p, dc, cc);
        }
        case PosType::Irs:
            return price_swap(p, dc);
        case PosType::EqOpt: {
            const double S = state[static_cast<std::size_t>(f_eq(p.underlying))];
            const double q = ms.div_yield[static_cast<std::size_t>(p.underlying)];
            const double r = dc.zero(p.T);
            const double k = std::log(p.strike / (S * std::exp((r - q) * p.T)));
            const double sigma = implied_vol(ms, state, p.underlying, p.T, k);
            return p.notional * black(p.w, S, p.strike, p.T, r, q, sigma);
        }
    }
    throw std::logic_error("unknown position type");
}

}  // namespace veririsk
