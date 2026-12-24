#include "veririsk/batch.hpp"

#include <cmath>
#include <numeric>

#include "veririsk/pricers.hpp"

namespace veririsk {

std::vector<int> BatchPricer::all(const Portfolio& pf) {
    std::vector<int> s(pf.positions.size());
    std::iota(s.begin(), s.end(), 0);
    return s;
}
std::vector<int> BatchPricer::in_book(const Portfolio& pf, Book book) {
    std::vector<int> s;
    for (std::size_t i = 0; i < pf.positions.size(); ++i)
        if (pf.positions[i].book == book) s.push_back(static_cast<int>(i));
    return s;
}

BatchPricer::BatchPricer(const MarketStatics& ms, const Portfolio& pf, std::vector<int> selection,
                         double extra_basis)
    : selection_(std::move(selection)), kernels_(&kernels()) {
    const auto zero_node = [&](double t) {
        const KnotWeights k = knot_weights(ms.ois_t, t);
        Node n{};
        n.il0 = k.i0 + 1;
        n.il1 = k.i1 + 1;
        n.wl0 = k.w0;
        n.wl1 = k.w1;
        return n;
    };
    const auto add = [&](const Node& n, const Segment& s = {}) {
        nodes_.push_back(n);
        segments_.push_back(s);
    };
    const auto here = [&] { return static_cast<std::int32_t>(nodes_.size()); };

    for (std::size_t i = 0; i < selection_.size(); ++i) {
        const Position& p = pf.positions[static_cast<std::size_t>(selection_[i])];
        const auto pos = static_cast<std::int32_t>(i);
        switch (p.type) {
            case PosType::Bond:
            case PosType::Cds: {
                const Issuer& is = pf.issuers[static_cast<std::size_t>(p.issuer)];
                if (is.rating == kDefaultRating) {
                    fixed_.push_back({pos, p.notional * p.recovery});
                    break;
                }
                const bool cds = p.type == PosType::Cds;
                const double basis = cds ? 0.0 : p.basis + extra_basis;
                const double kappa = is.spread_mult / (1.0 - ms.recovery_quote);
                const auto credit_node = [&](double t) {
                    Node n = zero_node(t);
                    const KnotWeights k = knot_weights(ms.cr_t, t);
                    const int base = 1 + is.rating * kCr;
                    n.ih0 = k.i0 < 0 ? 0 : base + k.i0;
                    n.ih1 = base + k.i1;
                    n.wh0 = kappa * k.w0;
                    n.wh1 = kappa * k.w1;
                    n.bt = basis * t;
                    return n;
                };
                CreditRec r{};
                r.pos = pos;
                r.cds = cds ? 1 : 0;
                r.notional = p.notional;
                r.coupon = cds ? p.coupon * kCdsAccrual : p.coupon / p.freq;
                r.recovery = p.recovery;
                r.cf0 = here();
                if (!cds)
                    for (std::size_t j = 1; j + 1 < p.u.size(); ++j) add(credit_node(p.u[j]));
                r.cf1 = r.kn0 = here();
                const std::vector<double> knots = integration_knots(ms, p);
                std::size_t period = 1;
                for (std::size_t j = 1; j < knots.size(); ++j) {
                    const double a = knots[j - 1], b = knots[j];
                    Segment s{};
                    if (cds) {
                        while (p.u[period] < b) ++period;
                        s.a_us = a - p.u[period - 1];
                        s.delta = b - a;
                        s.pay = p.u[period] == b ? p.u[period] - p.u[period - 1] : 0.0;
                    }
                    add(credit_node(b), s);
                }
                r.kn1 = here();
                credit_.push_back(r);
                break;
            }
            case PosType::Irs: {
                SwapRec r{};
                r.pos = pos;
                r.notional = p.notional;
                r.coupon = p.coupon / p.freq;
                r.floating = p.float_accrued;
                r.start = -1;
                if (!p.started) {
                    r.start = here();
                    add(zero_node(p.u[0]));
                }
                r.n0 = here();
                for (std::size_t j = 1; j < p.u.size(); ++j) add(zero_node(p.u[j]));
                r.n1 = here();
                swaps_.push_back(r);
                break;
            }
            case PosType::EqOpt: {
                const auto u = static_cast<std::size_t>(p.underlying);
                OptionRec r{};
                r.pos = pos;
                r.underlying = p.underlying;
                r.node = zero_node(p.T);
                r.quantity = p.notional;
                r.w = p.w;
                r.strike = p.strike;
                r.log_strike = std::log(p.strike);
                r.T = p.T;
                r.sqrt_T = std::sqrt(p.T);
                r.q = ms.div_yield[u];
                const auto& ts = ms.vol_t[u];
                if (p.T <= ts[0]) {
                    r.e0 = r.e1 = 0;
                } else if (p.T >= ts[kExp - 1]) {
                    r.e0 = r.e1 = kExp - 1;
                } else {
                    std::size_t e = 1;
                    while (p.T > ts[e]) ++e;
                    const double w = (p.T - ts[e - 1]) / (ts[e] - ts[e - 1]);
                    r.e0 = static_cast<std::int32_t>(e) - 1;
                    r.e1 = static_cast<std::int32_t>(e);
                    r.v0 = (1.0 - w) * ts[e - 1];
                    r.v1 = w * ts[e];
                }
                for (std::size_t k = 0; k < kMny; ++k) {
                    r.k[k] = ms.vol_k[u][k];
                    r.inv_dk[k] = k == 0 ? 0.0 : 1.0 / (ms.vol_k[u][k] - ms.vol_k[u][k - 1]);
                }
                options_.push_back(r);
                break;
            }
        }
    }

    BookProgram& b = program_;
    b.n_pos = static_cast<std::int32_t>(selection_.size());
    for (std::size_t i = 0; i < kOis; ++i) b.ois_t[i] = ms.ois_t[i];
    for (std::size_t i = 0; i < kCr; ++i) b.cr_t[i] = ms.cr_t[i];
    b.nodes = nodes_.data();
    b.segments = segments_.data();
    b.credit = credit_.data();
    b.n_credit = static_cast<std::int32_t>(credit_.size());
    b.swaps = swaps_.data();
    b.n_swaps = static_cast<std::int32_t>(swaps_.size());
    b.options = options_.data();
    b.n_options = static_cast<std::int32_t>(options_.size());
    b.fixed = fixed_.data();
    b.n_fixed = static_cast<std::int32_t>(fixed_.size());
}

std::vector<double> BatchPricer::value(StateView state) const {
    StateBlock block;
    block.set_all(state);
    const auto n = static_cast<std::size_t>(size());
    std::vector<double> lanes(n * kLanes), out(n);
    value(block, lanes.data());
    for (std::size_t i = 0; i < n; ++i) out[i] = lanes[i * kLanes];
    return out;
}

}  // namespace veririsk
