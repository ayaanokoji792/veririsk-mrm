#include "veririsk/scenario.hpp"

#include <algorithm>
#include <cmath>

#include "veririsk/parallel.hpp"
#include "veririsk/quantile.hpp"

namespace veririsk {
namespace {

/// Positions whose value can change when only class c moves.
constexpr unsigned groups_for(RiskClass c) {
    switch (c) {
        case RiskClass::IR: return kAllPositions;
        case RiskClass::CR: return kCreditPositions;
        case RiskClass::EQ:
        case RiskClass::VOL: return kOptions;
    }
    return kAllPositions;
}

}  // namespace

Shocks::Shocks(const History& h, int horizon) : horizon_(horizon), rows_(h.rows), move_(h.data.size()) {
    const auto lag = static_cast<std::size_t>(horizon);
    for (int f = 0; f < kFactors; ++f) {
        const double* x = h.column(f);
        double* m = move_.data() + static_cast<std::size_t>(f) * rows_;
        for (std::size_t d = lag; d < rows_; ++d) m[d] = f < kOis ? x[d] - x[d - lag] : x[d] / x[d - lag];
    }
}

void Shocks::apply(StateView base, std::size_t first, std::size_t last, unsigned class_mask,
                   StateBlock& out) const {
    for (int f = 0; f < kFactors; ++f) {
        const double x0 = base[static_cast<std::size_t>(f)];
        double* o = out.x + f * kLanes;
        if ((class_mask & bit(class_of(f))) == 0) {
            for (int l = 0; l < kLanes; ++l) o[l] = x0;
            continue;
        }
        const double* m = move_.data() + static_cast<std::size_t>(f) * rows_;
        double tail[kLanes];
        if (first + kLanes > last + 1) {
            for (std::size_t l = 0; l < kLanes; ++l) tail[l] = m[std::min(first + l, last)];
            m = tail;
        } else {
            m += first;
        }
        if (f < kOis)
            for (int l = 0; l < kLanes; ++l) o[l] = x0 + m[l];
        else
            for (int l = 0; l < kLanes; ++l) o[l] = x0 * m[l];
    }
}

void scenario_pnl(const BatchPricer& pricer, const Shocks& shocks, StateView base, std::size_t first,
                  std::size_t count, double* pnl) {
    const auto n = static_cast<std::size_t>(pricer.size());
    const std::vector<double> pv0 = pricer.value(base);
    std::vector<double> pv(n * kLanes);
    StateBlock block;
    const std::size_t last = first + count - 1;
    for (std::size_t j = 0; j < count; j += kLanes) {
        shocks.apply(base, first + j, last, kAllClasses, block);
        pricer.value(block, pv.data());
        double sum[kLanes] = {};
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t l = 0; l < kLanes; ++l) sum[l] += pv[i * kLanes + l] - pv0[i];
        for (std::size_t l = 0; l < kLanes && j + l < count; ++l) pnl[j + l] = sum[l];
    }
}

std::array<std::vector<ScenarioRow>, 2> historical_scenarios(const MarketStatics& ms, const Portfolio& pf,
                                                             const History& h, StateView base,
                                                             int horizon, int window) {
    const auto n = static_cast<std::size_t>(window), lag = static_cast<std::size_t>(horizon);
    if (h.rows < n + lag) throw InputError("history is too short for the VaR window");
    const Shocks shocks(h, horizon);
    const std::size_t first = h.rows - n;
    std::array<std::vector<ScenarioRow>, 2> out;
    for (const Book book : {Book::Trading, Book::Banking}) {
        const BatchPricer pricer(ms, pf, BatchPricer::in_book(pf, book));
        const auto np = static_cast<std::size_t>(pricer.size());
        const std::vector<double> pv0 = pricer.value(base);
        auto& rows = out[static_cast<std::size_t>(book)];
        rows.resize(n);
        for (std::size_t j = 0; j < n; ++j) rows[j] = {first + j - lag, first + j, 0, {}};
        parallel_for((n + kLanes - 1) / kLanes, 4, [&](std::size_t lo, std::size_t hi) {
            StateBlock block;
            std::vector<double> pv(np * kLanes);
            for (std::size_t b = lo; b < hi; ++b) {
                const std::size_t j = b * kLanes;
                // One full revaluation, then one per class with the other classes held.
                for (int c = -1; c < kClasses; ++c) {
                    const auto cls = static_cast<RiskClass>(std::max(c, 0));
                    for (std::size_t i = 0; i < np; ++i) std::fill_n(&pv[i * kLanes], kLanes, pv0[i]);
                    shocks.apply(base, first + j, h.rows - 1, c < 0 ? kAllClasses : bit(cls), block);
                    pricer.value(block, pv.data(), c < 0 ? kAllPositions : groups_for(cls));
                    for (std::size_t l = 0; l < kLanes && j + l < n; ++l) {
                        double sum = 0;
                        for (std::size_t i = 0; i < np; ++i) sum += pv[i * kLanes + l] - pv0[i];
                        (c < 0 ? rows[j + l].pnl : rows[j + l].alone[static_cast<std::size_t>(c)]) = sum;
                    }
                }
            }
        });
    }
    return out;
}

std::vector<BacktestRow> backtest(const MarketStatics& ms, const Portfolio& pf, const History& h,
                                  const Config& cfg) {
    const auto days = static_cast<std::size_t>(cfg.backtest_days), window = static_cast<std::size_t>(cfg.window);
    if (h.rows < days + window + 1) throw InputError("history is too short for the backtest");
    const Shocks shocks(h, 1);
    const BatchPricer pricer(ms, pf, BatchPricer::in_book(pf, Book::Trading));
    std::vector<BacktestRow> out(days);
    const std::size_t first = h.rows - 1 - days;
    parallel_for(days, 4, [&](std::size_t lo, std::size_t hi) {
        std::vector<double> loss(window);
        for (std::size_t i = lo; i < hi; ++i) {
            const std::size_t t = first + i;
            const MarketState base = h.row(t);
            BacktestRow& r = out[i];
            r.day = t;
            scenario_pnl(pricer, shocks, base, t + 1 - window, window, loss.data());
            for (double& x : loss) x = -x;
            std::sort(loss.begin(), loss.end());
            r.var = hist_var(loss, cfg.var_alpha_bp);
            r.var_low = hist_var(loss, cfg.es_alpha_bp);
            r.es = hist_es(loss, cfg.es_alpha_bp);
            const std::vector<double> v0 = pricer.value(base), v1 = pricer.value(h.row(t + 1));
            for (std::size_t p = 0; p < v0.size(); ++p) r.pnl += v1[p] - v0[p];
        }
    });
    return out;
}

Sensitivities sensitivities(const BatchPricer& pricer, StateView state, const GreekBumps& b,
                            bool second_order) {
    Sensitivities s;
    s.n = static_cast<std::size_t>(pricer.size());
    s.base = pricer.value(state);
    s.first.assign(s.n * kFactors, 0.0);
    s.gamma.assign(s.n * kEq, 0.0);
    s.conv_ir.assign(s.n, 0.0);
    s.conv_cr.assign(s.n, 0.0);

    StateBlock block;
    block.set_all(state);
    std::vector<double> pv(s.n * kLanes);
    const auto reset = [&] {
        for (std::size_t i = 0; i < s.n; ++i) std::fill_n(&pv[i * kLanes], kLanes, s.base[i]);
    };
    // Four factors per block: lanes 2k and 2k+1 hold the up and the down bump of factor k.
    const auto run = [&](int from, int to, double unit, RiskClass cls, auto size) {
        for (int f = from; f < to; f += kLanes / 2) {
            const int m = std::min(kLanes / 2, to - f);
            for (int k = 0; k < m; ++k) {
                block.at(f + k, 2 * k) += size(f + k);
                block.at(f + k, 2 * k + 1) -= size(f + k);
            }
            reset();
            pricer.value(block, pv.data(), groups_for(cls));
            for (std::size_t i = 0; i < s.n; ++i)
                for (int k = 0; k < m; ++k) {
                    const double* v = &pv[i * kLanes + static_cast<std::size_t>(2 * k)];
                    const double h2 = size(f + k);
                    s.first[i * kFactors + static_cast<std::size_t>(f + k)] = unit * (v[0] - v[1]) / (2.0 * h2);
                    if (cls == RiskClass::EQ)
                        s.gamma[i * kEq + static_cast<std::size_t>(f + k - f_eq(0))] =
                            (v[0] - 2.0 * s.base[i] + v[1]) / (h2 * h2);
                }
            for (int k = 0; k < m; ++k)
                block.at(f + k, 2 * k) = block.at(f + k, 2 * k + 1) = state[static_cast<std::size_t>(f + k)];
        }
    };
    run(f_ois(0), f_ois(kOis), kBp, RiskClass::IR, [&](int) { return b.rate_abs; });
    run(f_cr(0, 0), f_cr(kRatings, 0), kBp, RiskClass::CR, [&](int) { return b.spread_abs; });
    run(f_eq(0), f_eq(kEq), 1.0, RiskClass::EQ,
        [&](int f) { return b.spot_rel * state[static_cast<std::size_t>(f)]; });
    run(f_iv(0, 0, 0), kFactors, 0.01, RiskClass::VOL, [&](int) { return b.vol_abs; });

    if (second_order) {
        const double h = b.convexity_abs;
        for (int f = 0; f < f_eq(0); ++f) {
            const int lane = f < kOis ? 0 : 2;
            block.at(f, lane) += h;
            block.at(f, lane + 1) -= h;
        }
        pricer.value(block, pv.data());
        for (std::size_t i = 0; i < s.n; ++i) {
            const double* v = &pv[i * kLanes];
            s.conv_ir[i] = (v[0] - 2.0 * s.base[i] + v[1]) / (h * h);
            s.conv_cr[i] = (v[2] - 2.0 * s.base[i] + v[3]) / (h * h);
        }
    }
    return s;
}

namespace {
/// Curve move at time t: linear between tenors, flat outside them.
double move_at(std::span<const double> tenors, const double* move, double t) {
    if (t <= tenors.front()) return move[0];
    if (t >= tenors.back()) return move[tenors.size() - 1];
    std::size_t i = 1;
    while (t > tenors[i]) ++i;
    const double w = (t - tenors[i - 1]) / (tenors[i] - tenors[i - 1]);
    return (1.0 - w) * move[i - 1] + w * move[i];
}
}  // namespace

std::vector<ExplainRow> explain(const MarketStatics& ms, const Portfolio& pf, const History& h,
                                const Config& cfg) {
    const auto days = static_cast<std::size_t>(cfg.explain_days);
    if (h.rows < days + 1) throw InputError("history is too short for P&L explain");
    const BatchPricer pricer(ms, pf, BatchPricer::in_book(pf, Book::Trading));
    const auto n = static_cast<std::size_t>(pricer.size());
    std::vector<ExplainRow> out(days);
    const std::size_t first = h.rows - 1 - days;
    parallel_for(days, 4, [&](std::size_t lo, std::size_t hi) {
        std::vector<double> pv(n * kLanes);
        StateBlock block;
        for (std::size_t d = lo; d < hi; ++d) {
            const std::size_t t = first + d;
            const MarketState x0 = h.row(t), x1 = h.row(t + 1);
            ExplainRow& r = out[d];
            r.day = t;
            const Sensitivities s = sensitivities(pricer, x0, cfg.greeks, true);

            // Lanes 0-3: one class moves. Lane 4: everything moves.
            block.set_all(x0);
            for (int f = 0; f < kFactors; ++f)
                block.at(f, static_cast<int>(class_of(f))) = block.at(f, 4) = x1[static_cast<std::size_t>(f)];
            pricer.value(block, pv.data());
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t c = 0; c < kClasses; ++c) r.alone[c] += pv[i * kLanes + c] - s.base[i];
                r.pnl += pv[i * kLanes + 4] - s.base[i];
            }

            std::array<double, kFactors> dx{};
            for (std::size_t f = 0; f < kFactors; ++f) dx[f] = x1[f] - x0[f];
            for (std::size_t i = 0; i < n; ++i) {
                const Position& p = pf.positions[static_cast<std::size_t>(pricer.selection()[i])];
                std::array<double, kClasses> e{};
                for (int f = 0; f < kFactors; ++f) {
                    const RiskClass c = class_of(f);
                    const double unit = c == RiskClass::EQ ? 1.0 : c == RiskClass::VOL ? 0.01 : kBp;
                    e[static_cast<std::size_t>(c)] += s.at(i, f) * (dx[static_cast<std::size_t>(f)] / unit);
                }
                const double dz = move_at(ms.ois_t, &dx[0], p.T);
                e[0] += 0.5 * s.conv_ir[i] * dz * dz;
                if (p.is_credit()) {
                    const int rating = pf.issuers[static_cast<std::size_t>(p.issuer)].rating;
                    if (rating != kDefaultRating) {
                        const double ds = move_at(ms.cr_t, &dx[static_cast<std::size_t>(f_cr(rating, 0))], p.T);
                        e[1] += 0.5 * s.conv_cr[i] * ds * ds;
                    }
                }
                for (std::size_t u = 0; u < kEq; ++u) {
                    const double dS = dx[static_cast<std::size_t>(f_eq(static_cast<int>(u)))];
                    e[2] += 0.5 * s.gamma[i * kEq + u] * dS * dS;
                }
                for (std::size_t c = 0; c < kClasses; ++c) r.explained[c] += e[c];
            }
            r.cross = r.residual = r.pnl;
            for (std::size_t c = 0; c < kClasses; ++c) {
                r.cross -= r.alone[c];
                r.residual -= r.explained[c];
            }
        }
    });
    return out;
}

std::vector<LadderRow> ladder(const Market& m, const Portfolio& pf, const Config& cfg) {
    std::vector<LadderRow> out;
    for (const Book book : {Book::Trading, Book::Banking}) {
        const BatchPricer pricer(m.statics, pf, BatchPricer::in_book(pf, book));
        const auto n = static_cast<std::size_t>(pricer.size());
        const std::vector<double> pv0 = pricer.value(m.state);
        const std::size_t begin = out.size();
        for (const double x : cfg.ladder_spot)
            for (const double y : cfg.ladder_vol) out.push_back({book, true, x, y, 0});
        for (const double x : cfg.ladder_rate)
            for (const double y : cfg.ladder_spread) out.push_back({book, false, x, y, 0});
        StateBlock block;
        std::vector<double> pv(n * kLanes);
        for (std::size_t j = begin; j < out.size(); j += kLanes) {
            block.set_all(m.state);
            const auto lanes = static_cast<int>(std::min<std::size_t>(kLanes, out.size() - j));
            for (int l = 0; l < lanes; ++l) {
                const LadderRow& r = out[j + static_cast<std::size_t>(l)];
                for (int f = 0; f < kFactors; ++f) {
                    double& v = block.at(f, l);
                    switch (class_of(f)) {
                        case RiskClass::IR: v += r.spot_vol ? 0.0 : r.x * kBp; break;
                        case RiskClass::CR: v *= r.spot_vol ? 1.0 : r.y; break;
                        case RiskClass::EQ: v *= r.spot_vol ? 1.0 + r.x / 100.0 : 1.0; break;
                        case RiskClass::VOL: v *= r.spot_vol ? r.y : 1.0; break;
                    }
                }
            }
            pricer.value(block, pv.data());
            for (int l = 0; l < lanes; ++l)
                for (std::size_t i = 0; i < n; ++i)
                    out[j + static_cast<std::size_t>(l)].pnl += pv[i * kLanes + static_cast<std::size_t>(l)] - pv0[i];
        }
    }
    return out;
}

MarketState stressed_state(const Market& m, const StressScenario& s) {
    MarketState x = m.state;
    const auto at = [&](int f) -> double& { return x[static_cast<std::size_t>(f)]; };
    for (int i = 0; i < kOis; ++i) at(f_ois(i)) += s.ois_add[static_cast<std::size_t>(i)];
    for (int r = 0; r < kRatings; ++r)
        for (int i = 0; i < kCr; ++i) at(f_cr(r, i)) *= s.spread_mult[static_cast<std::size_t>(r)];
    for (int u = 0; u < kEq; ++u) {
        at(f_eq(u)) *= s.spot_mult[static_cast<std::size_t>(u)];
        for (int e = 0; e < kExp; ++e)
            for (int k = 0; k < kMny; ++k) at(f_iv(u, e, k)) *= s.vol_mult[static_cast<std::size_t>(e)];
    }
    return x;
}

StressValues stress_values(const Market& m, const Portfolio& pf, const StressScenario& s) {
    const BatchPricer base(m.statics, pf, BatchPricer::all(pf));
    const BatchPricer stressed(m.statics, pf, BatchPricer::all(pf), s.bond_basis_add);
    return {base.value(m.state), stressed.value(stressed_state(m, s))};
}

}  // namespace veririsk
