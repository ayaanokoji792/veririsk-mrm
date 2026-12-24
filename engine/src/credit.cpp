#include "veririsk/credit.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "veririsk/dates.hpp"
#include "veririsk/linalg.hpp"
#include "veririsk/normal.hpp"
#include "veririsk/parallel.hpp"
#include "veririsk/pricers.hpp"

namespace veririsk {
namespace {
constexpr std::int64_t kBlock = 4096;
std::size_t z(std::int64_t i) { return static_cast<std::size_t>(i); }
}  // namespace

CreditModel::CreditModel(const std::vector<ObligorSpec>& obligors, const CopulaSpec& c) {
    if (obligors.empty()) throw InputError("no credit positions in the books covered");
    const std::size_t n = obligors.size(), groups = (n + kLanes - 1) / kLanes, padded = groups * kLanes;
    if (c.steps < 1 || c.steps > 64) throw InputError("credit steps must be 1 to 64");

    a_.assign(groups * 7 * kLanes, -1e6);  // padding always ends in the top state
    b_.assign(padded, 0.0);
    loss_.assign(groups * kStates * kLanes, 0.0);
    loss_max_.assign(padded, 0.0);
    sector_.assign(padded, 0);
    leg0_.push_back(0);

    const double spread = std::sqrt(1.0 + c.sigma_r * c.sigma_r);
    double el = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const ObligorSpec& o = obligors[i];
        if (!(o.rho < 1.0)) throw InputError("an asset correlation of 1 leaves no idiosyncratic risk to simulate");
        const std::size_t g = i / kLanes, lane = i % kLanes;
        const double root = std::sqrt(1.0 - o.rho);
        source_.push_back(o.source);
        sector_[i] = o.sector;
        b_[i] = std::sqrt(o.rho) / root;

        std::array<double, kStates> loss = o.loss;
        loss[0] = 0;
        for (const auto& leg : o.legs) {
            loss[0] += leg.a + leg.b * leg.recovery;
            legs_.push_back({leg.a, leg.b, norm_inv(leg.recovery) * spread});
        }
        leg0_.push_back(static_cast<std::int32_t>(legs_.size()));

        const auto& row = c.transition[static_cast<std::size_t>(o.rating)];
        double cum = 0;
        for (std::size_t k = 0; k < 7; ++k) {
            cum += row[static_cast<std::size_t>(state_to_rating(static_cast<int>(k)))];
            const double p = std::min(cum, 1.0);
            const double theta = c.student_t ? t4_inv(p) : norm_inv(p);
            a_[(g * 7 + k) * kLanes + lane] = std::clamp(theta / root, -1e6, 1e6);
        }
        for (std::size_t k = 0; k < kStates; ++k) {
            loss_[(g * kStates + k) * kLanes + lane] = loss[k];
            loss_max_[i] = k == 0 ? loss[k] : std::max(loss_max_[i], loss[k]);
        }

        // Expected loss: migrations are a weighted sum; in default, recovery and default are
        // dependent through the sector factor, which takes one bivariate normal per position.
        for (std::size_t k = 1; k < kStates; ++k)
            el += row[static_cast<std::size_t>(state_to_rating(static_cast<int>(k)))] * loss[k];
        const double pd = row[kDefaultRating];
        const double r = -c.sigma_r * std::sqrt(c.rho_r * o.rho / (1.0 + c.sigma_r * c.sigma_r));
        for (const auto& leg : o.legs)
            el += pd * leg.a + leg.b * phi2(norm_inv(leg.recovery), norm_inv(pd), r);
    }
    expected_loss_ = el * c.steps;

    const Matrix6 chol = cholesky<kSectors>(c.corr);
    program_.n = static_cast<std::int32_t>(n);
    program_.groups = static_cast<std::int32_t>(groups);
    program_.steps = c.steps;
    program_.student_t = c.student_t ? 1 : 0;
    program_.factors = c.factors;
    program_.a = a_.data();
    program_.b = b_.data();
    program_.sector = sector_.data();
    program_.loss = loss_.data();
    program_.loss_max = loss_max_.data();
    for (std::size_t i = 0; i < kSectors; ++i)
        for (std::size_t j = 0; j < kSectors; ++j) program_.chol[i][j] = chol[i][j];
    program_.legs = legs_.data();
    program_.leg0 = leg0_.data();
    program_.sigma_r = c.sigma_r;
    program_.sqrt_rho_r = std::sqrt(c.rho_r);
    program_.sqrt_1m_rho_r = std::sqrt(1.0 - c.rho_r);
}

namespace {
/// Calls visit(issuer, probability[8], loss[8]) at sector factors psi. Gaussian copula.
template <class F>
void for_each_conditional(const CreditProgram& m, const double* psi, F&& visit) {
    for (int i = 0; i < m.n; ++i) {
        const int g = i / kLanes, lane = i % kLanes;
        std::array<double, kStates> p{}, l{};
        double before = 0;
        for (int k = 0; k < kStates; ++k) {
            const double cum = k == 7 ? 1.0 : norm_cdf(m.a[(g * 7 + k) * kLanes + lane] - m.b[i] * psi[m.sector[i]]);
            p[static_cast<std::size_t>(k)] = std::max(0.0, cum - before);
            l[static_cast<std::size_t>(k)] = m.loss[(g * kStates + k) * kLanes + lane];
            before = cum;
        }
        visit(i, p, l);
    }
}
}  // namespace

double CreditModel::conditional_loss(std::span<const double, kSectors> psi) const {
    double sum = 0;
    for_each_conditional(program_, psi.data(), [&](int, const auto& p, const auto& l) {
        for (std::size_t k = 0; k < kStates; ++k) sum += p[k] * l[k];
    });
    return sum;
}

void CreditModel::tabulate_guess(CreditRun& run) const {
    // From good years (t = -1) to far beyond the shift (t = 3): the conditional mean rises with t.
    for (int node = 0; node < kGuessNodes; ++node) {
        const double t = -1.0 + 0.25 * node;
        std::array<double, kSectors> psi{};
        for (std::size_t r = 0; r < kSectors; ++r)
            for (std::size_t d = 0; d <= r && d < static_cast<std::size_t>(program_.factors); ++d)
                psi[r] += program_.chol[r][d] * t * run.mu[d];
        const auto tilted = [&](double theta) {
            double sum = 0;
            for_each_conditional(program_, psi.data(), [&](int i, const auto& p, const auto& l) {
                double s0 = 0, s1 = 0;
                for (std::size_t k = 0; k < kStates; ++k) {
                    const double q = p[k] * std::exp(theta * (l[k] - program_.loss_max[i]));
                    s0 += q;
                    s1 += q * l[k];
                }
                sum += s1 / s0;
            });
            return sum * program_.steps;
        };
        double lo = 0, hi = 500.0 / run.x;
        for (int i = 0; i < 30; ++i) {
            const double mid = 0.5 * (lo + hi);
            (tilted(mid) < run.x ? lo : hi) = mid;
        }
        const double mean = tilted(0.0);
        // The table must increase in the mean even for a book with offsetting positions.
        run.guess_mean[node] = node == 0 ? mean : std::max(mean, run.guess_mean[node - 1] + 1e-9 * run.x);
        run.guess_theta[node] = 0.5 * (lo + hi);
    }
}

std::vector<ObligorSpec> build_obligors(const Market& m, const Portfolio& pf, const CreditMeasure& measure,
                                        const StressScenario* stress) {
    std::vector<ObligorSpec> out;
    for (std::size_t i = 0; i < pf.issuers.size(); ++i) {
        const Issuer& is = pf.issuers[i];
        if (is.rating == kDefaultRating) continue;
        ObligorSpec o;
        o.source = static_cast<int>(i);
        o.rating = is.rating;
        o.sector = is.sector;
        o.rho = is.rho;
        for (const Position& p : pf.positions) {
            if (!p.is_credit() || p.issuer != static_cast<int>(i) || !measure.books[static_cast<std::size_t>(p.book)])
                continue;
            const double now = price(m.statics, pf, p, m.state);
            for (int k = 1; k < kStates; ++k)
                o.loss[static_cast<std::size_t>(k)] += now - price(m.statics, pf, p, m.state, state_to_rating(k));
            const double recovery = p.recovery * (stress != nullptr ? stress->recovery_mult : 1.0);
            const double N = p.notional;
            if (p.type == PosType::Bond) {
                o.legs.push_back({now, -N, recovery});  // V - N R
            } else {
                // V - N[(1 - R) - c y (0 - U_0)]: protection pays, less the coupon accrued so far
                const double accrued = p.coupon * kCdsAccrual * (0.0 - p.u[0]);
                o.legs.push_back({now - N * (1.0 - accrued), N, recovery});
            }
        }
        if (o.legs.empty()) continue;
        if (stress != nullptr) o.rho += stress->rho_kappa * (1.0 - o.rho);
        out.push_back(std::move(o));
    }
    return out;
}

CopulaSpec build_copula(const Market& m, const Config& cfg, const CreditMeasure& measure,
                        const StressScenario* stress, bool student_t) {
    CopulaSpec c;
    c.corr = m.statics.sector_corr;
    c.transition = measure.annual ? m.statics.p_1y : m.statics.p_3m;
    if (stress != nullptr) {
        const double w = stress->corr_lambda;
        for (auto& row : c.corr)
            for (double& x : row) x = (1.0 - w) * x + w;
        c.transition = measure.annual ? stress->p_1y : stress->p_3m;
    }
    c.steps = measure.steps;
    c.sigma_r = cfg.credit.sigma_r;
    c.rho_r = cfg.credit.rho_r;
    c.student_t = student_t;
    return c;
}

std::vector<ObligorSpec> benchmark_obligors(const Market& m, int n) {
    Portfolio pf;
    Position p;
    p.type = PosType::Bond;
    p.issuer = 0;
    p.notional = 1e9 / n;
    p.coupon = 0.05;
    p.freq = 2;
    p.recovery = 0.4;
    const int maturity = parse_date("2031-06-30");
    for (const int d : schedule(maturity, p.freq, m.statics.asof))
        p.u.push_back(static_cast<double>(d - m.statics.asof) / kDaysPerYear);
    p.T = p.u.back();

    std::array<ObligorSpec, 3> kinds;
    for (int j = 0; j < 3; ++j) {
        ObligorSpec& o = kinds[static_cast<std::size_t>(j)];
        o.rating = 3 + j;  // BBB, BB, B
        o.rho = 0.2;
        pf.issuers = {Issuer{"BENCH", o.rating, 0, o.rho, 1.0}};
        const double now = price(m.statics, pf, p, m.state);
        for (int k = 1; k < kStates; ++k)
            o.loss[static_cast<std::size_t>(k)] = now - price(m.statics, pf, p, m.state, state_to_rating(k));
        o.legs.push_back({now, -p.notional, p.recovery});
    }
    std::vector<ObligorSpec> out;
    for (int i = 0; i < n; ++i) {
        out.push_back(kinds[static_cast<std::size_t>(i % 3)]);
        out.back().source = i;
    }
    return out;
}

CopulaSpec benchmark_copula(const Market& m) {
    CopulaSpec c;
    for (std::size_t i = 0; i < kSectors; ++i) c.corr[i][i] = 1.0;
    c.transition = m.statics.p_1y;
    c.factors = 1;
    return c;
}

Paths simulate(const CreditModel& model, const CreditRun& run, std::uint64_t first, std::int64_t n) {
    Paths out;
    out.loss.resize(z(n));
    const bool is = run.x > 0.0;
    if (is) out.weight.resize(z(n));
    const Kernels& k = kernels();
    parallel_for(z(n), z(kBlock), [&](std::size_t lo, std::size_t hi) {
        k.credit_paths(model.program(), run, first + lo, static_cast<std::int64_t>(hi - lo), out.loss.data() + lo,
                       is ? out.weight.data() + lo : nullptr, nullptr);
    });
    return out;
}

MeanStats mean_loss(const Paths& p, bool paired) {
    const std::size_t n = p.loss.size(), step = paired ? 2 : 1;
    double s1 = 0, s2 = 0;
    for (std::size_t b = 0; b < n; b += z(kBlock)) {
        double b1 = 0, b2 = 0;
        for (std::size_t i = b; i < std::min(n, b + z(kBlock)); i += step) {
            double y = 0;
            for (std::size_t j = i; j < i + step; ++j) y += p.weight.empty() ? p.loss[j] : p.weight[j] * p.loss[j];
            y /= static_cast<double>(step);
            b1 += y;
            b2 += y * y;
        }
        s1 += b1;
        s2 += b2;
    }
    const double m = static_cast<double>(n / step), mean = s1 / m;
    return {mean, std::sqrt(std::max(0.0, s2 / m - mean * mean) / m)};
}

}  // namespace veririsk
