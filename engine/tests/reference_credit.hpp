// One credit path computed the plain way: scalar, in the order and with the formulas of section 5,
// probabilities through erfc, the tilt by bisection. It shares only the random numbers and the
// scalar normal functions with the engine, so it is what the vector kernel is tested against. The
// microbenchmark also uses it as the "before" of the kernel's speed.
#pragma once

#include <array>
#include <cmath>
#include <vector>

#include "veririsk/credit.hpp"
#include "veririsk/normal.hpp"
#include "veririsk/philox.hpp"

namespace reference {

struct Settings {
    veririsk::StreamKey key;
    bool importance = false, antithetic = false;
    std::array<double, 6> mu{};
    double x = 0, defensive = 0;
};
struct Path {
    double loss = 0, weight = 1, theta = 0;
    std::vector<double> issuer;
};

inline double uniform(const veririsk::StreamKey& key, std::uint64_t path, int step, int d) {
    const std::uint64_t ctr[4] = {static_cast<std::uint64_t>(d / 4), static_cast<std::uint64_t>(step), path, 0};
    std::uint64_t out[4];
    veririsk::philox4x64(ctr, key.seed, key.stream, out);
    return veririsk::philox_uniform(out[d % 4]);
}

/// Cholesky factor of the correlation, computed here so the engine's is not trusted.
inline veririsk::Matrix6 factor(const veririsk::Matrix6& a) {
    veririsk::Matrix6 l{};
    for (std::size_t j = 0; j < 6; ++j) {
        double d = a[j][j];
        for (std::size_t k = 0; k < j; ++k) d -= l[j][k] * l[j][k];
        l[j][j] = std::sqrt(d);
        for (std::size_t i = j + 1; i < 6; ++i) {
            double s = a[i][j];
            for (std::size_t k = 0; k < j; ++k) s -= l[i][k] * l[j][k];
            l[i][j] = s / l[j][j];
        }
    }
    return l;
}

inline Path simulate(const std::vector<veririsk::ObligorSpec>& obligors, const veririsk::CopulaSpec& c,
                     const Settings& run, std::uint64_t index) {
    using namespace veririsk;
    const std::size_t n = obligors.size();
    const std::uint64_t draw = run.antithetic ? index / 2 : index;
    const bool mirror = run.antithetic && index % 2 == 1;
    const bool shifted = run.importance && static_cast<double>(index % 4096) >= run.defensive * 4096;
    const auto u = [&](int step, int d) {
        const double v = uniform(run.key, draw, step, d);
        return mirror ? 1.0 - v : v;
    };
    static thread_local Matrix6 cached_corr{}, L{};
    if (cached_corr != c.corr) {
        cached_corr = c.corr;
        L = factor(c.corr);
    }

    struct Cell {
        std::array<double, 8> p{}, l{};
        double psi = 0;
    };
    std::vector<Cell> cells;
    double mu_z = 0;
    for (int s = 0; s < c.steps; ++s) {
        std::array<double, 6> z{}, psi{};
        for (int d = 0; d < c.factors; ++d) {
            const auto k = static_cast<std::size_t>(d);
            z[k] = norm_inv(u(s, d)) + (shifted ? run.mu[k] : 0.0);
            mu_z += run.mu[k] * z[k] - 0.5 * run.mu[k] * run.mu[k];
        }
        for (std::size_t i = 0; i < 6; ++i)
            for (std::size_t k = 0; k <= i; ++k) psi[i] += L[i][k] * z[k];
        double stretch = 1;
        if (c.student_t) {
            const int last = c.factors + 2 * static_cast<int>(n);
            stretch = std::sqrt(-2.0 * std::log(u(s, last) * u(s, last + 1)) / 4.0);
        }
        for (const ObligorSpec& o : obligors) {
            Cell cell;
            cell.psi = psi[static_cast<std::size_t>(o.sector)];
            double end_or_worse = 0, before = 0;
            for (std::size_t k = 0; k < 8; ++k) {
                end_or_worse += c.transition[static_cast<std::size_t>(o.rating)][7 - k];
                double cum = 1;
                if (k < 7) {
                    const double p = std::min(1.0, end_or_worse);
                    const double theta = c.student_t ? t4_inv(p) * stretch : norm_inv(p);
                    cum = norm_cdf((theta - std::sqrt(o.rho) * cell.psi) / std::sqrt(1 - o.rho));
                }
                cell.p[k] = cum - before;
                cell.l[k] = o.loss[k];
                before = cum;
            }
            cell.l[0] = 0;
            for (const auto& leg : o.legs) cell.l[0] += leg.a + leg.b * leg.recovery;
            cells.push_back(cell);
        }
    }

    Path out;
    out.issuer.assign(n, 0.0);
    const auto psi_prime = [&](double theta) {
        double sum = 0;
        for (const Cell& cell : cells) {
            double s0 = 0, s1 = 0;
            for (std::size_t k = 0; k < 8; ++k) {
                const double q = cell.p[k] * std::exp(theta * cell.l[k]);
                s0 += q;
                s1 += q * cell.l[k];
            }
            sum += s1 / s0;
        }
        return sum;
    };
    if (run.importance && psi_prime(0) < run.x) {
        double lo = 0, hi = 500 / run.x;
        if (psi_prime(hi) < run.x) {
            lo = hi;
        } else {
            for (int i = 0; i < 200 && hi - lo > 0; ++i) {
                const double mid = 0.5 * (lo + hi);
                if (mid == lo || mid == hi) break;
                (psi_prime(mid) < run.x ? lo : hi) = mid;
            }
        }
        out.theta = 0.5 * (lo + hi);
    }
    const double tilt = shifted ? out.theta : 0.0;
    double mean_recovery_loss = 0, log_mgf = 0;
    for (std::size_t j = 0; j < cells.size(); ++j) {
        const int s = static_cast<int>(j / n);
        const std::size_t i = j % n;
        const Cell& cell = cells[j];
        std::array<double, 8> q{};
        double norm = 0, mgf = 0;
        for (std::size_t k = 0; k < 8; ++k) {
            q[k] = cell.p[k] * std::exp(tilt * cell.l[k]);
            norm += q[k];
            mgf += cell.p[k] * std::exp(out.theta * cell.l[k]);
        }
        log_mgf += std::log(mgf);
        const double eps = u(s, c.factors + 2 * static_cast<int>(i));
        std::size_t state = 0;
        double cum = q[0] / norm;
        while (state < 7 && eps > cum) cum += q[++state] / norm;
        mean_recovery_loss += cell.l[state];
        double loss = cell.l[state];
        if (state == 0) {
            const double xi = norm_inv(u(s, c.factors + 2 * static_cast<int>(i) + 1));
            const double G = std::sqrt(c.rho_r) * cell.psi + std::sqrt(1 - c.rho_r) * xi;
            loss = 0;
            for (const auto& leg : obligors[i].legs)
                loss += leg.a + leg.b * norm_cdf(norm_inv(leg.recovery) * std::sqrt(1 + c.sigma_r * c.sigma_r) +
                                                 c.sigma_r * G);
        }
        out.issuer[i] += loss;
        out.loss += loss;
    }
    if (run.importance) {
        const double lambda = mu_z + out.theta * mean_recovery_loss - log_mgf;
        out.weight = 1 / (run.defensive + (1 - run.defensive) * std::exp(lambda));
    }
    return out;
}

}  // namespace reference
