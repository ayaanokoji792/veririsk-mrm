#include <numeric>
#include <random>

#include "check.hpp"
#include "veririsk/quantile.hpp"

using namespace veririsk;

TEST("ranks are exact integers") {
    CHECK(var_rank(500, 9900) == 496);
    CHECK(var_rank(500, 9750) == 489);
    CHECK(var_rank(250, 9900) == 249);
    CHECK(var_rank(99, 9900) == 99);
    // The defining property: (n + 1 - k) / (n + 1) <= 1 - a, and rank k - 1 would break it.
    for (std::int64_t n = 1; n < 3000; ++n)
        for (const int a : {9000, 9750, 9900, 9990}) {
            const std::int64_t k = var_rank(n, a);
            CHECK((n + 1 - k) * 10000 <= (10000 - a) * (n + 1));
            CHECK((n + 2 - k) * 10000 > (10000 - a) * (n + 1));
        }
}

TEST("expected shortfall equals the integral of the quantile function") {
    std::mt19937_64 rng(3);
    std::normal_distribution<double> g;
    for (const int n : {7, 100, 500}) {
        std::vector<double> x(static_cast<std::size_t>(n));
        for (double& v : x) v = g(rng);
        std::sort(x.begin(), x.end());
        for (const int a : {7500, 9750, 9900}) {
            // Average the step function over (alpha, 1) exactly, in units of 1 / (10000 n).
            double sum = 0;
            for (std::int64_t i = 0; i < n; ++i) {
                const std::int64_t lo = std::max<std::int64_t>(i * 10000, std::int64_t{n} * a), hi = (i + 1) * 10000;
                if (hi > lo) sum += static_cast<double>(hi - lo) * x[static_cast<std::size_t>(i)];
            }
            NEAR(hist_es(x, a), sum / static_cast<double>(std::int64_t{n} * (10000 - a)), 1e-13, 1e-15);
        }
    }
}

TEST("tail statistics equal a full sort") {
    std::mt19937_64 rng(4);
    std::normal_distribution<double> g;
    std::uniform_real_distribution<double> u;
    for (const bool weighted : {false, true}) {
        const std::size_t n = 40000;
        std::vector<double> x(n), w(weighted ? n : 0);
        for (double& v : x) v = std::exp(g(rng));
        for (double& v : w) v = 2 * u(rng);
        std::vector<std::size_t> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return x[a] > x[b]; });
        const auto weight = [&](std::size_t i) { return weighted ? w[i] : 1.0; };
        for (const double tau : {0.001, 0.01, 0.3, 0.6}) {
            double sum = 0, q = 0;
            for (const std::size_t i : order) {
                sum += weight(i);
                if (sum / static_cast<double>(n) > tau) {
                    q = x[i];
                    break;
                }
            }
            double es = 0;
            for (std::size_t i = 0; i < n; ++i) es += weight(i) * std::max(0.0, x[i] - q);
            const TailStats t = tail_stats(x, w, tau);
            NEAR(t.var, q, 0, 0);
            NEAR(t.es, q + es / (tau * static_cast<double>(n)), 1e-13, 0);
            CHECK(t.lo <= t.var && t.var <= t.hi);
        }
    }
}

TEST("reported errors match the real spread, for independent and for paired paths") {
    std::mt19937_64 rng(5);
    std::normal_distribution<double> g;
    for (const bool paired : {false, true}) {
        double s1 = 0, s2 = 0, reported = 0;
        constexpr int kReps = 400;
        for (int r = 0; r < kReps; ++r) {
            std::vector<double> x(4000);
            for (std::size_t i = 0; i < x.size(); i += 2) {
                x[i] = g(rng);
                x[i + 1] = paired ? -x[i] : g(rng);
            }
            const TailStats t = tail_stats(x, {}, 0.4, paired);  // near the centre, where pairing matters
            s1 += t.var;
            s2 += t.var * t.var;
            reported += t.se / kReps;
        }
        const double sd = std::sqrt(s2 / kReps - s1 * s1 / kReps / kReps);
        NEAR(reported / sd, 1, 0, 0.15);
    }
}

TEST("degenerate samples") {
    const std::vector<double> one{3.0}, flat(1000, 2.0);
    CHECK(tail_stats(one, {}, 0.001).var == 3.0);
    CHECK(tail_stats(flat, {}, 0.001).var == 2.0 && tail_stats(flat, {}, 0.001).es == 2.0);
    THROWS(std::invalid_argument, tail_stats({}, {}, 0.01));
    const std::vector<double> odd{1, 2, 3};
    THROWS(std::invalid_argument, tail_stats(odd, {}, 0.1, true));
}
