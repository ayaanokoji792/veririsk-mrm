#include <cstring>

#include "check.hpp"
#include "fixture.hpp"
#include "veririsk/commands.hpp"
#include "veririsk/kernels.hpp"
#include "veririsk/moments.hpp"
#include "veririsk/normal.hpp"

using namespace veririsk;

namespace {
const char* const kIsas[] = {"baseline", "avx2", "avx512"};

std::vector<double> grid(double lo, double hi, int n) {
    std::vector<double> x;
    for (int i = 0; i < n; ++i) x.push_back(lo + (hi - lo) * (i + 0.37) / n);
    return x;
}
}  // namespace

TEST("frozen vectors") { run_selftest(fixture::golden / "vectors.json"); }

TEST("vector functions agree with libm on every instruction set") {
    int found = 0;
    for (const char* isa : kIsas) {
        const Kernels* k = kernels_named(isa);
        if (k == nullptr) continue;
        ++found;
        std::vector<double> y;
        const auto apply = [&](auto f, const std::vector<double>& x) {
            y.assign(x.size(), 0);
            f(x.data(), y.data(), static_cast<std::int64_t>(x.size()));
        };
        auto x = grid(-700, 700, 20011);
        apply(k->exp_n, x);
        for (std::size_t i = 0; i < x.size(); ++i) NEAR(y[i], std::exp(x[i]), 4e-16, 0);
        x = grid(-1, 1, 5003);
        apply(k->exp_n, x);
        for (std::size_t i = 0; i < x.size(); ++i) NEAR(y[i], std::exp(x[i]), 4e-16, 0);
        x = grid(-300, 300, 20011);
        for (double& v : x) v = std::pow(10.0, v);
        apply(k->log_n, x);
        for (std::size_t i = 0; i < x.size(); ++i) NEAR(y[i], std::log(x[i]), 4e-16, 0);
        x = grid(0.5, 2, 5003);  // near 1, where log loses digits if done carelessly
        apply(k->log_n, x);
        for (std::size_t i = 0; i < x.size(); ++i) NEAR(y[i], std::log(x[i]), 5e-16, 0);
        x = grid(-37, 9, 20011);
        apply(k->cdf_n, x);
        for (std::size_t i = 0; i < x.size(); ++i) NEAR(y[i], norm_cdf(x[i]), 3e-15 + x[i] * x[i] * 0x1p-52, 0);
        x = grid(0, 1, 20011);
        for (const double p : {1e-300, 1e-20, 1e-12, 1.4e-11, 1.3e-11, 0x1p-53, 0.075, 0.925, 0.5, 1 - 0x1p-53})
            x.push_back(p);
        apply(k->inv_n, x);
        for (std::size_t i = 0; i < x.size(); ++i) NEAR(y[i], norm_inv(x[i]), 2e-15, 0);
    }
    CHECK(found >= 1);
}

TEST("inverse normal undoes the normal") {
    // Relative error of p is |z| pdf/p times that of z, about z^2 in the tail.
    for (double z = -30; z < 5; z += 0.0173) NEAR(norm_inv(norm_cdf(z)), z, 1e-14, z > 0 ? 1e-9 : 1e-14);
}

TEST("every instruction set returns the same bits") {
    const Kernels& base = *kernels_named("baseline");
    const auto x = grid(-20, 20, 4099);
    std::vector<double> p(x.size()), a(x.size()), b(x.size());
    base.cdf_n(x.data(), p.data(), static_cast<std::int64_t>(x.size()));
    for (const char* isa : kIsas) {
        const Kernels* k = kernels_named(isa);
        if (k == nullptr) continue;
        const auto n = static_cast<std::int64_t>(x.size());
        k->cdf_n(x.data(), b.data(), n);
        CHECK(std::memcmp(p.data(), b.data(), sizeof(double) * p.size()) == 0);
        base.exp_n(x.data(), a.data(), n);
        k->exp_n(x.data(), b.data(), n);
        CHECK(std::memcmp(a.data(), b.data(), sizeof(double) * p.size()) == 0);
        base.inv_n(p.data(), a.data(), n - 1200);  // stop before p rounds to 1
        k->inv_n(p.data(), b.data(), n - 1200);
        CHECK(std::memcmp(a.data(), b.data(), sizeof(double) * (p.size() - 1200)) == 0);
        base.log_n(p.data(), a.data(), n);
        k->log_n(p.data(), b.data(), n);
        CHECK(std::memcmp(a.data(), b.data(), sizeof(double) * p.size()) == 0);
    }
}

TEST("moments are continuous where the series hands over") {
    for (const double x : {1.0, -1.0}) {
        const Moments in = moments(x), out = moments(std::nextafter(x, 2 * x));
        NEAR(in.m0, out.m0, 1e-15, 0);
        NEAR(in.m1, out.m1, 2e-15, 0);
        NEAR(in.m2, out.m2, 8e-15, 0);
    }
}
