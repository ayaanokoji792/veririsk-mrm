#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>

#include "veririsk/commands.hpp"
#include "veririsk/csv.hpp"
#include "veririsk/json.hpp"
#include "veririsk/kernels.hpp"
#include "veririsk/moments.hpp"
#include "veririsk/normal.hpp"
#include "veririsk/philox.hpp"
#include "veririsk/quantile.hpp"

namespace veririsk {
namespace {

std::uint64_t word(const Json& j) {
    const std::string& s = j.string();
    const bool hex = s.starts_with("0x");
    std::uint64_t x = 0;
    const char* begin = s.data() + (hex ? 2 : 0);
    const auto r = std::from_chars(begin, s.data() + s.size(), x, hex ? 16 : 10);
    if (r.ec != std::errc() || r.ptr != s.data() + s.size()) throw InputError(j.where() + ": not a 64-bit integer");
    return x;
}

class Checker {
public:
    void near(const Json& where, double got, double want, double rel) {
        ++count_;
        if (std::abs(got - want) <= rel * std::abs(want)) return;
        char msg[160];
        std::snprintf(msg, sizeof msg, ": got %.17g, expected %.17g", got, want);
        throw CheckError(where.where() + msg);
    }
    void same(const Json& where, std::uint64_t got, std::uint64_t want) {
        ++count_;
        if (got != want) throw CheckError(where.where() + ": the integers differ");
    }
    [[nodiscard]] int count() const { return count_; }

private:
    int count_ = 0;
};

std::vector<double> numbers(const Json& j) {
    std::vector<double> v;
    for (const Json& x : j.array()) v.push_back(x.number());
    return v;
}

}  // namespace

void run_selftest(const std::filesystem::path& path) {
    const Json j = Json::parse(read_file(path), path.filename().string());
    Checker check;
    const Kernels& k = kernels();

    for (const Json& v : j["philox4x64_10"].array()) {
        std::uint64_t ctr[4], out[4];
        for (std::size_t i = 0; i < 4; ++i) ctr[i] = word(v["counter"].array(4)[i]);
        philox4x64(ctr, word(v["key"].array(2)[0]), word(v["key"].array(2)[1]), out);
        for (std::size_t i = 0; i < 4; ++i) check.same(v["out"].array(4)[i], out[i], word(v["out"].array(4)[i]));
    }
    double u[8], z[8];
    // The key of the frozen vectors, not of the configuration.
    philox_uniforms(StreamKey::of(20261224, 1), 0, 0, 2, u);
    k.inv_n(u, z, 8);
    for (std::size_t i = 0; i < 8; ++i) {
        check.near(j["uniform_stream1_path0_step0"], u[i], j["uniform_stream1_path0_step0"].array(8)[i].number(), 0);
        const double want = j["normal_stream1_path0_step0"].array(8)[i].number();
        check.near(j["normal_stream1_path0_step0"], norm_inv(u[i]), want, 1e-14);
        check.near(j["normal_stream1_path0_step0"], z[i], want, 1e-14);
    }
    // Scalar and vector versions of the same function against the same number.
    for (const Json& v : j["norm_cdf"].array()) {
        const double x = v.array(2)[0].number(), want = v.array(2)[1].number();
        double y = 0;
        k.cdf_n(&x, &y, 1);
        // x / sqrt(2) is rounded before erfc sees it, and erfc multiplies that error by x^2.
        check.near(v, norm_cdf(x), want, 1e-14 + x * x * 0x1p-52);
        check.near(v, y, want, 1e-14 + x * x * 0x1p-52);
    }
    for (const Json& v : j["norm_inv"].array()) {
        const double x = v.array(2)[0].number(), want = v.array(2)[1].number();
        double y = 0;
        k.inv_n(&x, &y, 1);
        check.near(v, norm_inv(x), want, 1e-14);
        check.near(v, y, want, 1e-14);
    }
    for (const Json& v : j["t4_inv"].array()) check.near(v, t4_inv(v.array(2)[0].number()), v.array(2)[1].number(), 1e-13);
    for (const Json& v : j["moments_M"].array()) {
        const Moments m = moments(v.array(3)[1].number());
        const std::int64_t order = v.array(3)[0].integer();
        check.near(v, order == 0 ? m.m0 : order == 1 ? m.m1 : m.m2, v.array(3)[2].number(), 1e-14);
    }
    for (const Json& v : j["phi2"].array()) {
        const auto& a = v.array(4);
        check.near(v, phi2(a[0].number(), a[1].number(), a[2].number()), a[3].number(), 1e-13);
    }
    for (const Json& v : j["quantiles"].array()) {
        std::vector<double> loss = numbers(v["loss"]);
        std::sort(loss.begin(), loss.end());
        const auto a = static_cast<int>(v["alpha_bp"].integer());
        check.near(v, hist_var(loss, a), v["var_pred"].number(), 0);
        check.near(v, hist_es(loss, a), v["es"].number(), 1e-14);
    }
    const Json& t = j["weighted_tail"];
    check.near(t, tail_quantile(numbers(t["loss"]), numbers(t["weight"]), t["tail"].number()), t["var"].number(), 0);
    // "backtests" holds test statistics, which belong to the validation suite, not to the engine.
    std::printf("selftest: %d checks passed (%s kernels)\n", check.count(), k.name);
}

}  // namespace veririsk
