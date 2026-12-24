// golden_test COMMAND...: runs engine commands and compares every file they write with the frozen
// reference results, under the rule and the tolerances of docs/contract/tolerances.json.
#include <unistd.h>

#include "check.hpp"
#include "fixture.hpp"
#include "veririsk/commands.hpp"
#include "veririsk/json.hpp"

using namespace veririsk;

namespace {

struct Verdict {
    long floats = 0, same_bits = 0;
    double worst_share = 0, largest_gap = 0;  // as a share of the tolerance, and in the file's own units
    std::string worst;
};

/// Strings and integers match exactly; a float passes if |a - b| <= abs + rel |b|.
Verdict compare(const std::filesystem::path& got_path, const std::string& name, double abs_tol, double rel_tol) {
    const auto got = fixture::read_table(got_path), want = fixture::read_table(fixture::golden / name);
    CHECK(got.header == want.header);
    CHECK(got.rows.size() == want.rows.size());
    Verdict v;
    for (std::size_t r = 0; r < std::min(got.rows.size(), want.rows.size()); ++r) {
        CHECK(got.rows[r].size() == want.rows[r].size());
        for (std::size_t c = 0; c < std::min(got.rows[r].size(), want.rows[r].size()); ++c) {
            const std::string &a = got.rows[r][c], &b = want.rows[r][c];
            const bool is_float = b.find_first_of(".e") != std::string::npos &&
                                  b.find_first_not_of("0123456789+-.e") == std::string::npos;
            if (!is_float) {
                check::report(a == b, name.c_str(), static_cast<int>(r + 2), want.header[c] + ": " + a + " is not " + b);
                continue;
            }
            ++v.floats;
            if (a == b) {
                ++v.same_bits;
                continue;
            }
            const double x = std::stod(a), y = std::stod(b), tol = abs_tol + rel_tol * std::abs(y), gap = std::abs(x - y);
            check::report(gap <= tol, name.c_str(), static_cast<int>(r + 2), check::pair_text(want.header[c].c_str(), x, y));
            v.largest_gap = std::max(v.largest_gap, gap);
            if (gap / tol > v.worst_share) {
                v.worst_share = gap / tol;
                v.worst = want.header[c] + " in row " + std::to_string(r + 2);
            }
        }
    }
    return v;
}

}  // namespace

int main(int argc, char** argv) {
    const Json tolerances = Json::parse(read_file(fixture::root / "docs/contract/tolerances.json"), "tolerances.json");
    const auto out = std::filesystem::temp_directory_path() / ("veririsk_golden_" + std::to_string(::getpid()));
    const auto file = [](const char* f) { return (fixture::data / f).string(); };
    for (int i = 1; i < argc; ++i) {
        const std::string command = argv[i];
        std::vector<std::string> args{command, "--config", file("config.json"), "--market", file("market.json"),
                                      "--portfolio", file("portfolio.json"), "--out", out.string()};
        if (command == "stress" || command == "credit") args.insert(args.end(), {"--stress", file("stress.json")});
        if (command == "market" || command == "explain" || command == "backtest")
            args.insert(args.end(), {"--history", file("history.csv")});
        if (command == "backtest") args.insert(args.end(), {"--history", "null=" + file("history_null.csv")});
        CHECK(run_main(args) == 0);
    }
    int files = 0;
    for (const auto& [name, t] : tolerances["files"].object()) {
        if (!std::filesystem::exists(out / name)) continue;
        ++files;
        const int before = check::failures();
        const Verdict v = compare(out / name, name, t["abs"].number(), t["rel"].number());
        std::printf("%s  %-22s %6ld numbers, %5.1f%% identical, largest difference %.0e, at most %.0e of the tolerance  %s\n",
                    check::failures() == before ? "ok  " : "FAIL", name.c_str(), v.floats,
                    100.0 * static_cast<double>(v.same_bits) / static_cast<double>(std::max(1L, v.floats)), v.largest_gap,
                    v.worst_share, v.worst.c_str());
    }
    std::filesystem::remove_all(out);
    CHECK(files > 0);
    std::printf("%ld checks, %d failures\n", check::checks(), check::failures());
    return check::failures() == 0 ? 0 : 1;
}
