#include <charconv>
#include <cstdio>

#include "veririsk/commands.hpp"
#include "veririsk/parallel.hpp"

namespace veririsk {
namespace {

constexpr const char* kUsage =
    "usage: veririsk COMMAND --config FILE --market FILE --portfolio FILE --out DIR [options]\n"
    "\n"
    "  price                                    positions.csv buckets.csv ladder.csv\n"
    "  market    --history FILE                 market_risk.csv scenarios.csv\n"
    "  backtest  --history main=FILE --history null=FILE   backtest.csv\n"
    "  explain   --history FILE                 explain.csv\n"
    "  stress    --stress FILE                  stress_positions.csv\n"
    "  credit    --stress FILE                  credit.csv credit_contrib.csv credit_hist.csv pilot.csv\n"
    "  converge                                 convergence.csv\n"
    "  bench                                    benchmark.csv\n"
    "  variance  [--paths N] [--replications R] variance_reduction.csv (not in the contract)\n"
    "  selftest  --vectors FILE                 nothing\n"
    "\n"
    "  --threads N    default: OMP_NUM_THREADS, then the hardware. Results do not depend on it.\n";

std::int64_t whole(const std::string& flag, const std::string& s, std::int64_t lo, std::int64_t hi) {
    std::int64_t x = 0;
    const auto r = std::from_chars(s.data(), s.data() + s.size(), x);
    if (r.ec != std::errc() || r.ptr != s.data() + s.size() || x < lo || x > hi)
        throw InputError(flag + ": expected a whole number from " + std::to_string(lo) + " to " + std::to_string(hi));
    return x;
}

Options parse(const std::vector<std::string>& args) {
    Options o;
    o.command = args.at(0);
    for (std::size_t i = 1; i < args.size(); i += 2) {
        const std::string& flag = args[i];
        if (i + 1 >= args.size()) throw InputError(flag + ": a value is missing");
        const std::string& v = args[i + 1];
        if (flag == "--config") o.config = v;
        else if (flag == "--market") o.market = v;
        else if (flag == "--portfolio") o.portfolio = v;
        else if (flag == "--out") o.out = v;
        else if (flag == "--stress") o.stress = v;
        else if (flag == "--vectors") o.vectors = v;
        else if (flag == "--threads") set_threads(static_cast<int>(whole(flag, v, 1, 1024)));
        else if (flag == "--paths") {
            o.paths = whole(flag, v, 4096, std::int64_t{1} << 30);
            if (o.paths % 4096 != 0) throw InputError("--paths must be a multiple of 4096");
        } else if (flag == "--replications") o.replications = static_cast<int>(whole(flag, v, 2, 100000));
        else if (flag == "--history") {
            const std::size_t eq = v.find('=');
            const std::string name = eq == std::string::npos ? "main" : v.substr(0, eq);
            if (name != "main" && name != "null") throw InputError("--history: the name must be main or null");
            o.histories.emplace_back(name, eq == std::string::npos ? v : v.substr(eq + 1));
        } else {
            throw InputError("unknown option " + flag);
        }
    }
    return o;
}

}  // namespace

int run_main(const std::vector<std::string>& args) {
    if (args.empty() || args[0] == "--help" || args[0] == "help") {
        std::fputs(kUsage, args.empty() ? stderr : stdout);
        return args.empty() ? 2 : 0;
    }
    try {
        const Options o = parse(args);
        if (o.command == "selftest") {
            run_selftest(o.vectors);
            return 0;
        }
        using Command = void (*)(const Options&, const Inputs&);
        static constexpr std::pair<std::string_view, Command> kCommands[] = {
            {"price", run_price},   {"market", run_market},     {"backtest", run_backtest},
            {"explain", run_explain}, {"stress", run_stress},   {"credit", run_credit},
            {"converge", run_converge}, {"bench", run_bench},   {"variance", run_variance}};
        for (const auto& [name, run] : kCommands) {
            if (name != o.command) continue;
            if (o.out.empty()) throw InputError("--out is missing");
            run(o, load_inputs(o));
            return 0;
        }
        throw InputError("unknown command '" + o.command + "'; try --help");
    } catch (const CheckError& e) {
        std::fprintf(stderr, "veririsk: check failed: %s\n", e.what());
        return 1;
    } catch (const InputError& e) {
        std::fprintf(stderr, "veririsk: bad input: %s\n", e.what());
        return 2;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "veririsk: internal error: %s\n", e.what());
        return 3;
    }
}

}  // namespace veririsk
