// The command line of section 1. Each command reads the frozen inputs and writes its CSV files.
#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "veririsk/types.hpp"

namespace veririsk {

struct Options {
    std::string command;
    std::filesystem::path config, market, portfolio, out, stress, vectors;
    std::vector<std::pair<std::string, std::filesystem::path>> histories;  // name, path
    std::int64_t paths = 32768;  // variance only
    int replications = 256;      // variance only
};

struct Inputs {
    Config config;
    Market market;
    Portfolio portfolio;
};
Inputs load_inputs(const Options& o);

void run_price(const Options& o, const Inputs& in);
void run_market(const Options& o, const Inputs& in);
void run_backtest(const Options& o, const Inputs& in);
void run_explain(const Options& o, const Inputs& in);
void run_stress(const Options& o, const Inputs& in);
void run_credit(const Options& o, const Inputs& in);
void run_converge(const Options& o, const Inputs& in);
void run_bench(const Options& o, const Inputs& in);
void run_variance(const Options& o, const Inputs& in);
/// Checks every frozen vector the engine implements. Throws CheckError on the first mismatch.
void run_selftest(const std::filesystem::path& vectors);

/// Parses and runs. Returns the process exit code: 0, 1 check failed, 2 bad input, 3 internal error.
int run_main(const std::vector<std::string>& args);

}  // namespace veririsk
