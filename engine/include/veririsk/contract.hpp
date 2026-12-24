// Loads the frozen inputs and refuses what the schemas and the eight semantic rules refuse.
// Validation lives at this one border; past it, the engine trusts its data and carries no checks.
#pragma once

#include <filesystem>
#include <vector>

#include "veririsk/types.hpp"

namespace veririsk {

Config load_config(const std::filesystem::path& path);
Market load_market(const std::filesystem::path& path);
Portfolio load_portfolio(const std::filesystem::path& path, const MarketStatics& ms);
std::vector<StressScenario> load_stress(const std::filesystem::path& path, const MarketStatics& ms);

/// Rule 8: the last row of history.csv is today's market, exactly.
void check_history_ends_today(const History& h, const Market& m);

}  // namespace veririsk
