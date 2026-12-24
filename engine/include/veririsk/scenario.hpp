// Historical simulation, backtest, P&L explain, ladders and market stress: everything that is a set
// of full revaluations.
#pragma once

#include <array>
#include <string>
#include <vector>

#include "veririsk/batch.hpp"
#include "veririsk/types.hpp"

namespace veririsk {

/// h-day moves ending on each day: differences for zero rates, ratios for everything else.
/// Stored by factor like the history itself, so eight consecutive scenarios are one vector load.
class Shocks {
public:
    Shocks(const History& h, int horizon);
    [[nodiscard]] int horizon() const { return horizon_; }
    /// Applies the moves ending on days [first, first + 8) to `base`; days past `last` repeat it.
    /// Factors outside `class_mask` (bit = RiskClass) stay at base.
    void apply(StateView base, std::size_t first, std::size_t last, unsigned class_mask,
               StateBlock& out) const;

private:
    int horizon_;
    std::size_t rows_;
    std::vector<double> move_;
};
inline constexpr unsigned kAllClasses = 15;
constexpr unsigned bit(RiskClass c) { return 1u << static_cast<unsigned>(c); }

struct ScenarioRow {
    std::size_t from = 0, to = 0;     // days in the history
    double pnl = 0;
    std::array<double, kClasses> alone{};
};
/// One row per scenario, oldest first, for each book in `Book` order.
std::array<std::vector<ScenarioRow>, 2> historical_scenarios(const MarketStatics& ms, const Portfolio& pf,
                                                             const History& h, StateView base,
                                                             int horizon, int window);

/// Total P&L only, for one set of positions: the VaR path of the backtest and of the benchmark.
void scenario_pnl(const BatchPricer& pricer, const Shocks& shocks, StateView base, std::size_t first,
                  std::size_t count, double* pnl);

struct BacktestRow {
    std::size_t day = 0;
    double var = 0, var_low = 0, es = 0, pnl = 0;
};
std::vector<BacktestRow> backtest(const MarketStatics& ms, const Portfolio& pf, const History& h,
                                  const Config& cfg);

/// Sensitivities of each position to each factor under the r_ convention, plus second-order terms.
struct Sensitivities {
    std::size_t n = 0;
    std::vector<double> base;                    // [n]
    std::vector<double> first;                   // [n * 129]
    std::vector<double> gamma;                   // [n * 4]
    std::vector<double> conv_ir, conv_cr;        // [n], per unit rate and spread squared
    [[nodiscard]] double at(std::size_t pos, int f) const {
        return first[pos * kFactors + static_cast<std::size_t>(f)];
    }
};
Sensitivities sensitivities(const BatchPricer& pricer, StateView state, const GreekBumps& b,
                            bool second_order);

struct ExplainRow {
    std::size_t day = 0;
    double pnl = 0;
    std::array<double, kClasses> alone{}, explained{};
    double cross = 0, residual = 0;
};
std::vector<ExplainRow> explain(const MarketStatics& ms, const Portfolio& pf, const History& h,
                                const Config& cfg);

struct LadderRow {
    Book book{};
    bool spot_vol = true;
    double x = 0, y = 0, pnl = 0;
};
std::vector<LadderRow> ladder(const Market& m, const Portfolio& pf, const Config& cfg);

MarketState stressed_state(const Market& m, const StressScenario& s);
/// Base and stressed value of every position.
struct StressValues {
    std::vector<double> base, stressed;
};
StressValues stress_values(const Market& m, const Portfolio& pf, const StressScenario& s);

}  // namespace veririsk
