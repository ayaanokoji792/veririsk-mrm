// Importance sampling around the kernel: the two-stage pilot, and replaying chosen paths.
#pragma once

#include <array>
#include <vector>

#include "veririsk/credit.hpp"

namespace veririsk {

struct Pilot {
    double x = 0;                          // tail level the tilt aims at
    std::array<double, kSectors> mu{};     // factor shift
};
/// Stage A finds the 1% tail by plain sampling; stage B uses that to find the 0.1% tail.
Pilot run_pilot(const CreditModel& model, StreamKey key, std::int64_t n, double tail, double defensive);

/// The run settings that a pilot implies.
CreditRun importance_run(const CreditModel& model, StreamKey key, const Pilot& pilot, double defensive);

/// Each issuer's share of the expected shortfall: sum of w L_i / sum of w L over L >= q, times ES.
/// The tail paths are recomputed rather than stored: the generator is a function of the path index,
/// so replaying costs nothing in memory and is exact.
std::vector<double> issuer_contributions(const CreditModel& model, const CreditRun& run, const Paths& paths,
                                         double q, double es);

}  // namespace veririsk
