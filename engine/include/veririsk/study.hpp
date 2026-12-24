// Variance reduction, measured: plain, antithetic, importance sampling, and both together.
//
// Not part of the frozen contract, whose draws are fixed. It uses its own random streams (8 and 9)
// and writes its own file.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "veririsk/types.hpp"

namespace veririsk {

struct StudyRow {
    std::string measure, method, statistic;  // statistic: var_9990, es_9990 or mean_loss
    std::int64_t n = 0;
    int replications = 0;
    double mean = 0;             // across replications
    double sd = 0;               // the real standard error of one run of n paths
    double reported_se = 0;      // what a single run says about itself, averaged; 0 if not computed
    double se_ratio = 0;         // sd / sd of plain sampling
    double variance_ratio = 0;   // plain variance / this variance, at equal paths
    double ratio_lo = 0, ratio_hi = 0;  // 95% interval of variance_ratio
    double us_per_path = 0;      // one thread
    double efficiency = 0;       // variance ratio at equal computing time
};
std::vector<StudyRow> variance_study(const Market& m, const Portfolio& pf, const Config& cfg, std::int64_t n,
                                     int replications);

}  // namespace veririsk
