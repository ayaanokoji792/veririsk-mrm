// The credit migration and default model of section 5: thresholds, losses by end state, closed-form
// expected loss, and path simulation.
#pragma once

#include <cstdint>
#include <span>
#include <vector>

#include "veririsk/kernels.hpp"
#include "veririsk/types.hpp"

namespace veririsk {

/// State k of the model counts from the worst: 0 = D, 1 = CCC, .., 7 = AAA.
constexpr int state_to_rating(int k) { return kStates - 1 - k; }

/// One issuer as the model sees it.
struct ObligorSpec {
    int source = 0;                          // index in the caller's list
    int rating = 0, sector = 0;
    double rho = 0;
    struct Leg {
        double a, b, recovery;               // default loss = a + b R, mean recovery R-bar
    };
    std::vector<Leg> legs;
    std::array<double, kStates> loss{};      // by state; [0] is set by the model
};

struct CopulaSpec {
    Matrix6 corr{};
    Matrix8 transition{};
    int steps = 1;
    int factors = kSectors;
    double sigma_r = 0, rho_r = 0;
    bool student_t = false;
};

class CreditModel {
public:
    CreditModel(const std::vector<ObligorSpec>& obligors, const CopulaSpec& c);
    CreditModel(const CreditModel&) = delete;
    CreditModel& operator=(const CreditModel&) = delete;

    [[nodiscard]] const CreditProgram& program() const { return program_; }
    [[nodiscard]] int size() const { return program_.n; }
    [[nodiscard]] int source(int i) const { return source_[static_cast<std::size_t>(i)]; }
    /// Closed form under the Gaussian copula, all steps.
    [[nodiscard]] double expected_loss() const { return expected_loss_; }
    /// Expected loss given one step's sector factors psi, at mean recovery. For the large-portfolio limit.
    [[nodiscard]] double conditional_loss(std::span<const double, kSectors> psi) const;
    /// Fills the solver's starting table by solving the tilt equation along Z = t mu.
    void tabulate_guess(CreditRun& run) const;

private:
    CreditProgram program_;
    double expected_loss_ = 0;
    std::vector<int> source_;
    std::vector<double> a_, b_, loss_, loss_max_;
    std::vector<std::int32_t> sector_, leg0_;
    std::vector<DefaultLeg> legs_;
};

/// Bonds and CDS of the measure's books, by issuer, valued today under every rating.
/// `stress` changes dependence, transition probabilities and recovery, not today's values.
std::vector<ObligorSpec> build_obligors(const Market& m, const Portfolio& pf, const CreditMeasure& measure,
                                        const StressScenario* stress);
CopulaSpec build_copula(const Market& m, const Config& cfg, const CreditMeasure& measure,
                        const StressScenario* stress, bool student_t);

/// The benchmark portfolio of section 7: n equal obligors, one factor, constant recovery.
std::vector<ObligorSpec> benchmark_obligors(const Market& m, int n);
CopulaSpec benchmark_copula(const Market& m);

struct Paths {
    std::vector<double> loss, weight;  // weight is empty without importance sampling
};
/// Simulates paths first .. first + n - 1 in blocks of 4,096. Identical for any thread count.
Paths simulate(const CreditModel& model, const CreditRun& run, std::uint64_t first, std::int64_t n);

struct MeanStats {
    double mean = 0, se = 0;
};
/// Mean of w L and its standard error, summed in block order.
MeanStats mean_loss(const Paths& p, bool paired = false);

}  // namespace veririsk
