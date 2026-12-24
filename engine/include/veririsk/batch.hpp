// Flat-array valuation of a set of positions in eight markets at once.
//
// Everything that does not depend on the market (schedules, knot indices, interpolation weights) is
// resolved in the constructor into contiguous arrays. After that a valuation touches only those
// arrays and the state block: no allocation, no lookup by name, no virtual call.
#pragma once

#include <functional>
#include <vector>

#include "veririsk/kernels.hpp"
#include "veririsk/types.hpp"

namespace veririsk {

/// Eight market states, factor by factor: x[f * 8 + lane].
struct alignas(64) StateBlock {
    double x[kFactors * kLanes];
    void set_all(StateView s) {
        for (int f = 0; f < kFactors; ++f)
            for (int l = 0; l < kLanes; ++l) x[f * kLanes + l] = s[static_cast<std::size_t>(f)];
    }
    double& at(int factor, int lane) { return x[factor * kLanes + lane]; }
};

class BatchPricer {
public:
    /// `selection` lists portfolio positions; `extra_basis` (decimal) is added to every bond.
    BatchPricer(const MarketStatics& ms, const Portfolio& pf, std::vector<int> selection,
                double extra_basis = 0.0);
    BatchPricer(const BatchPricer&) = delete;
    BatchPricer& operator=(const BatchPricer&) = delete;

    static std::vector<int> all(const Portfolio& pf);
    static std::vector<int> in_book(const Portfolio& pf, Book book);

    [[nodiscard]] int size() const { return program_.n_pos; }
    [[nodiscard]] const std::vector<int>& selection() const { return selection_; }

    /// pv[i * 8 + lane] for the i-th selected position. Positions outside `groups` are not written.
    void value(const StateBlock& states, double* pv, unsigned groups = kAllPositions) const {
        kernels_->value_book(program_, states.x, groups, pv);
    }
    /// One state, for a base valuation.
    [[nodiscard]] std::vector<double> value(StateView state) const;

    void use(const Kernels& k) { kernels_ = &k; }
    [[nodiscard]] std::size_t nodes() const { return nodes_.size(); }

private:
    std::vector<int> selection_;
    std::vector<Node> nodes_;
    std::vector<Segment> segments_;
    std::vector<CreditRec> credit_;
    std::vector<SwapRec> swaps_;
    std::vector<OptionRec> options_;
    std::vector<FixedRec> fixed_;
    BookProgram program_;
    const Kernels* kernels_;
};

}  // namespace veririsk
