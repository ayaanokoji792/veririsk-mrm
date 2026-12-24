// Vector kernels: eight markets (or eight issuers) at a time.
//
// The same source, src/kernel_body.inc, is compiled three times for x86-64 baseline, AVX2 and AVX-512, and
// the widest version the CPU supports is chosen when the program starts. So one portable binary is
// fast everywhere, and no -march flag is needed. All three do the same IEEE operations on the same
// eight lanes, with fused multiply-add disabled, so they return the same bits; a test checks it.
//
// The programs below are plain structures of pointers into flat arrays owned elsewhere.
#pragma once

#include <cstdint>

#include "veririsk/philox.hpp"

namespace veririsk {

inline constexpr int kLanes = 8;

/// Which groups of positions to value.
enum : unsigned { kCreditPositions = 1, kSwaps = 2, kOptions = 4, kAllPositions = 7 };

/// A cash-flow time, resolved once to knot indices and weights:
///   exponent = wl0 L[il0] + wl1 L[il1] + bt + hazard,  hazard = wh0 H[ih0] + wh1 H[ih1].
/// Index 0 of L and of H is the origin and holds zero.
struct Node {
    std::int32_t il0, il1, ih0, ih1;
    double wl0, wl1, wh0, wh1, bt;
};
/// A step between two consecutive knots, up to and including its end node.
struct Segment {
    double a_us, delta;  // a - u_s and the length, for the accrued coupon
    double pay;          // U_i - U_{i-1} if the segment ends on a coupon date, else 0
};
struct CreditRec {
    std::int32_t pos, cds;
    std::int32_t cf0, cf1;    // coupon nodes before maturity (bonds)
    std::int32_t kn0, kn1;    // knot nodes after the origin; the last one is maturity
    double notional, coupon;  // coupon per period (bond) or per year fraction (CDS)
    double recovery;
};
struct SwapRec {
    std::int32_t pos, n0, n1;  // payment nodes; the last one is maturity
    std::int32_t start;        // node of a future start, or -1
    double notional, coupon, floating;
};
struct OptionRec {
    std::int32_t pos, underlying;
    Node node;                // expiry on the zero curve
    double quantity, w, strike, log_strike, T, sqrt_T, q;
    std::int32_t e0, e1;      // vol expiries on either side
    double v0, v1;            // weights on sigma^2, such that sd^2 = v0 s0^2 + v1 s1^2
    double k[5], inv_dk[5];   // moneyness nodes; inv_dk[i] = 1 / (k[i] - k[i-1])
};
struct FixedRec {
    std::int32_t pos;
    double pv;                // a bond in default is worth its recovery in every market
};
struct BookProgram {
    std::int32_t n_pos = 0;
    double ois_t[10] = {}, cr_t[5] = {};
    const Node* nodes = nullptr;
    const Segment* segments = nullptr;  // parallel to nodes, used where they are knots
    const CreditRec* credit = nullptr;
    const SwapRec* swaps = nullptr;
    const OptionRec* options = nullptr;
    const FixedRec* fixed = nullptr;
    std::int32_t n_credit = 0, n_swaps = 0, n_options = 0, n_fixed = 0;
};

/// A position of a defaulted issuer loses  a + b R,  R = Phi(q + sigma_r G).
struct DefaultLeg {
    double a, b, q;
};
/// The credit model as flat arrays. Issuers are padded to whole groups of eight.
struct CreditProgram {
    std::int32_t n = 0, groups = 0, steps = 1;
    std::int32_t student_t = 0;
    // Number of factors K, at most 6. Z uses dimensions 0..K-1 of a step and issuer i uses K + 2i and
    // K + 2i + 1. The specification spells this out for K = 6; its one-factor benchmark needs K = 1.
    std::int32_t factors = 6;
    const double* a = nullptr;           // [group][7 thresholds][8]   theta / sqrt(1 - rho)
    const double* b = nullptr;           // [group][8]                 sqrt(rho / (1 - rho))
    const std::int32_t* sector = nullptr;// [group * 8]
    const double* loss = nullptr;        // [group][8 states][8]       default at mean recovery
    const double* loss_max = nullptr;    // [group][8]
    double chol[6][6] = {};
    const DefaultLeg* legs = nullptr;
    const std::int32_t* leg0 = nullptr;  // [n + 1]
    double sigma_r = 0, sqrt_rho_r = 0, sqrt_1m_rho_r = 1;
};
inline constexpr int kGuessNodes = 17;
struct CreditRun {
    StreamKey key;
    double mu[6] = {};
    double x = 0;             // tail level that the tilt aims at; <= 0 means no importance sampling
    double defensive = 0;
    // Typical solution of the tilt equation as a function of the untilted conditional mean, used as
    // the solver's starting point. It affects the number of iterations, never the result.
    double guess_mean[kGuessNodes] = {}, guess_theta[kGuessNodes] = {};
    bool antithetic = false;  // paths 2j and 2j+1 share draws, the second mirrored
};
/// Optional per-path detail, for replaying chosen paths.
struct CreditDetail {
    double* issuer_loss = nullptr;  // [n], summed over steps
    double* z_mean = nullptr;       // [6], averaged over steps
    double* theta = nullptr;
    std::int32_t* iterations = nullptr;
};

struct Kernels {
    const char* name;
    /// states[factor * 8 + lane] -> pv[position * 8 + lane]. Positions outside `groups` are not written.
    void (*value_book)(const BookProgram&, const double* states, unsigned groups, double* pv);
    /// Paths first .. first+count-1 -> loss, and weight when importance sampling.
    void (*credit_paths)(const CreditProgram&, const CreditRun&, std::uint64_t first, std::int64_t count,
                         double* loss, double* weight, const CreditDetail* detail);
    void (*exp_n)(const double* x, double* y, std::int64_t n);
    void (*log_n)(const double* x, double* y, std::int64_t n);
    void (*cdf_n)(const double* x, double* y, std::int64_t n);
    void (*inv_n)(const double* x, double* y, std::int64_t n);
};

/// The widest version this CPU runs, or the one named by VERIRISK_ISA (baseline, avx2, avx512).
const Kernels& kernels();
/// By name; nullptr if unknown or if this CPU cannot run it.
const Kernels* kernels_named(const char* name);

}  // namespace veririsk
