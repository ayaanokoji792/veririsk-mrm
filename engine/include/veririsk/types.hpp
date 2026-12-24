// Shared vocabulary: units, orderings, input structures.
//
// The one structural decision that everything else leans on is here: a market state is a flat row of
// 129 doubles in the column order of history.csv. A day of history, a historical shock, a stress and
// a bumped market are all the same type, so there is one valuation path and nothing to convert.
#pragma once

#include <array>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace veririsk {

/// Malformed input: exit code 2.
struct InputError : std::runtime_error {
    using std::runtime_error::runtime_error;
};
/// A check failed: exit code 1.
struct CheckError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

inline constexpr int kOis = 10;      // zero-rate tenors
inline constexpr int kCr = 5;        // credit tenors
inline constexpr int kRatings = 7;   // AAA..CCC; D has no spread
inline constexpr int kStates = 8;    // end states of a migration, D included
inline constexpr int kEq = 4;        // underlyings
inline constexpr int kExp = 4;       // vol expiries
inline constexpr int kMny = 5;       // vol log-moneyness nodes
inline constexpr int kSectors = 6;
inline constexpr int kFactors = kOis + kRatings * kCr + kEq + kEq * kExp * kMny;
static_assert(kFactors == 129);

inline constexpr double kBp = 1e-4;
inline constexpr double kDaysPerYear = 365.0;
inline constexpr double kCdsAccrual = 365.0 / 360.0;  // y in the specification

inline constexpr std::array<std::string_view, kStates> kRatingNames{"AAA", "AA", "A",   "BBB",
                                                                    "BB",  "B",  "CCC", "D"};
inline constexpr std::array<std::string_view, kSectors> kSectorNames{"FIN", "ENE", "TEC",
                                                                     "HLT", "IND", "CON"};
inline constexpr int kDefaultRating = kStates - 1;

// Factor offsets in a state row.
constexpr int f_ois(int i) { return i; }
constexpr int f_cr(int rating, int i) { return kOis + rating * kCr + i; }
constexpr int f_eq(int u) { return kOis + kRatings * kCr + u; }
constexpr int f_iv(int u, int e, int k) { return f_eq(kEq) + (u * kExp + e) * kMny + k; }

enum class RiskClass : std::uint8_t { IR, CR, EQ, VOL };
inline constexpr int kClasses = 4;
constexpr RiskClass class_of(int factor) {
    if (factor < f_cr(0, 0)) return RiskClass::IR;
    if (factor < f_eq(0)) return RiskClass::CR;
    if (factor < f_iv(0, 0, 0)) return RiskClass::EQ;
    return RiskClass::VOL;
}

using MarketState = std::array<double, kFactors>;
using StateView = std::span<const double, kFactors>;
using Matrix8 = std::array<std::array<double, kStates>, kStates>;
using Matrix6 = std::array<std::array<double, kSectors>, kSectors>;

enum class Book : std::uint8_t { Trading, Banking };
inline constexpr std::array<std::string_view, 2> kBookNames{"trading", "banking"};

enum class PosType : std::uint8_t { Bond, Irs, EqOpt, Cds };
inline constexpr std::array<std::string_view, 4> kPosTypeNames{"BOND", "IRS", "EQOPT", "CDS"};

struct Issuer {
    std::string id;
    int rating = 0;
    int sector = 0;
    double rho = 0;
    double spread_mult = 1;
};

/// One position. Dates have become year fractions; `u` holds U_0..U_n of the specification.
struct Position {
    std::string id;
    PosType type = PosType::Bond;
    Book book = Book::Trading;
    double notional = 0;   // or option quantity
    double T = 0;          // maturity or expiry
    // credit positions
    int issuer = -1;
    double coupon = 0;     // or the swap's fixed rate
    double recovery = 0;
    double basis = 0;      // decimal
    int freq = 0;
    std::vector<double> u;
    // swap
    bool started = true;
    double float_accrued = 1;
    // option
    int underlying = -1;
    double w = 1;          // +1 call, -1 put
    double strike = 0;

    [[nodiscard]] bool is_credit() const { return type == PosType::Bond || type == PosType::Cds; }
};

struct Portfolio {
    std::vector<Issuer> issuers;
    std::vector<Position> positions;
};

/// Everything in market.json that is not a risk factor.
struct MarketStatics {
    int asof = 0;                               // days since 1970-01-01
    std::array<double, kOis> ois_t{};
    std::array<double, kCr> cr_t{};
    double recovery_quote = 0.4;
    std::array<std::string, kEq> eq_name;
    std::array<double, kEq> div_yield{};
    std::array<std::array<double, kExp>, kEq> vol_t{};
    std::array<std::array<double, kMny>, kEq> vol_k{};
    Matrix6 sector_corr{};
    Matrix8 p_1y{};
    Matrix8 p_3m{};
};

struct Market {
    MarketStatics statics;
    MarketState state{};
};

struct GreekBumps {
    double spot_rel = 0, vol_abs = 0, rate_abs = 0, spread_abs = 0, convexity_abs = 0;
};

struct CreditMeasure {
    std::string name;      // EC or IRC
    int steps = 1;
    bool annual = true;    // p_1y or p_3m
    std::array<bool, 2> books{};
    int stream = 0;
    int pilot_stream = 0;
};

struct CreditConfig {
    int alpha_bp = 9990;
    double sigma_r = 0, rho_r = 0, defensive = 0;
    std::int64_t n_naive = 0, n_is = 0, n_pilot = 0;
    CreditMeasure ec, irc;
};

struct Config {
    std::uint64_t seed = 0;
    int window = 0;
    std::vector<int> horizons;
    int var_alpha_bp = 0, es_alpha_bp = 0;
    GreekBumps greeks;
    int backtest_days = 0, explain_days = 0;
    CreditConfig credit;
    std::vector<std::int64_t> conv_n;
    int conv_replications = 0;
    std::vector<double> ladder_spot, ladder_vol, ladder_rate, ladder_spread;
};

struct StressScenario {
    std::string id;
    std::array<double, kOis> ois_add{};
    std::array<double, kRatings> spread_mult{};
    std::array<double, kEq> spot_mult{};
    std::array<double, kExp> vol_mult{};
    double bond_basis_add = 0;  // decimal
    double corr_lambda = 0, rho_kappa = 0, recovery_mult = 1;
    Matrix8 p_1y{}, p_3m{};
};

/// History, stored by factor. Consecutive days of one factor are adjacent in memory, so eight
/// consecutive scenarios load as one vector and no transposition is ever needed.
struct History {
    std::vector<std::string> dates;
    std::size_t rows = 0;
    std::vector<double> data;  // data[factor * rows + day]

    [[nodiscard]] double at(std::size_t day, int f) const {
        return data[static_cast<std::size_t>(f) * rows + day];
    }
    [[nodiscard]] const double* column(int f) const {
        return data.data() + static_cast<std::size_t>(f) * rows;
    }
    [[nodiscard]] MarketState row(std::size_t day) const {
        MarketState s{};
        for (int f = 0; f < kFactors; ++f) s[static_cast<std::size_t>(f)] = at(day, f);
        return s;
    }
};

}  // namespace veririsk
