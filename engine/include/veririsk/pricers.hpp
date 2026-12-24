// Scalar pricers, written to be read next to section 3 of the specification.
// They are the engine's own reference: analytic Greeks and tests use them, and the batch valuation
// (batch.hpp) must agree with them on every position and market.
#pragma once

#include "veririsk/curves.hpp"
#include "veririsk/types.hpp"

namespace veririsk {

/// Smile lookup: linear in log-moneyness, then linear in total variance.
double implied_vol(const MarketStatics& ms, StateView state, int underlying, double T, double k);

double price_bond(const MarketStatics& ms, const Position& p, const DiscountCurve& dc,
                  const CreditCurve& cc);
double price_cds(const MarketStatics& ms, const Position& p, const DiscountCurve& dc,
                 const CreditCurve& cc);
double price_swap(const Position& p, const DiscountCurve& dc);
double black(double w, double S, double K, double T, double r, double q, double sigma);

/// Value of one position in a market state. The issuer's rating can be overridden, which is how the
/// credit engine gets the value of every position in every end state.
double price(const MarketStatics& ms, const Portfolio& pf, const Position& p, StateView state,
             int rating_override = -1);

/// Knots of the default integrals: 0, T, every curve tenor below T and, for a CDS, coupon dates.
std::vector<double> integration_knots(const MarketStatics& ms, const Position& p);

}  // namespace veririsk
