// Position Greeks by three routes (section 6).
//   a_  analytic
//   b_  bumped, the option's own volatility held: converges to a_ and exists to check it
//   r_  bumped risk factor, volatility read again from the unmoved moneyness grid: what a historical
//       scenario does, and therefore what P&L explain has to use
#pragma once

#include "veririsk/types.hpp"

namespace veririsk {

struct Greeks {
    double delta = 0, gamma = 0, vega = 0, dv01 = 0, cs01 = 0;
};

Greeks analytic_greeks(const MarketStatics&, const Portfolio&, const Position&, StateView);
Greeks bumped_greeks(const MarketStatics&, const Portfolio&, const Position&, StateView,
                     const GreekBumps&);
Greeks factor_greeks(const MarketStatics&, const Portfolio&, const Position&, StateView,
                     const GreekBumps&);

}  // namespace veririsk
