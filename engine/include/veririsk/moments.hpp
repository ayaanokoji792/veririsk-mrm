// M_k(x) = integral over y in (0,1) of y^k exp(-x y), k = 0, 1, 2.
// Between curve knots the forward rate and the hazard are constant, so every default-leg integral is
// a sum of these. There is no time grid and therefore no discretisation error.
#pragma once

namespace veririsk {

struct Moments {
    double m0, m1, m2;
};
/// Series for |x| <= 1, downward-stable recursion otherwise, as in section 3.
Moments moments(double x);

}  // namespace veririsk
