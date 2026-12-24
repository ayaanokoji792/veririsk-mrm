#include "veririsk/moments.hpp"

#include <cmath>

namespace veririsk {

Moments moments(double x) {
    if (std::abs(x) <= 1.0) {
        // Backwards summation adds the small terms first.
        double term[21];
        term[0] = 1.0;
        for (int n = 1; n <= 20; ++n) term[n] = term[n - 1] * (-x) / n;
        Moments m{0, 0, 0};
        for (int n = 20; n >= 0; --n) {
            m.m0 += term[n] / (n + 1);
            m.m1 += term[n] / (n + 2);
            m.m2 += term[n] / (n + 3);
        }
        return m;
    }
    const double e = std::exp(-x);
    const double m0 = -std::expm1(-x) / x;
    const double m1 = (m0 - e) / x;
    return {m0, m1, (2.0 * m1 - e) / x};
}

}  // namespace veririsk
