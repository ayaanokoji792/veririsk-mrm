#include "veririsk/normal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace veririsk {

double norm_pdf(double x) { return std::exp(-0.5 * x * x) * std::numbers::inv_sqrtpi / std::numbers::sqrt2; }

double norm_cdf(double x) { return 0.5 * std::erfc(-x / std::numbers::sqrt2); }

double norm_inv(double p) {
    static constexpr double a[8] = {3.3871328727963666080e0,  1.3314166789178437745e+2,
                                    1.9715909503065514427e+3, 1.3731693765509461125e+4,
                                    4.5921953931549871457e+4, 6.7265770927008700853e+4,
                                    3.3430575583588128105e+4, 2.5090809287301226727e+3};
    static constexpr double b[8] = {1.0,
                                    4.2313330701600911252e+1,
                                    6.8718700749205790830e+2,
                                    5.3941960214247511077e+3,
                                    2.1213794301586595867e+4,
                                    3.9307895800092710610e+4,
                                    2.8729085735721942674e+4,
                                    5.2264952788528545610e+3};
    static constexpr double c[8] = {1.42343711074968357734e0, 4.63033784615654529590e0,
                                    5.76949722146069140550e0, 3.64784832476320460504e0,
                                    1.27045825245236838258e0, 2.41780725177450611770e-1,
                                    2.27238449892691845833e-2, 7.74545014278341407640e-4};
    static constexpr double d[8] = {1.0,
                                    2.05319162663775882187e0,
                                    1.67638483018380384940e0,
                                    6.89767334985100004550e-1,
                                    1.48103976427480074590e-1,
                                    1.51986665636164571966e-2,
                                    5.47593808499534494600e-4,
                                    1.05075007164441684324e-9};
    static constexpr double e[8] = {6.65790464350110377720e0, 5.46378491116411436990e0,
                                    1.78482653991729133580e0, 2.96560571828504891230e-1,
                                    2.65321895265761230930e-2, 1.24266094738807843860e-3,
                                    2.71155556874348757815e-5, 2.01033439929228813265e-7};
    static constexpr double f[8] = {1.0,
                                    5.99832206555887937690e-1,
                                    1.36929880922735805310e-1,
                                    1.48753612908506148525e-2,
                                    7.86869131145613259100e-4,
                                    1.84631831751005468180e-5,
                                    1.42151175831644588870e-7,
                                    2.04426310338993978564e-15};
    const auto ratio = [](const double(&num)[8], const double(&den)[8], double r) {
        double n = num[7], m = den[7];
        for (int i = 6; i >= 0; --i) {
            n = n * r + num[i];
            m = m * r + den[i];
        }
        return n / m;
    };
    if (!(p > 0.0)) return p == 0.0 ? -std::numeric_limits<double>::infinity() : std::nan("");
    if (!(p < 1.0)) return p == 1.0 ? std::numeric_limits<double>::infinity() : std::nan("");
    const double q = p - 0.5;
    if (std::abs(q) <= 0.425) return q * ratio(a, b, 0.180625 - q * q);
    const double r = std::sqrt(-std::log(q < 0 ? p : 1.0 - p));
    const double z = r <= 5.0 ? ratio(c, d, r - 1.6) : ratio(e, f, r - 5.0);
    return q < 0 ? -z : z;
}

double t4_inv(double p) {
    if (p == 0.5) return 0.0;
    const double root = std::sqrt(4.0 * p * (1.0 - p));
    const double x =
        2.0 * std::sqrt(std::max(0.0, std::cos(std::acos(std::min(1.0, root)) / 3.0) / root - 1.0));
    return p < 0.5 ? -x : x;
}

double phi2(double a, double b, double r) {
    // 20-point Gauss-Legendre on (-1, 1): positive half.
    static constexpr double x[10] = {0.0765265211334973337546404, 0.2277858511416450780804962,
                                     0.3737060887154195606725482, 0.5108670019508270980043641,
                                     0.6360536807265150254528367, 0.7463319064601507926143051,
                                     0.8391169718222188233945291, 0.9122344282513259058677524,
                                     0.9639719272779137912676661, 0.9931285991850949247861224};
    static constexpr double w[10] = {0.1527533871307258506980843, 0.1491729864726037467878287,
                                     0.1420961093183820513292983, 0.1316886384491766268984945,
                                     0.1181945319615184173123774, 0.1019301198172404350367501,
                                     0.0832767415767047487247581, 0.0626720483341090635695065,
                                     0.0406014298003869413310400, 0.0176140071391521183118620};
    const auto f = [&](double s) {
        const double c = 1.0 - s * s;
        return std::exp(-(a * a - 2.0 * s * a * b + b * b) / (2.0 * c)) /
               (2.0 * std::numbers::pi * std::sqrt(c));
    };
    double sum = 0;
    for (int i = 0; i < 10; ++i) sum += w[i] * (f(0.5 * r * (1.0 - x[i])) + f(0.5 * r * (1.0 + x[i])));
    return norm_cdf(a) * norm_cdf(b) + 0.5 * r * sum;
}

}  // namespace veririsk
