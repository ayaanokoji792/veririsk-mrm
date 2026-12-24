// Normal, bivariate normal and Student-t(4) functions: the scalar reference versions.
// The hot loops use the vector versions in kernels.hpp; the tests hold the two together.
#pragma once

namespace veririsk {

double norm_pdf(double x);
double norm_cdf(double x);           // through erfc, so the lower tail keeps relative accuracy
double norm_inv(double p);           // Wichura AS 241, PPND16; -inf at 0, +inf at 1
double t4_inv(double p);             // closed form for 4 degrees of freedom
/// P(X <= a, Y <= b) with correlation r: Drezner's single integral, 20-point Gauss-Legendre.
double phi2(double a, double b, double r);

}  // namespace veririsk
