// The two pieces of small dense linear algebra the engine needs.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "veririsk/types.hpp"

namespace veririsk {

template <std::size_t N>
using Square = std::array<std::array<double, N>, N>;

/// Smallest eigenvalue of a symmetric matrix by cyclic Jacobi rotations.
template <std::size_t N>
double min_eigenvalue(Square<N> a) {
    for (int sweep = 0; sweep < 64; ++sweep) {
        double off = 0;
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = i + 1; j < N; ++j) off += a[i][j] * a[i][j];
        if (off < 1e-30) break;
        for (std::size_t p = 0; p < N; ++p)
            for (std::size_t q = p + 1; q < N; ++q) {
                if (a[p][q] == 0.0) continue;
                const double h = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (h >= 0 ? 1.0 : -1.0) / (std::abs(h) + std::sqrt(h * h + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (std::size_t k = 0; k < N; ++k) {
                    const double x = a[k][p], y = a[k][q];
                    a[k][p] = c * x - s * y;
                    a[k][q] = s * x + c * y;
                }
                for (std::size_t k = 0; k < N; ++k) {
                    const double x = a[p][k], y = a[q][k];
                    a[p][k] = c * x - s * y;
                    a[q][k] = s * x + c * y;
                }
            }
    }
    double m = a[0][0];
    for (std::size_t i = 1; i < N; ++i) m = std::min(m, a[i][i]);
    return m;
}

/// Lower Cholesky factor. Throws if the matrix is not positive definite.
template <std::size_t N>
Square<N> cholesky(const Square<N>& a) {
    Square<N> l{};
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            double s = a[i][j];
            for (std::size_t k = 0; k < j; ++k) s -= l[i][k] * l[j][k];
            if (i == j) {
                if (!(s > 0.0)) throw InputError("correlation matrix is not positive definite");
                l[i][i] = std::sqrt(s);
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    return l;
}

}  // namespace veririsk
