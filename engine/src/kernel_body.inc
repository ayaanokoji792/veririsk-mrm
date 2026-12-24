// Compiled once per instruction set. The including file defines VR_ISA and VR_ISA_NAME.
//
// Rules for this file: no standard-library headers with inline functions. If this file, built with
// AVX-512, emitted its own copy of some std:: template, the linker could keep that copy for the
// whole program and crash an older CPU. Everything here is therefore local to the namespace, and
// calls out only to libm and to normal.cpp.

#include <math.h>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

#include "veririsk/kernels.hpp"
#include "veririsk/normal.hpp"

namespace veririsk::VR_ISA {
namespace {

#include "lanes.inc"

// ---------------------------------------------------------------------------------- functions

constexpr double kShift = 0x1.8p52;  // adding it rounds to an integer held in the low bits

/// exp(x + lo) for x in [-708, 709], lo tiny. Reduce by ln 2, Taylor to r^13 on |r| <= 0.347.
VR_INLINE vd vexp2(const vd& x0, const vd& lo) {
    const vd x = vmin(vmax(x0, splat(-708.0)), splat(709.0));
    const vd t = x * 1.44269504088896338700e+00 + kShift;
    const vd n = t - kShift;
    const vd r = (x - n * 6.93147180369123816490e-01) - n * 1.90821492927058770002e-10 + lo;
    const vd r2 = r * r, r4 = r2 * r2;
    // Estrin's scheme: same operations as Horner, but a much shorter dependency chain.
    const vd p01 = r + 1.0;
    const vd p23 = r * 0.16666666666666666 + 0.5;
    const vd p45 = r * 0.008333333333333333 + 0.041666666666666664;
    const vd p67 = r * 0.0001984126984126984 + 0.001388888888888889;
    const vd p89 = r * 2.7557319223985893e-06 + 2.48015873015873e-05;
    const vd pab = r * 2.505210838544172e-08 + 2.755731922398589e-07;
    const vd pcd = r * 1.6059043836821613e-10 + 2.08767569878681e-09;
    const vd hi = (p89 + r2 * pab) + r4 * pcd;
    const vd mid = p45 + r2 * p67;
    // p01 last: it carries the leading digits
    const vd p = r2 * (p23 + r2 * mid + r2 * (r4 * hi)) + p01;
    return p * exponent_from_low_bits(t);
}
VR_INLINE vd vexp(const vd& x) { return vexp2(x, zero()); }

/// log(x) for positive normal x; the reduction and coefficients of fdlibm's e_log.
VR_INLINE vd vlog(const vd& x) {
    vd dk, m;
    split_exponent(x, dk, m);
    const vd f = m - 1.0;
    const vd s = f / (f + 2.0);
    const vd z = s * s, w = z * z;
    const vd t1 = w * (3.999999999940941908e-01 + w * (2.222219843214978396e-01 + w * 1.531383769920937332e-01));
    const vd t2 = z * (6.666666666666735130e-01 +
                       w * (2.857142874366239149e-01 + w * (1.818357216161805012e-01 + w * 1.479819860511658591e-01)));
    const vd h = 0.5 * f * f;
    return dk * 6.93147180369123816490e-01 -
           ((h - (s * (h + (t1 + t2)) + dk * 1.90821492927058770002e-10)) - f);
}

/// Normal distribution function with relative accuracy in the lower tail.
/// Phi(-a) = exp(-a^2/2) g(w) / (a + 5),  w = (a - 5) / (a + 5),  g a polynomial of degree 22 fitted
/// in 50-digit arithmetic (fit error 5e-17). One formula covers the whole line, so there is no
/// region to branch on.
VR_INLINE vd vcdf(const vd& x) {
    static constexpr double c[23] = {
        0.769193049750063,       -0.6653825028900577,     0.4953056159699768,      -0.3135331566712138,
        0.16502036617034282,     -0.06911863870881432,    0.020795066800941616,    -0.00299337673822322,
        -0.0007978694094808063,  0.00054489883090093,     -5.9375673286488655e-05, -4.976177118979218e-05,
        1.6681099115863468e-05,  3.977912640593242e-06,   -2.769337871043854e-06,  -3.310698071526862e-07,
        4.340262594829775e-07,   3.581840051543223e-08,   -6.782555313291156e-08,  -5.015649939857857e-09,
        9.446827519677366e-09,   5.037302126379857e-10,   -8.166192624428987e-10};
    const vd a = vmin(vabs(x), splat(37.5));
    const vd inv = 1.0 / (a + 5.0);
    const vd w = (a - 5.0) * inv, w2 = w * w;
    // even and odd parts, each by Horner in w^2
    vd even = splat(c[22]), odd = splat(c[21]);
    for (int i = 20; i >= 2; i -= 2) {
        even = even * w2 + c[i];
        odd = odd * w2 + c[i - 1];
    }
    even = even * w2 + c[0];
    const vd g = even + w * odd;
    // a^2 = hi^2 + (a - hi)(a + hi) with hi^2 exact: otherwise the rounding of a^2 is multiplied by
    // a^2 in the relative error of the exponential.
    const vd hi = mask_bits(a, ~0x7ffffffLL);
    const vd p = vexp2(-0.5 * hi * hi, -0.5 * (a - hi) * (a + hi)) * g * inv;
    return select(x < 0.0, p, 1.0 - p);
}

/// Inverse normal: Wichura's AS 241 with its two common regions evaluated together.
VR_INLINE vd vinv(const vd& p) {
    const vd q = p - 0.5;
    const vd r = 0.180625 - q * q;
    const vd num = (((((((2.5090809287301226727e+3 * r + 3.3430575583588128105e+4) * r + 6.7265770927008700853e+4) * r +
                       4.5921953931549871457e+4) * r + 1.3731693765509461125e+4) * r + 1.9715909503065514427e+3) * r +
                    1.3314166789178437745e+2) * r + 3.3871328727963666080e0);
    const vd den = (((((((5.2264952788528545610e+3 * r + 2.8729085735721942674e+4) * r + 3.9307895800092710610e+4) * r +
                       2.1213794301586595867e+4) * r + 5.3941960214247511077e+3) * r + 6.8718700749205790830e+2) * r +
                    4.2313330701600911252e+1) * r + 1.0);
    const vd central = q * num / den;
    const vm outer = vabs(q) > 0.425;
    const unsigned any = bits(outer);
    if (any == 0) return central;

    const vm low = q < 0.0;
    const vd tail = select(low, p, 1.0 - p);
    const vd s = vsqrt(-vlog(tail));
    const vd t = s - 1.6;
    const vd n2 = (((((((7.74545014278341407640e-4 * t + 2.27238449892691845833e-2) * t + 2.41780725177450611770e-1) * t +
                      1.27045825245236838258e0) * t + 3.64784832476320460504e0) * t + 5.76949722146069140550e0) * t +
                   4.63033784615654529590e0) * t + 1.42343711074968357734e0);
    const vd d2 = (((((((1.05075007164441684324e-9 * t + 5.47593808499534494600e-4) * t + 1.51986665636164571966e-2) * t +
                      1.48103976427480074590e-1) * t + 6.89767334985100004550e-1) * t + 1.67638483018380384940e0) * t +
                   2.05319162663775882187e0) * t + 1.0);
    const vd z = n2 / d2;
    const vd out = select(outer, select(low, -z, z), central);
    // Beyond 1.4e-11 in either tail: too rare to spend vector work on.
    const unsigned far = bits(s > 5.0) & any;
    if (far == 0) [[likely]]
        return out;
    double pv[8], v[8];
    store(pv, p);
    store(v, out);
    for (int i = 0; i < 8; ++i)
        if (far >> i & 1) v[i] = norm_inv(pv[i]);
    return load(v);
}

// -------------------------------------------------------------------------------- book valuation

struct Curves {
    vd L[11];  // zero * tenor; L[0] = 0
    vd H[36];  // spread * tenor with the running maximum; H[0] = 0, then 5 per rating
};

VR_INLINE vd ell(const Curves& c, const Node& n) { return n.wl0 * c.L[n.il0] + n.wl1 * c.L[n.il1]; }
VR_INLINE vd hazard(const Curves& c, const Node& n) { return n.wh0 * c.H[n.ih0] + n.wh1 * c.H[n.ih1]; }

/// Default-leg integrals over one segment, with D0 and D1 = D0 exp(-x) already known:
///   D0 M_0(x) = sqrt(D0 D1) S(x/2),  D0 M_1(x) = sqrt(D0 D1) [S/2 - x G],  S(h) = sinh(h)/h.
/// Taking the exponential at the middle leaves an even series with only positive terms: half the
/// terms of the direct one, no cancellation at small x, and no third exponential.
VR_INLINE void segment_integrals(const vd& D0, const vd& D1, const vd& x, bool need_m1, vd& m0, vd& m1) {
    static constexpr double s[13] = {1.0,
                                     0.16666666666666666,
                                     0.008333333333333333,
                                     0.0001984126984126984,
                                     2.7557319223985893e-06,
                                     2.505210838544172e-08,
                                     1.6059043836821613e-10,
                                     7.647163731819816e-13,
                                     2.8114572543455206e-15,
                                     8.22063524662433e-18,
                                     1.9572941063391263e-20,
                                     3.868170170630684e-23,
                                     6.446950284384474e-26};
    static constexpr double g[13] = {0.08333333333333333,    0.008333333333333333,   0.00029761904761904765,
                                     5.5114638447971785e-06, 6.26302709636043e-08,   4.817713151046484e-10,
                                     2.6765073061369357e-12, 1.1245829017382082e-14, 3.6992858609809484e-17,
                                     9.786470531695631e-20,  2.1274935938468763e-22, 3.868170170630684e-25,
                                     5.969398411467105e-28};
    const vd y = 0.25 * x * x;
    const vd mid = vsqrt(D0 * D1);
    // |x| <= 1 needs terms to y^7, |x| <= 4 needs y^12. Nearly every segment is short.
    const int top = bits(y > 0.25) == 0 ? 7 : 12;
    vd sum = splat(s[top]);
    for (int i = top - 1; i >= 0; --i) sum = sum * y + s[i];
    m0 = mid * sum;
    if (need_m1) {
        vd odd = splat(g[top]);
        for (int i = top - 1; i >= 0; --i) odd = odd * y + g[i];
        m1 = mid * (0.5 * sum - x * odd);
    }
    if (const vm big = y > 4.0; bits(big) != 0) [[unlikely]] {  // long segment, very wide spread
        const vd safe = select(big, x, splat(1.0));
        const vd far = (D0 - D1) / safe;
        m0 = select(big, far, m0);
        if (need_m1) m1 = select(big, (far - D1) / safe, m1);
    }
}

void value_book(const BookProgram& b, const double* states, unsigned groups, double* pv) {
    Curves c;
    c.L[0] = zero();
    for (int i = 0; i < 10; ++i) c.L[1 + i] = load(states + 8 * i) * b.ois_t[i];

    if (groups & kCreditPositions) {
        c.H[0] = zero();
        for (int r = 0; r < 7; ++r) {
            vd top = zero();
            for (int i = 0; i < 5; ++i) {
                const int k = r * 5 + i;
                top = vmax(load(states + 8 * (10 + k)) * b.cr_t[i], top);
                c.H[1 + k] = top;
            }
        }
        for (int j = 0; j < b.n_credit; ++j) {
            const CreditRec& p = b.credit[j];
            vd coupons = zero(), protection = zero(), accrued = zero();
            for (int i = p.cf0; i < p.cf1; ++i) {
                const Node& n = b.nodes[i];
                coupons += vexp(-(ell(c, n) + hazard(c, n) + n.bt));
            }
            vd D0 = splat(1.0), E0 = zero(), H0 = zero();
            for (int i = p.kn0; i < p.kn1; ++i) {
                const Node& n = b.nodes[i];
                const vd H1 = hazard(c, n);
                const vd E1 = ell(c, n) + H1 + n.bt;
                const vd D1 = vexp(-E1);
                vd m0, m1 = zero();
                segment_integrals(D0, D1, E1 - E0, p.cds != 0, m0, m1);
                const vd dH = H1 - H0;
                protection += dH * m0;
                if (p.cds != 0) {
                    const Segment& s = b.segments[i];
                    accrued += dH * (s.a_us * m0 + s.delta * m1);
                    coupons += s.pay * D1;
                }
                D0 = D1;
                E0 = E1;
                H0 = H1;
            }
            const vd v = p.cds != 0
                             ? p.notional * ((1.0 - p.recovery) * protection - p.coupon * (coupons + accrued))
                             : p.notional * (p.coupon * (coupons + D0) + D0 + p.recovery * protection);
            store(pv + 8 * p.pos, v);
        }
        for (int j = 0; j < b.n_fixed; ++j) store(pv + 8 * b.fixed[j].pos, splat(b.fixed[j].pv));
    }

    if (groups & kSwaps) {
        for (int j = 0; j < b.n_swaps; ++j) {
            const SwapRec& p = b.swaps[j];
            vd fixed = zero(), last = zero();
            for (int i = p.n0; i < p.n1; ++i) {
                last = vexp(-ell(c, b.nodes[i]));
                fixed += last;
            }
            const vd floating = p.start >= 0 ? vexp(-ell(c, b.nodes[p.start])) : splat(p.floating);
            store(pv + 8 * p.pos, p.notional * (floating - last - p.coupon * fixed));
        }
    }

    if (groups & kOptions) {
        const double* spot = states + 8 * 45;
        const double* vol = states + 8 * 49;
        vd S[4], logS[4];
        for (int u = 0; u < 4; ++u) {
            S[u] = load(spot + 8 * u);
            logS[u] = vlog(S[u]);
        }
        for (int j = 0; j < b.n_options; ++j) {
            const OptionRec& p = b.options[j];
            const vd rT = ell(c, p.node);
            const vd carry = rT - p.q * p.T;  // (r - q) T
            const vd k = p.log_strike - logS[p.underlying] - carry;
            const auto smile = [&](int e) __attribute__((always_inline)) {
                const double* v = vol + 8 * (p.underlying * 20 + e * 5);
                vd below = load(v), s = below;
                for (int i = 1; i < 5; ++i) {
                    const vd here = load(v + 8 * i);
                    const vd w = vmin(vmax((k - p.k[i - 1]) * p.inv_dk[i], zero()), splat(1.0));
                    s += w * (here - below);
                    below = here;
                }
                return s;
            };
            const vd s0 = smile(p.e0);
            vd sd;
            if (p.e0 == p.e1) {
                sd = s0 * p.sqrt_T;
            } else {
                const vd s1 = smile(p.e1);
                sd = vsqrt(p.v0 * s0 * s0 + p.v1 * s1 * s1);
            }
            const vd d1 = 0.5 * sd - k / sd;
            const vd d2 = d1 - sd;
            const vd forward = S[p.underlying] * vexp(splat(-p.q * p.T));
            const vd v = p.quantity * p.w * (forward * vcdf(p.w * d1) - p.strike * vexp(-rT) * vcdf(p.w * d2));
            store(pv + 8 * p.pos, v);
        }
    }
}

// ------------------------------------------------------------------------------- credit portfolio

constexpr int kMaxSteps = 64;
constexpr double kThetaCap = 500.0;

/// Conditional distribution of one path: every issuer and step, eight at a time.
/// A cell is one group of eight issuers in one step. Work arrays belong to the caller.
struct Tilt {
    vd* p;     // [cell][8 states] probabilities
    vd* q;     // [cell][8 states] p exp(theta (l - l_max)), unnormalised
    vd* m0;    // [cell] sum of q over states
    vd* grow;  // [group][8 states] exp(theta (l - l_max)): the same in every step
};
struct Cumulants {
    double mean, variance, third;  // first three derivatives of Psi
};

/// Derivatives of Psi at theta; leaves q and m0 at this theta.
VR_INLINE Cumulants tilt_at(const CreditProgram& m, const Tilt& t, double theta) {
    for (int g = 0; g < m.groups; ++g) {
        const vd top = load(m.loss_max + 8 * g);
        for (int k = 0; k < 8; ++k) t.grow[8 * g + k] = vexp(theta * (load(m.loss + 64 * g + 8 * k) - top));
    }
    vd mean = zero(), var = zero(), third = zero();
    for (int s = 0; s < m.steps; ++s)
        for (int g = 0; g < m.groups; ++g) {
            const int c = s * m.groups + g;
            const double* l = m.loss + 64 * g;
            vd s0 = zero(), s1 = zero(), s2 = zero(), s3 = zero();
            for (int k = 0; k < 8; ++k) {
                const vd lk = load(l + 8 * k);
                const vd q = t.p[8 * c + k] * t.grow[8 * g + k];
                t.q[8 * c + k] = q;
                const vd ql = q * lk, qll = ql * lk;
                s0 += q;
                s1 += ql;
                s2 += qll;
                s3 += qll * lk;
            }
            t.m0[c] = s0;
            const vd inv = 1.0 / s0, r1 = s1 * inv, r2 = s2 * inv, r3 = s3 * inv;
            mean += r1;
            var += r2 - r1 * r1;
            third += r3 - r1 * (3.0 * r2 - 2.0 * r1 * r1);
        }
    return {hsum(mean), hsum(var), hsum(third)};
}

/// Root of Psi'(theta) = x, to |Psi'/x - 1| <= 1e-12. Psi' never decreases, so the root is unique.
///
/// Halley's iteration on g = log(Psi'/x). The logarithm, because the tilted mean grows roughly
/// exponentially and g is therefore nearly straight. Halley, because the exponentials dominate an
/// evaluation and the third cumulant reuses them: cubic convergence for a few extra products.
///
/// A step is trusted only if the previous one at least halved the residual; otherwise the next one
/// bisects. Every evaluation therefore halves either the residual or the bracket. That is the
/// guarantee section 5 asks of its "bisect at least every third step", without spending a bisection
/// on a path that is already converging.
VR_INLINE double solve_theta(const CreditProgram& m, const Tilt& t, double x, double start, int& evals) {
    const double cap = kThetaCap / x;
    double lo = 0.0, hi = cap;
    bool below_cap = false;  // known that the root is below the cap
    double theta = start > 0.0 && start < cap ? start : 0.5 * cap;
    double last = 1e300;
    for (evals = 1; evals < 400; ++evals) {
        const Cumulants f = tilt_at(m, t, theta);
        const double miss = fabs(f.mean / x - 1.0);
        if (miss <= 1e-12) return theta;
        if (f.mean < x) {
            if (theta >= cap) return cap;
            lo = theta;
        } else {
            hi = theta;
            below_cap = true;
        }
        double next = -1.0;
        if (miss <= 0.5 * last && f.variance > 0.0) {
            if (f.mean > 0.0) {
                const double g = log(f.mean / x), g1 = f.variance / f.mean, g2 = f.third / f.mean - g1 * g1;
                const double den = 2.0 * g1 * g1 - g * g2;
                next = theta - (den > g1 * g1 ? 2.0 * g * g1 / den : g / g1);
            } else {
                next = theta + (x - f.mean) / f.variance;
            }
        }
        last = miss;
        if (next >= hi && !below_cap) {
            next = cap;  // the only way to learn whether the root lies beyond the cap
        } else if (!(next > lo && next < hi)) {
            next = 0.5 * (lo + hi);
            last = 1e300;
            if (!(next > lo && next < hi)) return theta;  // the bracket is down to its last bit
        }
        theta = next;
    }
    return theta;
}

/// Starting point: theta as a function of the untilted mean, from a table made once per run.
VR_INLINE double guess_theta(const CreditRun& run, double mean) {
    int i = 1;
    while (i < kGuessNodes - 1 && mean > run.guess_mean[i]) ++i;
    const double w = (mean - run.guess_mean[i - 1]) / (run.guess_mean[i] - run.guess_mean[i - 1]);
    const double g = run.guess_theta[i - 1] + w * (run.guess_theta[i] - run.guess_theta[i - 1]);
    return g > 0.0 ? g : 1e-3 / run.x;
}

void credit_paths(const CreditProgram& m, const CreditRun& run, std::uint64_t begin, std::int64_t count, double* loss,
                  double* weight, const CreditDetail* detail) {
    const bool is = run.x > 0.0;
    const int groups = m.groups, steps = m.steps, cells = groups * steps;
    const int first = m.factors;  // issuer j draws at first + 2j and first + 2j + 1
    const int dims = first + 2 * m.n + (m.student_t ? 2 : 0);
    const int blocks = (dims + 3) / 4;

    // One scratch allocation per call, not per path.
    const unsigned long n_cells = static_cast<unsigned long>(cells);
    const unsigned long n_u = static_cast<unsigned long>(blocks + 1) / 2 * 8;  // whole vectors
    const unsigned long bytes = 64 * (n_cells * (8 + 8 + 1 + 1) + 10 * static_cast<unsigned long>(groups)) + 8 * n_u * static_cast<unsigned long>(steps) + 64;
    char* raw = static_cast<char*>(::operator new(bytes, static_cast<std::align_val_t>(64)));
    vd* p = reinterpret_cast<vd*>(raw);
    vd* q = p + 8 * n_cells;
    vd* m0 = q + 8 * n_cells;
    vd* eps = m0 + n_cells;                               // the uniforms of epsilon, by cell
    vd* grow = eps + n_cells;
    double* u_all = reinterpret_cast<double*>(grow + 8 * groups);  // [step][dimension]
    double* psi_lane = u_all + n_u * static_cast<unsigned long>(steps);  // [group * 8]
    double* eps_lane = psi_lane + 8 * groups;                            // [group * 8]
    for (unsigned long d = 0; d < n_u * static_cast<unsigned long>(steps); ++d) u_all[d] = 0.5;
    for (int j = 0; j < 8 * groups; ++j) {
        psi_lane[j] = 0.0;
        eps_lane[j] = 0.5;
    }
    const Tilt tilt{p, q, m0, grow};
    const int plain_below = static_cast<int>(run.defensive * 4096.0);

    for (std::int64_t i = 0; i < count; ++i) {
        const std::uint64_t path = begin + static_cast<std::uint64_t>(i);
        const bool mirrored = run.antithetic && (path & 1) != 0;
        const std::uint64_t draw = run.antithetic ? path >> 1 : path;
        const bool shifted = is && static_cast<int>(path & 4095) >= plain_below;

        double mu_z = 0.0, psi_step[kMaxSteps][8], z_mean[8] = {};
        vd total = zero(), sampled = zero();
        double extra = 0.0;  // replaces mean-recovery default losses by the drawn ones
        if (detail != nullptr && detail->issuer_loss != nullptr)
            for (int j = 0; j < m.n; ++j) detail->issuer_loss[j] = 0.0;

        const auto settle = [&](int s, int g, unsigned defaulted, const vd& cell_loss) __attribute__((always_inline)) {
            const double* u = u_all + static_cast<unsigned long>(s) * n_u;
            if (detail != nullptr && detail->issuer_loss != nullptr) {
                double cell[8];
                store(cell, cell_loss);
                for (int j = 0; j < 8 && 8 * g + j < m.n; ++j) detail->issuer_loss[8 * g + j] += cell[j];
            }
            for (; defaulted != 0; defaulted &= defaulted - 1) {
                const int lane = __builtin_ctz(defaulted), j = 8 * g + lane;
                if (j >= m.n) break;
                double drawn = 0.0;
                double G = 0.0;
                if (m.sigma_r != 0.0)  // xi is turned into a normal only for issuers that default
                    G = m.sqrt_rho_r * psi_step[s][m.sector[j]] + m.sqrt_1m_rho_r * norm_inv(u[first + 1 + 2 * j]);
                for (int leg = m.leg0[j]; leg < m.leg0[j + 1]; ++leg)
                    drawn += m.legs[leg].a + m.legs[leg].b * norm_cdf(m.legs[leg].q + m.sigma_r * G);
                const double change = drawn - m.loss[64 * g + lane];
                extra += change;
                if (detail != nullptr && detail->issuer_loss != nullptr) detail->issuer_loss[j] += change;
            }
        };

        for (int s = 0; s < steps; ++s) {
            double* u = u_all + static_cast<unsigned long>(s) * n_u;
            philox_uniforms(run.key, draw, static_cast<unsigned long>(s), blocks, u);
            if (mirrored)
                for (int d = 0; d < 4 * blocks; ++d) u[d] = 1.0 - u[d];

            double z8[8];
            store(z8, vinv(load(u)));
            double z[6];
            for (int d = 0; d < m.factors; ++d) {
                z[d] = z8[d];
                if (shifted) z[d] += run.mu[d];
                if (is) mu_z += run.mu[d] * z[d] - 0.5 * run.mu[d] * run.mu[d];
                z_mean[d] += z[d];
            }
            for (int r = 0; r < 6; ++r) {
                double psi = 0.0;
                for (int d = 0; d <= r && d < m.factors; ++d) psi += m.chol[r][d] * z[d];
                psi_step[s][r] = psi;
            }
            double stretch = 1.0;  // sqrt(W / 4) of the Student-t copula
            if (m.student_t) stretch = sqrt(-0.5 * log(u[dims - 2] * u[dims - 1]));

            // Scalars into lanes for the whole step first, vector work second. A vector load that
            // follows its own scalar stores immediately has to wait for them to reach the cache.
            for (int j = 0; j < m.n; ++j) {
                psi_lane[j] = psi_step[s][m.sector[j]];
                eps_lane[j] = u[first + 2 * j];
            }
            for (int g = 0; g < groups; ++g) {
                const int c = s * groups + g;
                const vd shift = load(m.b + 8 * g) * load(psi_lane + 8 * g);
                const double* a = m.a + 56 * g;
                const double* l = m.loss + 64 * g;
                if (!is) {
                    // Comparing epsilon with the threshold is the same event as u > Phi(threshold) and
                    // costs one inverse instead of seven distribution functions.
                    const vd e = vinv(load(eps_lane + 8 * g));
                    vd here = load(l);
                    unsigned defaulted = 0;
                    for (int k = 0; k < 7; ++k) {
                        const vm above = e > load(a + 8 * k) * stretch - shift;
                        if (k == 0) defaulted = ~bits(above) & 0xffu;
                        here = select(above, load(l + 8 * (k + 1)), here);
                    }
                    total += here;
                    settle(s, g, defaulted, here);
                    continue;
                }
                eps[c] = load(eps_lane + 8 * g);
                vd before = zero();
                for (int k = 0; k < 7; ++k) {
                    const vd cum = vcdf(load(a + 8 * k) * stretch - shift);
                    p[8 * c + k] = vmax(cum - before, zero());
                    before = cum;
                }
                p[8 * c + 7] = 1.0 - before;
            }
        }

        double theta = 0.0;
        if (is) {
            vd mean = zero();
            for (int c = 0; c < cells; ++c) {
                const double* l = m.loss + 64 * (c % groups);
                for (int k = 0; k < 8; ++k) mean += p[8 * c + k] * load(l + 8 * k);
            }
            int evals = 0;
            double psi_theta = 0.0;
            const double untilted = hsum(mean);
            const bool tilted = !(untilted >= run.x);
            if (tilted) {
                theta = solve_theta(m, tilt, run.x, guess_theta(run, untilted), evals);
                vd logs = zero();
                for (int c = 0; c < cells; ++c)
                    logs += vlog(m0[c]) + theta * load(m.loss_max + 8 * (c % groups));
                psi_theta = hsum(logs);
            }
            // Plain paths solve for theta too, but only for the weight: they sample untilted states.
            const vd* table = tilted && shifted ? q : p;
            for (int s = 0; s < steps; ++s)
                for (int g = 0; g < groups; ++g) {
                    const int c = s * groups + g;
                    const double* l = m.loss + 64 * g;
                    const vd scaled = tilted && shifted ? eps[c] * m0[c] : eps[c];
                    vd cum = zero(), here = load(l);
                    unsigned defaulted = 0;
                    for (int k = 0; k < 7; ++k) {
                        cum += table[8 * c + k];
                        const vm above = scaled > cum;
                        if (k == 0) defaulted = ~bits(above) & 0xffu;
                        here = select(above, load(l + 8 * (k + 1)), here);
                    }
                    sampled += here;
                    settle(s, g, defaulted, here);
                }
            const double S = hsum(sampled);
            loss[i] = S + extra;
            weight[i] = 1.0 / (run.defensive + (1.0 - run.defensive) * exp(mu_z + theta * S - psi_theta));
            if (detail != nullptr && detail->iterations != nullptr) *detail->iterations = evals;
        } else {
            loss[i] = hsum(total) + extra;
        }
        if (detail != nullptr && detail->theta != nullptr) *detail->theta = theta;
        if (detail != nullptr && detail->z_mean != nullptr)
            for (int d = 0; d < 6; ++d) detail->z_mean[d] = z_mean[d] / steps;
    }
    ::operator delete(raw, static_cast<std::align_val_t>(64));
}

template <class F>
VR_INLINE void map_n(const double* x, double* y, std::int64_t n, F f) {
    std::int64_t i = 0;
    for (; i + 8 <= n; i += 8) store(y + i, f(load(x + i)));
    if (i == n) return;
    double last[8] = {0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5};
    for (std::int64_t j = i; j < n; ++j) last[j - i] = x[j];
    store(last, f(load(last)));
    for (std::int64_t j = i; j < n; ++j) y[j] = last[j - i];
}
void exp_n(const double* x, double* y, std::int64_t n) { map_n(x, y, n, [](const vd& v) { return vexp(v); }); }
void log_n(const double* x, double* y, std::int64_t n) { map_n(x, y, n, [](const vd& v) { return vlog(v); }); }
void cdf_n(const double* x, double* y, std::int64_t n) { map_n(x, y, n, [](const vd& v) { return vcdf(v); }); }
void inv_n(const double* x, double* y, std::int64_t n) { map_n(x, y, n, [](const vd& v) { return vinv(v); }); }

}  // namespace

extern const Kernels kTable;
const Kernels kTable{VR_ISA_NAME, value_book, credit_paths, exp_n, log_n, cdf_n, inv_n};

}  // namespace veririsk::VR_ISA
