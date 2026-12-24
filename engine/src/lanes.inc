// Eight doubles as one value, on whatever vector registers the instruction set has.
//
// `vd` is one 512-bit, two 256-bit or four 128-bit registers, and `vm` a comparison result. The
// operations are spelled as intrinsics because compilers split a 64-byte generic vector into scalars
// as soon as it is compared, which made the narrower versions several times slower.
// Included inside the per-ISA namespace of kernel_body.inc.

#define VR_INLINE [[gnu::always_inline]] static inline

#if defined(__AVX512F__)
#define VR_EACH(X) X(a)
#define VR_WIDTH 8
#define VR_OP(name) _mm512_##name##_pd
#define VR_IOP(name) _mm512_##name##_epi64
#define VR_AS_INT _mm512_castpd_si512
#define VR_AS_DBL _mm512_castsi512_pd
#define VR_SET1I _mm512_set1_epi64
#define VR_AND _mm512_and_si512
#define VR_OR _mm512_or_si512
typedef __m512d vr_reg;
typedef __mmask8 vr_mask;
#elif defined(__AVX2__)
#define VR_EACH(X) X(a) X(b)
#define VR_WIDTH 4
#define VR_OP(name) _mm256_##name##_pd
#define VR_IOP(name) _mm256_##name##_epi64
#define VR_AS_INT _mm256_castpd_si256
#define VR_AS_DBL _mm256_castsi256_pd
#define VR_SET1I _mm256_set1_epi64x
#define VR_AND _mm256_and_si256
#define VR_OR _mm256_or_si256
typedef __m256d vr_reg;
typedef __m256d vr_mask;
#else
// Portable version: 16-byte generic vectors, which map to one SSE2 or NEON register each.
#define VR_EACH(X) X(a) X(b) X(c) X(d)
#define VR_WIDTH 2
typedef double vr_reg __attribute__((vector_size(16)));
typedef long long vr_int __attribute__((vector_size(16)));
typedef vr_int vr_mask;
#define VR_OP(name) p_##name
#define VR_IOP(name) p_##name##_i
#define VR_AS_INT(x) reinterpret_cast<vr_int>(x)
#define VR_AS_DBL(x) reinterpret_cast<vr_reg>(x)
#define VR_SET1I(x) p_set1_i(x)
#define VR_AND(x, y) ((x) & (y))
#define VR_OR(x, y) ((x) | (y))
VR_INLINE vr_reg p_set1(double x) { return vr_reg{x, x}; }
VR_INLINE vr_int p_set1_i(long long x) { return vr_int{x, x}; }
VR_INLINE vr_reg p_loadu(const double* p) { return vr_reg{p[0], p[1]}; }
VR_INLINE void p_storeu(double* p, vr_reg x) { p[0] = x[0], p[1] = x[1]; }
VR_INLINE vr_reg p_add(vr_reg x, vr_reg y) { return x + y; }
VR_INLINE vr_reg p_sub(vr_reg x, vr_reg y) { return x - y; }
VR_INLINE vr_reg p_mul(vr_reg x, vr_reg y) { return x * y; }
VR_INLINE vr_reg p_div(vr_reg x, vr_reg y) { return x / y; }
VR_INLINE vr_reg p_blend(vr_mask m, vr_reg yes, vr_reg no) {
    return VR_AS_DBL((m & VR_AS_INT(yes)) | (~m & VR_AS_INT(no)));
}
VR_INLINE vr_reg p_max(vr_reg x, vr_reg y) { return p_blend(x > y, x, y); }
VR_INLINE vr_reg p_min(vr_reg x, vr_reg y) { return p_blend(x < y, x, y); }
VR_INLINE vr_reg p_sqrt(vr_reg x) { return vr_reg{__builtin_sqrt(x[0]), __builtin_sqrt(x[1])}; }
VR_INLINE int p_movemask(vr_mask m) { return static_cast<int>((m[0] & 1) | (m[1] & 2)); }
typedef unsigned long long vr_uint __attribute__((vector_size(16)));
VR_INLINE vr_int p_add_i(vr_int x, vr_int y) {
    return reinterpret_cast<vr_int>(reinterpret_cast<vr_uint>(x) + reinterpret_cast<vr_uint>(y));
}
VR_INLINE vr_int p_sub_i(vr_int x, vr_int y) {
    return reinterpret_cast<vr_int>(reinterpret_cast<vr_uint>(x) - reinterpret_cast<vr_uint>(y));
}
VR_INLINE vr_int p_slli_i(vr_int x, int n) { return reinterpret_cast<vr_int>(reinterpret_cast<vr_uint>(x) << n); }
VR_INLINE vr_int p_srli_i(vr_int x, int n) { return reinterpret_cast<vr_int>(reinterpret_cast<vr_uint>(x) >> n); }
#endif

struct vd {
#define VR_DECL(f) vr_reg f;
    VR_EACH(VR_DECL)
#undef VR_DECL
};
struct vm {
#define VR_DECL(f) vr_mask f;
    VR_EACH(VR_DECL)
#undef VR_DECL
};

VR_INLINE vd splat(double x) {
    vd r;
#define VR_STEP(f) r.f = VR_OP(set1)(x);
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
VR_INLINE vd zero() { return splat(0.0); }
VR_INLINE vd load(const double* p) {
    vd r;
    int i = 0;
#define VR_STEP(f) r.f = VR_OP(loadu)(p + VR_WIDTH * i++);
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
VR_INLINE void store(double* p, const vd& x) {
    int i = 0;
#define VR_STEP(f) VR_OP(storeu)(p + VR_WIDTH * i++, x.f);
    VR_EACH(VR_STEP)
#undef VR_STEP
}

#define VR_BINARY(sym, name)                                   \
    VR_INLINE vd operator sym(const vd& x, const vd& y) {      \
        vd r;                                                  \
        VR_EACH(VR_STEP_##name)                                \
        return r;                                              \
    }                                                          \
    VR_INLINE vd operator sym(const vd& x, double y) { return x sym splat(y); } \
    VR_INLINE vd operator sym(double x, const vd& y) { return splat(x) sym y; }
#define VR_STEP_add(f) r.f = VR_OP(add)(x.f, y.f);
#define VR_STEP_sub(f) r.f = VR_OP(sub)(x.f, y.f);
#define VR_STEP_mul(f) r.f = VR_OP(mul)(x.f, y.f);
#define VR_STEP_div(f) r.f = VR_OP(div)(x.f, y.f);
VR_BINARY(+, add)
VR_BINARY(-, sub)
VR_BINARY(*, mul)
VR_BINARY(/, div)
VR_INLINE vd operator-(const vd& x) { return splat(-0.0) - x; }
VR_INLINE vd& operator+=(vd& x, const vd& y) { return x = x + y; }

// A second operand that is NaN wins in both, as the hardware defines it. Inputs are never NaN.
VR_INLINE vd vmax(const vd& x, const vd& y) {
    vd r;
#define VR_STEP(f) r.f = VR_OP(max)(x.f, y.f);
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
VR_INLINE vd vmin(const vd& x, const vd& y) {
    vd r;
#define VR_STEP(f) r.f = VR_OP(min)(x.f, y.f);
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
VR_INLINE vd vsqrt(const vd& x) {
    vd r;
#define VR_STEP(f) r.f = VR_OP(sqrt)(x.f);
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
/// Clears the bits that are zero in `keep`.
VR_INLINE vd mask_bits(const vd& x, long long keep) {
    vd r;
#define VR_STEP(f) r.f = VR_AS_DBL(VR_AND(VR_AS_INT(x.f), VR_SET1I(keep)));
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
VR_INLINE vd vabs(const vd& x) { return mask_bits(x, 0x7fffffffffffffffLL); }

VR_INLINE vm operator>(const vd& x, const vd& y) {
    vm r;
#if defined(__AVX512F__)
#define VR_STEP(f) r.f = _mm512_cmp_pd_mask(x.f, y.f, _CMP_GT_OQ);
#elif defined(__AVX2__)
#define VR_STEP(f) r.f = _mm256_cmp_pd(x.f, y.f, _CMP_GT_OQ);
#else
#define VR_STEP(f) r.f = x.f > y.f;
#endif
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
VR_INLINE vm operator>(const vd& x, double y) { return x > splat(y); }
VR_INLINE vm operator<(const vd& x, double y) { return splat(y) > x; }

/// yes where m, no elsewhere.
VR_INLINE vd select(const vm& m, const vd& yes, const vd& no) {
    vd r;
#if defined(__AVX512F__)
#define VR_STEP(f) r.f = _mm512_mask_blend_pd(m.f, no.f, yes.f);
#elif defined(__AVX2__)
#define VR_STEP(f) r.f = _mm256_blendv_pd(no.f, yes.f, m.f);
#else
#define VR_STEP(f) r.f = p_blend(m.f, yes.f, no.f);
#endif
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
/// One bit per lane that is true.
VR_INLINE unsigned bits(const vm& m) {
#if defined(__AVX512F__)
    return m.a;
#else
    unsigned r = 0;
    int i = 0;
#define VR_STEP(f) r |= static_cast<unsigned>(VR_OP(movemask)(m.f)) << (VR_WIDTH * i++);
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
#endif
}

/// The low bits of t, as an integer n, turned into the double 2^n.
VR_INLINE vd exponent_from_low_bits(const vd& t) {
    vd r;
#define VR_STEP(f) \
    r.f = VR_AS_DBL(VR_IOP(add)(VR_IOP(slli)(VR_AS_INT(t.f), 52), VR_SET1I(0x3ff0000000000000LL)));
    VR_EACH(VR_STEP)
#undef VR_STEP
    return r;
}
/// x = 2^k m with m in [sqrt(1/2), sqrt(2)), for positive normal x.
VR_INLINE void split_exponent(const vd& x, vd& k, vd& m) {
    // Biased by 1023 so that a logical shift suffices; AVX2 and SSE2 have no 64-bit arithmetic one.
    // OR-ing a small integer into the bits of 2^52 converts it to a double.
#define VR_STEP(f)                                                                                     \
    {                                                                                                  \
        const auto ix = VR_AS_INT(x.f);                                                                \
        const auto kb = VR_IOP(srli)(VR_IOP(add)(ix, VR_SET1I(0x3ff0000000000000LL - 0x3fe6a09e667f3bcdLL)), 52); \
        m.f = VR_AS_DBL(VR_IOP(add)(VR_IOP(sub)(ix, VR_IOP(slli)(kb, 52)), VR_SET1I(0x3ff0000000000000LL)));      \
        k.f = VR_OP(sub)(VR_AS_DBL(VR_OR(kb, VR_SET1I(0x4330000000000000LL))), VR_OP(set1)(0x1p52 + 1023.0));     \
    }
    VR_EACH(VR_STEP)
#undef VR_STEP
}

/// Fixed order of addition, so the sum does not depend on the instruction set.
VR_INLINE double hsum(const vd& x) {
    double v[8];
    store(v, x);
    return ((v[0] + v[1]) + (v[2] + v[3])) + ((v[4] + v[5]) + (v[6] + v[7]));
}
