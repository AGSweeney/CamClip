// CamClip v1. SPDX-License-Identifier: MIT
//
// The working format of the long double stages of src/arr (stage 1 of the exact kernel, its
// intervals and estimates, the filters of the cells, the pieces and the weld).
// Every error bound of those stages is stated in the constants below, for any
// IEEE binary format of p >= 53 digits, not in the x87 format.
//
// Ld is long double where that is a hardware format: the x87's (p = 64: x86 with MinGW, GCC,
// Clang) or the double itself (p = 53: Apple arm64, MSVC). Where long double is a format done in
// software (IEEE quad, p = 113: Linux on arm64 and other 64-bit ARM, RISC-V and the like), Ld is
// double: the bounds hold for p = 53 as they do on macOS ARM64, and the stages run at hardware speed
// (in quad every operation is a library call, and the filters cost more than the exact stage they
// spare). CAMCLIP_LD_NATIVE=1 keeps long double there (a check of the bounds at p = 113);
// CAMCLIP_LD_DOUBLE=1 makes Ld double everywhere (a check of the p = 53 form on x86).
// On x86 Ld is long double and every constant has its x87 value.
#pragma once

#include <cmath>
#include <limits>
#include <type_traits>

namespace camclip {
namespace detail {

#if defined(CAMCLIP_LD_NATIVE) && CAMCLIP_LD_NATIVE
inline constexpr bool kLdNative = true;
#elif defined(CAMCLIP_LD_DOUBLE) && CAMCLIP_LD_DOUBLE
inline constexpr bool kLdNative = false;
#else
inline constexpr bool kLdNative = std::numeric_limits<long double>::digits == 64 ||
                                  std::numeric_limits<long double>::digits == 53;
#endif

using Ld = std::conditional_t<kLdNative, long double, double>;
using LdLimits = std::numeric_limits<Ld>;

static_assert(LdLimits::is_iec559 && LdLimits::radix == 2, "Ld must be an IEEE 754 binary format");
static_assert(LdLimits::digits >= 53, "Ld must have at least the digits of a double");
static_assert(LdLimits::has_denorm == std::denorm_present, "Ld must have gradual underflow");

// p, the digits of the significand (64 on x87, 53 for a double, 113 for a native quad).
inline constexpr int kLdDigits = LdLimits::digits;

// 2^k for -16000 < k < 16000 within the range of Ld, as a constant expression (exact: a product
// of powers of two that stays in the normal range).
constexpr Ld ldPow2(int k)
{
    Ld r = Ld(1.0);
    for (; k > 0; --k)
        r *= Ld(2.0);
    for (; k < 0; ++k)
        r *= Ld(0.5);
    return r;
}

// 2^(1 - p): twice the unit roundoff u = 2^-p of round to nearest (2^-63 on x87, 2^-52 double,
// 2^-112 quad).
inline constexpr Ld kLdEps = LdLimits::epsilon();
static_assert(kLdEps == ldPow2(1 - kLdDigits), "epsilon is 2^(1 - digits)");

// 2^82 times the smallest normal number: 2^-16300 on x87 and for IEEE quad, 2^-940 for a double.
// An absolute term that covers any sum of a few underflow errors (each at most half the smallest
// subnormal, 2^-(p-1) of the smallest normal: 2^-16446 on x87, 2^-16495 quad, 2^-1075 double)
// with a factor of at least 2^130 to spare, and is itself a normal number far above the subnormal
// range.
inline constexpr Ld kLdTiny = LdLimits::min() * ldPow2(82);
static_assert(kLdTiny >= LdLimits::denorm_min() * ldPow2(130), "kLdTiny is far above the underflow errors");
static_assert(kLdTiny > LdLimits::min() * ldPow2(64), "kLdTiny is far above the subnormal range");

// 2^(m + 2p) with m the smallest normal exponent, rounded up to an even exponent and halved:
// a magnitude whose square is at least the smallest normal number times 2^(2p), so that squares
// and products of two such values (and sums of them) carry only relative rounding errors, with
// every underflow error below 2^-2p of them. 2^-8125 on x87 and 2^-8076 for quad (no double input
// reaches below either), 2^-456 for a double.
inline constexpr Ld kLdSquareSafe = ldPow2((LdLimits::min_exponent + 2 * kLdDigits) / 2 + 1);

// sqrt(x^2 + y^2) in Ld for x and y each 0 or at least the smallest subnormal double in
// magnitude (differences of doubles): within 2^(1-p) h + kLdHypotTiny of h = sqrt(x^2 + y^2)
// (two squares and a sum, then sqrt: 3/2 u + u/2 + u/2 < 2u relative; the absolute term is the
// rounding of a subnormal result to the grid of Ld's smallest subnormal). Where the larger of the
// two is under kLdSquareSafe its square could lose bits to underflow: both are first scaled up by
// a power of two (exact) and the root scaled back down, the one step that can round to that grid
// (only for a 53-bit Ld, where a result under 2^-1022 is subnormal). On x87 and for quad every
// nonzero such value is above kLdSquareSafe and the form is sqrt(x x + y y) itself.
inline constexpr Ld kLdHypotTiny = LdLimits::denorm_min();   // twice the largest such rounding
inline Ld ldHypot(Ld x, Ld y)
{
    if constexpr (kLdSquareSafe <= static_cast<Ld>(std::numeric_limits<double>::denorm_min())) {
        return std::sqrt(x * x + y * y);
    } else {
        const Ld s = std::fabs(x) > std::fabs(y) ? std::fabs(x) : std::fabs(y);
        if (s >= kLdSquareSafe || s == Ld(0.0))
            return std::sqrt(x * x + y * y);
        // s >= 2^-1074 >= kLdSquareSafe / up, s up < kLdSquareSafe up: no overflow.
        constexpr Ld up = kLdSquareSafe / static_cast<Ld>(std::numeric_limits<double>::denorm_min());
        const Ld xs = x * up, ys = y * up;
        return std::sqrt(xs * xs + ys * ys) / up;
    }
}

} // namespace detail
} // namespace camclip
