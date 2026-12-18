// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Exact sums of products of doubles, for the exact decisions of the 3D geometry
// (docs/geometry3d.md section 6).
//
// A term is sign * f[0] * ... * f[n - 1] * 2^shift with 1 <= n <= 3 finite doubles of any size
// (subnormals included) and |shift| <= 64. A sum of up to kMaxTerms3 terms is evaluated in two
// stages: a floating-point filter that answers only when its error bound proves the sign (every
// partial product a normal double well inside the range, so that no rounding underflows or
// overflows), then exact integers (every double is m 2^e with m an integer below 2^53; the terms
// are added as natural numbers with bit 0 at the smallest exponent present). The answer never
// depends on the stage.
#pragma once

#include <cstddef>
#include <cstdint>

namespace camclip {
namespace detail3 {

inline constexpr int kMaxTerms3 = 32;

struct Term3 {
    double f[3] = {1.0, 1.0, 1.0};
    int    n = 0;        // factors used, 1 to 3
    int    sign = 1;     // +1 or -1
    int    shift = 0;    // the term is multiplied by 2^shift
};

// The sign (-1, 0, 1) of the sum of the terms. With filter false the exact stage alone decides
// (for the tests, which compare the stages).
int exactSign(const Term3* terms, int count, bool filter = true);

// The sum of the terms as mant 2^exp with mant 0 or 1 <= |mant| < 2: the exact sum rounded to
// nearest at 53 bits (ties to even), so |mant 2^exp - sum| <= 2^-53 |sum| at any exponent.
// mant 0 (exp 0) for an exact zero.
void exactScaled(const Term3* terms, int count, double& mant, long& exp);

// The sum as a double: exactScaled, then scaled to its exponent. Within 2^-53 |sum| where the
// sum is a normal double; below 2^-1022 rounded once more at its own size (error at most
// 2^-53 |sum| + 2^-1075); beyond the doubles an infinity.
double roundedSum(const Term3* terms, int count);

// The exact sum of any number of terms (at most 2^40) rounded once to the nearest double,
// ties to even, subnormal results included (error at most 2^-53 |sum| + 2^-1075); beyond the
// doubles an infinity. The terms are read twice (their smallest exponent first, then the sum);
// no allocation.
double roundedSumAny(const Term3* terms, std::size_t count);

// Term builders.
inline Term3 term(int sign, double a)
{
    Term3 t;
    t.f[0] = a;
    t.n = 1;
    t.sign = sign;
    return t;
}
inline Term3 term(int sign, double a, double b, int shift = 0)
{
    Term3 t;
    t.f[0] = a;
    t.f[1] = b;
    t.n = 2;
    t.sign = sign;
    t.shift = shift;
    return t;
}
inline Term3 term(int sign, double a, double b, double c)
{
    Term3 t;
    t.f[0] = a;
    t.f[1] = b;
    t.f[2] = c;
    t.n = 3;
    t.sign = sign;
    return t;
}

} // namespace detail3
} // namespace camclip
