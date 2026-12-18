// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Exact dyadic numbers sign * m * 2^e (m a natural number of any length) for the exact decisions
// of 3D paths against planes (docs/geometry3d.md section 6). Every double is one exactly; sums,
// differences and products are exact, so the sign of any polynomial in doubles is exact.
// Nothing rounds, overflows or underflows; memory grows with the spread of the exponents (a few
// hundred words at most for the polynomials of degree 8 in doubles used here).
#pragma once

#include <cstdint>
#include <vector>

namespace camclip {
namespace detail3 {

class Big {
public:
    Big() = default;                                  // 0
    explicit Big(double x);                           // x finite
    int sign() const noexcept { return m_sign; }
    bool isZero() const noexcept { return m_sign == 0; }

    friend Big operator+(const Big& a, const Big& b);
    friend Big operator-(const Big& a, const Big& b);
    friend Big operator*(const Big& a, const Big& b);
    friend Big operator-(const Big& a);
    Big timesPow2(long k) const;                      // exact

    // The value as mant 2^exp, mant 0 or 0.5 <= |mant| < 1, rounded to 53 bits (to nearest,
    // ties to even): within 2^-53 of the value relative.
    void scaled(double& mant, long& exp) const;
    // The value rounded to a double (to nearest, then scaled: below 2^-1022 rounded once more;
    // beyond the doubles an infinity).
    double toDouble() const;

private:
    int m_sign = 0;
    long m_exp = 0;                                   // value = sign * mag * 2^exp
    std::vector<std::uint32_t> m_mag;                 // little-endian words, no zero top word
    void trim();
};

// The sign of a + b sqrt(d), d >= 0.
int signPlusSqrt(const Big& a, const Big& b, const Big& d);

} // namespace detail3
} // namespace camclip
