// CamClip v1. SPDX-License-Identifier: MIT
//
// Exact signs of small polynomials in doubles, for any finite doubles.
//
//   productSumSign      the sign of sum over k of s[k] x[k] y[k] 2^shift[k] (up to 8 terms), in
//                       integers: nothing is rounded, nothing can underflow or overflow.
//   chordAtMostHalfEps  whether |a - b| <= eps / 2, exactly (the chord rule of 3.2 on what is
//                       written).
#pragma once

#include "camclip/types.h"

namespace camclip {
namespace detail {

// The sign (-1, 0, 1) of sum over k < count of s[k] x[k] y[k] 2^shift[k]: s[k] = +-1, x[k] and
// y[k] finite doubles, |shift[k]| <= 8, count <= 8.
int productSumSign(const double* x, const double* y, const int* s, const int* shift, int count);

// Whether |a - b| <= eps / 2, exactly, for any finite a, b and eps > 0.
bool chordAtMostHalfEps(Point a, Point b, double eps);

} // namespace detail
} // namespace camclip
