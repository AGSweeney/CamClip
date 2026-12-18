// CamClip v1. SPDX-License-Identifier: MIT
//
// How many equal chords an arc needs for a given deviation.
// With x half the angle of one chord:
//
//   vertices on the arc           sagitta   r (1 - cos x) = 2 r sin^2(x / 2)
//   chords tangent to the arc     excess    r (1 / cos x - 1) = 2 r sin^2(x / 2) / cos x
//   vertices at 2 r / (1 + cos x) both      r tan^2(x / 2)
//
// The largest chord angle for a tolerance tol follows without cancellation:
//
//   on the arc    phi = 4 asin(sqrt(tol / (2 r)))
//   tangent       phi = 4 asin(sqrt(tol / (2 (r + tol))))      always under half a turn
//
// The count is ceil(|sweep| / phi). Because the quotient is rounded, the count is then
// checked against the deviation itself and raised until the deviation, with a margin of
// 2^-40 of itself, is within tol; it is therefore never one too small.
#pragma once

#include <cmath>
#include <cstddef>

namespace camclip {
namespace detail {

inline constexpr double chordMargin = 1.0 + 9.094947017729282e-13;    // 1 + 2^-40
inline constexpr std::size_t chordCountLimit = static_cast<std::size_t>(1) << 30;

inline double insideDeviation(double radius, double absSweep, std::size_t n)
{
    const double s = std::sin(absSweep / (4.0 * static_cast<double>(n)));
    return 2.0 * (radius * s * s);              // the same bits as 2 r s s, without 2 r overflowing
}

// Infinite when the chords cannot be tangent (a chord angle of half a turn or more).
inline double outsideDeviation(double radius, double absSweep, std::size_t n)
{
    const double x = absSweep / (2.0 * static_cast<double>(n));
    const double c = std::cos(x);
    if (!(x < 1.5707963267948966) || !(c > 0.0))
        return HUGE_VAL;
    const double s = std::sin(0.5 * x);
    return 2.0 * (radius * s * s / c);
}

inline double centredDeviation(double radius, double absSweep, std::size_t n)
{
    const double t = std::tan(absSweep / (4.0 * static_cast<double>(n)));
    return radius * t * t;
}

inline std::size_t countFromAngle(double absSweep, double phi)
{
    const double q = std::ceil(absSweep / phi);
    if (!(q >= 1.0))
        return 1;
    if (q >= static_cast<double>(chordCountLimit))
        return chordCountLimit;
    return static_cast<std::size_t>(q);
}

// The tolerance flatten works to for an arc whose box has the largest coordinate size
// maxCoord: tol, but not under 2^-53 maxCoord, which is half a unit in the last place of
// that coordinate or less. A vertex is a pair of doubles, so a finer tolerance cannot be
// met by the points anyway (G13 allows 4 units of the grid), and it
// would ask for up to 2^30 chords per arc. At the grid value an arc needs fewer than 2^28
// chords whatever its radius and sweep, so chordCountLimit is never reached: n is about
// |sweep| sqrt(2 r / tol) / 4, and maxCoord is at least c / (2 sqrt 2) for the chord
// c = 2 r sin(|sweep| / 2), and at least r / 2 for an arc over half a turn; that gives
// n < 1.3e8 up to half a turn and n < 2 pi 2^25 = 2.1e8 beyond.
inline double gridTolerance(double tol, double maxCoord)
{
    const double grid = maxCoord * 1.1102230246251565e-16;     // 2^-53
    return tol > grid ? tol : grid;
}

// sqrt(tol / (2 r)), the sine of a quarter of the largest chord angle on the arc. Above
// r = DBL_MAX / 2 the product 2 r overflows, which made the quotient 0, the chord angle 0
// and the count the cap; there the root is taken as sqrt(tol / 2) / sqrt(r). Below it the
// form is the one above, bit for bit.
//
// The overflow is decided on r itself: 2 r is exact, and finite exactly when r < 2^1023. A
// test of the product against infinity is the same test, but GCC 13.1 at -O1 and above drops
// it where this is inlined after a test r < inf (it takes the product of finite doubles to be
// finite), and an arc of radius 2^1023 got 2^30 chords.
inline double insideQuarterSine(double radius, double tol)
{
    if (radius < 0x1p+1023)
        return std::sqrt(tol / (2.0 * radius));
    return std::sqrt(0.5 * tol) / std::sqrt(radius);
}

// sqrt(tol / (2 (r + tol))), always under sqrt(1/2). When 2 (r + tol) overflows, both are
// divided by m = max(r, tol) first; an infinite tolerance gives the limit sqrt(1/2). The
// overflow is decided on the sum, as in insideQuarterSine.
inline double outsideQuarterSine(double radius, double tol)
{
    const double sum = radius + tol;
    if (sum < 0x1p+1023)
        return std::sqrt(tol / (2.0 * sum));
    if (!(tol < HUGE_VAL))
        return 0.7071067811865476;
    const double m = radius > tol ? radius : tol;
    return std::sqrt(0.5 * tol) / (std::sqrt(m) * std::sqrt(radius / m + tol / m));
}

// Chords with their ends on the arc, sagitta at most tol. tol > 0.
inline std::size_t insideChordCount(double radius, double absSweep, double tol)
{
    const double s = insideQuarterSine(radius, tol);
    if (!(s < 1.0))
        return 1;                                // the tolerance covers the whole circle
    std::size_t n = countFromAngle(absSweep, 4.0 * std::asin(s));
    while (n < chordCountLimit && insideDeviation(radius, absSweep, n) * chordMargin > tol)
        ++n;
    return n;
}

// Chords tangent to the arc, corners at most tol outside it. tol > 0. A chord angle of half
// a turn or more has no tangent corner at all (outsideDeviation is infinite), and that is
// refused also when tol itself is infinite.
inline std::size_t outsideChordCount(double radius, double absSweep, double tol)
{
    const double s = outsideQuarterSine(radius, tol);
    std::size_t n = countFromAngle(absSweep, 4.0 * std::asin(s));
    for (; n < chordCountLimit; ++n) {
        const double dev = outsideDeviation(radius, absSweep, n);
        if (dev < HUGE_VAL && !(dev * chordMargin > tol))
            break;
    }
    return n;
}

} // namespace detail
} // namespace camclip
