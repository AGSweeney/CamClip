// CamClip v1. SPDX-License-Identifier: MIT
//
// Tolerance() and minTolerance().
//
//   T0.1  eps is exactly a power of two
//   T0.2  M = eps * 2^32 is at least the half diagonal of the box and less than twice it
//   T0.3  scaling the box by a power of two scales eps exactly
//   T0.4  eps does not depend on where the box is while its largest coordinate size X is
//         below 2^16 M; anywhere, eps = max(M 2^-32, 32 ulp(X)) exactly (options.h)
//   T0.5  minTolerance = eps / 16, exactly, where the grid term does not decide
//   T0.6  T0.2 decided in whole numbers, for boxes anywhere and next to powers of two: M is
//         the smallest power of two that is not below the half diagonal, and tolerance and
//         floor are the rule of options.h with that M, exactly
//   T0.7  every finite box with an extent has a finite, positive tolerance and floor
//   T0.8  far from the origin: eps and floor are 32 ulp(X) from X = 2^16 M (eps) and
//         X = 2^12 M (floor) on, M 2^-32 and M 2^-36 below; two roundings at X,
//         sqrt(2) ulp(X), within eps / 16 and floor / 16 for drawings moved 2^20 to 2^40
//         times their size

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <utility>

#include "camclip/options.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using camclip::test::Rng;

namespace {

long g_nearOrigin = 0;      // T0.4 cases where the grid term does not decide
long g_gridDecides = 0;     // T0.6 cases where it does

// The grid term of options.h, 32 ulp(X) = 2^(ilogb(X) - 47), as an exponent.
int gridExponent(const Box& b)
{
    const double x = std::fmax(std::fmax(std::fabs(b.xmin), std::fabs(b.xmax)),
                               std::fmax(std::fabs(b.ymin), std::fabs(b.ymax)));
    return std::ilogb(x) - 47;
}

int maxOf(int a, int b, int c)
{
    return std::max(std::max(a, b), c);
}

Box box(double x0, double y0, double x1, double y1)
{
    Box b;
    b.xmin = x0;
    b.ymin = y0;
    b.xmax = x1;
    b.ymax = y1;
    return b;
}

// A box about the origin whose half diagonal is exactly half.
Box boxOfHalfDiagonal(double half)
{
    // 3-4-5: half extents 0.6 half and 0.8 half would round; use an axis-aligned sliver.
    return box(-half, 0.0, half, 0.0);
}

double mantissaError(double x)
{
    int e = 0;
    return std::fabs(std::frexp(x, &e) - 0.5);
}

void table()
{
    // The table of 9.1. "Up to 64 mm" is work whose half diagonal is at most 64.
    CHECK(tolerance(boxOfHalfDiagonal(64.0)) == std::ldexp(64.0, -32));
    CHECK(tolerance(boxOfHalfDiagonal(1024.0)) == std::ldexp(1024.0, -32));
    CHECK(tolerance(boxOfHalfDiagonal(4096.0)) == std::ldexp(4096.0, -32));
    CHECK_NEAR(tolerance(boxOfHalfDiagonal(64.0)), 1.5e-8, 0.01e-8);
    CHECK_NEAR(tolerance(boxOfHalfDiagonal(1024.0)), 2.4e-7, 0.02e-7);
    CHECK_NEAR(tolerance(boxOfHalfDiagonal(4096.0)), 9.5e-7, 0.04e-7);
    // Just above a power of two the next one is used; just below, the same.
    CHECK(tolerance(boxOfHalfDiagonal(64.00000000000001)) == std::ldexp(128.0, -32));
    CHECK(tolerance(boxOfHalfDiagonal(63.99999999999999)) == std::ldexp(64.0, -32));
    CHECK(tolerance(boxOfHalfDiagonal(33.0)) == std::ldexp(64.0, -32));
    // The automatic value is about 2.33e-10 M, and the radius cap eps * 2^44 is 4096 M.
    const double eps = tolerance(boxOfHalfDiagonal(1.0));
    CHECK_NEAR(eps, 2.33e-10, 0.005e-10);
    CHECK(std::ldexp(eps, 44) == 4096.0);
    // A 3-4-5 box: half diagonal 2.5, M = 4.
    CHECK(tolerance(box(10.0, 20.0, 13.0, 24.0)) == std::ldexp(4.0, -32));
    CHECK(minTolerance(box(10.0, 20.0, 13.0, 24.0)) == std::ldexp(4.0, -36));

    // Nothing to work on: no tolerance.
    CHECK(tolerance(Box()) == 0.0 && minTolerance(Box()) == 0.0);
    CHECK(tolerance(box(5.0, 5.0, 5.0, 5.0)) == 0.0);
    CHECK(tolerance(box(1.0, 0.0, 0.0, 1.0)) == 0.0);    // xmax < xmin: empty
    // Very large and very small work stays finite and positive.
    const double big = tolerance(box(-1e300, -1e300, 1e300, 1e300));
    CHECK(std::isfinite(big) && big > 0.0 && mantissaError(big) == 0.0);
    const double tiny = tolerance(box(0.0, 0.0, 1e-200, 1e-200));
    CHECK(tiny > 0.0 && mantissaError(tiny) == 0.0);
}

void random(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long i = 0; i < count; ++i) {
        // Extents with 30 bits, so that the box can be moved without rounding (T0.4).
        const double size = std::ldexp(1.0, rng.range(-40, 40));
        const double w = size * static_cast<double>(rng.range(0, 1 << 30)) / 1073741824.0;
        const double h = size * static_cast<double>(rng.range(0, 1 << 30)) / 1073741824.0;
        if (w == 0.0 && h == 0.0)
            continue;
        const Box b = box(-0.5 * w, -0.5 * h, 0.5 * w, 0.5 * h);
        const double eps = tolerance(b);
        const double m = std::ldexp(eps, 32);
        const double half = 0.5 * std::hypot(w, h);

        GUARANTEE("T0.1 eps power of two", mantissaError(eps), 0.0);
        // M >= half (as a ratio half / M <= 1) and M < 2 half up to the rounding of hypot.
        GUARANTEE("T0.2 half diagonal / M", half / m, 1.0);
        GUARANTEE_AT_LEAST("T0.2 half diagonal / M, floor", half / m, 0.5 * (1.0 - 4e-16));

        const int k = rng.range(-30, 30);
        const Box scaled = box(std::ldexp(b.xmin, k), std::ldexp(b.ymin, k), std::ldexp(b.xmax, k),
                               std::ldexp(b.ymax, k));
        GUARANTEE("T0.3 power-of-two scaling", std::fabs(tolerance(scaled) - std::ldexp(eps, k)), 0.0);

        // A shift by whole multiples of the size keeps the extent exact.
        const double dx = size * rng.range(-1000, 1000), dy = size * rng.range(-1000, 1000);
        const Box moved = box(b.xmin + dx, b.ymin + dy, b.xmax + dx, b.ymax + dy);
        if (!(moved.xmax - moved.xmin == w && moved.ymax - moved.ymin == h))
            CHECK_MSG(false, "the test moved a box inexactly");
        // eps of the moved box: that of the box about the origin, unless the doubles at the
        // moved box are coarser (32 ulp(X) above it); then exactly 32 ulp(X).
        const double grid = std::ldexp(1.0, gridExponent(moved));
        GUARANTEE("T0.4 rule eps = max(M 2^-32, 32 ulp(X))",
                  std::fabs(tolerance(moved) - std::fmax(eps, grid)), 0.0);
        if (grid <= eps) {
            ++g_nearOrigin;
            GUARANTEE("T0.4 position independence, X < 2^16 M", std::fabs(tolerance(moved) - eps), 0.0);
        }

        GUARANTEE("T0.5 floor = eps / 16", std::fabs(minTolerance(b) - eps / 16.0), 0.0);
    }
}

// T0.6. The extents are whole multiples W and G of a unit 2^j with W, G <= 2^30, so that
// W^2 + G^2 fits 64 bits and "half diagonal <= M < 2 half diagonals" is decided without a
// rounding: with M = 2^q units it reads 2^(2q) < W^2 + G^2 <= 2^(2q + 2). The box lies away
// from the origin and half the cases sit on or next to a power of two, where the half
// diagonal computed in doubles rounds to the power of two below it.
void general(std::uint64_t seed, long count)
{
    Rng rng(seed ^ 0x70C);
    for (long i = 0; i < count; ++i) {
        const int j = rng.range(-40, 40);
        const double unit = std::ldexp(1.0, j);
        std::uint64_t w = 0, g = 0;
        if (rng.coin()) {
            w = static_cast<std::uint64_t>(rng.range(0, 1 << 30));
            g = static_cast<std::uint64_t>(rng.range(0, 1 << 30));
        } else {
            // One extent a power of two (or one less), the other small: the half diagonal is a
            // power of two, or above it by less than a double can tell.
            w = (std::uint64_t(1) << rng.range(1, 30)) - (rng.coin(0.25) ? 1u : 0u);
            g = static_cast<std::uint64_t>(rng.coin(0.3) ? 0 : rng.range(0, 64));
        }
        if (rng.coin())
            std::swap(w, g);
        if (w == 0 && g == 0)
            continue;
        const std::int64_t x0 = rng.range(-(1 << 20), 1 << 20), y0 = rng.range(-(1 << 20), 1 << 20);
        // Whole numbers below 2^32 times a power of two: every coordinate is exact.
        const Box b = box(unit * static_cast<double>(x0), unit * static_cast<double>(y0),
                          unit * static_cast<double>(x0 + static_cast<std::int64_t>(w)),
                          unit * static_cast<double>(y0 + static_cast<std::int64_t>(g)));
        const double eps = tolerance(b);
        int e = 0;
        const double mantissa = std::frexp(eps, &e);            // eps = 2^(e - 1)
        GUARANTEE("T0.1 eps power of two", std::fabs(mantissa - 0.5), 0.0);
        // Where the grid term does not decide, eps is M 2^-32 and gives M = 2^q units.
        const int grid = gridExponent(b);
        const int q = (e - 1) + 32 - j;
        const std::uint64_t n = w * w + g * g;
        if (grid < e - 1) {
            // n <= 2^(2q + 2)
            const bool covers = 2 * q + 2 >= 64 || (2 * q + 2 >= 0 && n <= (std::uint64_t(1) << (2 * q + 2)));
            // n > 2^(2q)
            const bool smallest = 2 * q < 0 || (2 * q < 64 && n > (std::uint64_t(1) << (2 * q)));
            GUARANTEE("T0.6 boxes whose M is below the half diagonal", covers ? 0.0 : 1.0, 0.0);
            GUARANTEE("T0.6 boxes whose M is not the smallest power of two", smallest ? 0.0 : 1.0, 0.0);
        } else {
            ++g_gridDecides;
        }
        // Everywhere: the rule with M decided in integers, the smallest p with
        // n <= 2^(2p + 2) (n is at most 2^61), so that 2^(2p) < n.
        int p = -1;
        while (n > (std::uint64_t(1) << (2 * p + 2)))
            ++p;
        const int wantEps = maxOf(p + j - 32, grid, -1018);
        const int wantFloor = maxOf(p + j - 36, grid, -1022);
        GUARANTEE("T0.6 boxes whose eps is not the rule with the exact M",
                  eps == std::ldexp(1.0, wantEps) ? 0.0 : 1.0, 0.0);
        GUARANTEE("T0.6 boxes whose floor is not the rule with the exact M",
                  minTolerance(b) == std::ldexp(1.0, wantFloor) ? 0.0 : 1.0, 0.0);
        if (grid < p + j - 36)
            GUARANTEE("T0.5 floor = eps / 16", std::fabs(minTolerance(b) - eps / 16.0), 0.0);
    }
}

// T0.8. A box of half diagonal s moved to 2^m s: eps and floor follow the rule exactly and the
// grid term takes over where options.h says. Then the boxes of the report: drawings of 1 to
// 4096 moved 2^20 to 2^40 times their size, where the spacing of the doubles was above eps.
void far()
{
    for (int k = -60; k <= 60; k += 15) {
        const double s = std::ldexp(1.0, k);
        for (int m = 0; m <= 50; ++m) {          // off + s and off - s exact
            const double off = std::ldexp(s, m);
            const Box b = box(off - s, off, off + s, off);
            const int ix = std::ilogb(off + s);
            GUARANTEE("T0.8 far boxes whose eps is not the rule",
                      tolerance(b) == std::ldexp(1.0, std::max(k - 32, ix - 47)) ? 0.0 : 1.0, 0.0);
            GUARANTEE("T0.8 far boxes whose floor is not the rule",
                      minTolerance(b) == std::ldexp(1.0, std::max(k - 36, ix - 47)) ? 0.0 : 1.0, 0.0);
            // X = off + s lies in [2^(m + k), 2^(m + k + 1)) for m >= 1.
            if (m <= 15)
                CHECK(tolerance(b) == std::ldexp(s, -32));
            if (m >= 16)
                CHECK(tolerance(b) == std::ldexp(1.0, ix - 47) && tolerance(b) > std::ldexp(s, -32));
            if (m <= 11)
                CHECK(minTolerance(b) == std::ldexp(s, -36));
            if (m >= 15)
                CHECK(minTolerance(b) == tolerance(b));
            const Box scaled = box(std::ldexp(b.xmin, 7), std::ldexp(b.ymin, 7), std::ldexp(b.xmax, 7),
                                   std::ldexp(b.ymax, 7));
            GUARANTEE("T0.3 power-of-two scaling, far boxes",
                      std::fabs(tolerance(scaled) - std::ldexp(tolerance(b), 7))
                          + std::fabs(minTolerance(scaled) - std::ldexp(minTolerance(b), 7)), 0.0);
        }
    }
    for (int size = 1; size <= 4096; size *= 4) {
        for (int m = 20; m <= 40; m += 4) {
            const double off = std::ldexp(static_cast<double>(size), m);
            const Box b = box(off, -off, off + size, -off + size);
            const double x = std::fmax(std::fabs(b.xmax), std::fabs(b.ymin));
            const double ulp = std::nextafter(x, HUGE_VAL) - x;      // the spacing at X
            // What the proof of the far-frame bound needs, not the rule restated: a point placed with two
            // roundings per coordinate is off by up to sqrt(2) ulp(X), and that must be within
            // eps / 16, for eps and for the floor. With the spacing taken from
            // nextafter, independent of the library. (32 ulp(X) / eps <= 1, checked here before,
            // holds by the definition of eps and could not fail; a rule of 16 ulp(X) fails this.)
            const double twoRoundings = std::sqrt(2.0) * ulp;
            GUARANTEE("T0.8 two roundings at X, sqrt(2) ulp(X), over eps / 16", twoRoundings / (tolerance(b) / 16.0), 1.0);
            GUARANTEE("T0.8 two roundings at X, sqrt(2) ulp(X), over floor / 16",
                      twoRoundings / (minTolerance(b) / 16.0), 1.0);
        }
    }
}

double exponentOf(double powerOfTwo)
{
    int e = 0;
    if (std::frexp(powerOfTwo, &e) != 0.5)
        return std::numeric_limits<double>::quiet_NaN();
    return static_cast<double>(e - 1);
}

// T0.6 and T0.7 on fixed boxes: next to a power of two with coordinates of very different
// size, and at both ends of the range of doubles.
void edges()
{
    const double tiny = std::numeric_limits<double>::denorm_min();
    const double huge = std::numeric_limits<double>::max();
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    // The box in which the defect was reported: the half diagonal is 1024.00000000000011.
    CHECK(tolerance(box(510.94038692875597, -95.945535395148681, 2558.9403869287562, -95.945535395148681))
          == std::ldexp(2048.0, -32));
    // Half diagonal 1 exactly, and 1 plus or minus an amount no sum of doubles can hold.
    CHECK(tolerance(box(-1.0, 0.0, 1.0, 0.0)) == std::ldexp(1.0, -32));
    CHECK(tolerance(box(-1.0, 0.0, 1.0, tiny)) == std::ldexp(2.0, -32));
    CHECK(tolerance(box(-1.0, -tiny, 1.0, 0.0)) == std::ldexp(2.0, -32));
    CHECK(tolerance(box(-1.0, 0.0, std::nextafter(1.0, 2.0), 0.0)) == std::ldexp(2.0, -32));
    CHECK(tolerance(box(-1.0, 0.0, std::nextafter(1.0, 0.0), 0.0)) == std::ldexp(1.0, -32));
    CHECK(tolerance(box(-tiny, 0.0, 2.0, 0.0)) == std::ldexp(2.0, -32));
    CHECK(tolerance(box(0.0, 0.0, 2.0, 0.0)) == std::ldexp(1.0, -32));
    CHECK(tolerance(box(tiny, 0.0, 2.0, 0.0)) == std::ldexp(1.0, -32));
    // A box far from the origin with half diagonal 4 s exactly, then one corner moved by one
    // unit in the last place either way.
    for (int k = -60; k <= 60; k += 7) {
        const double s = std::ldexp(1.0, k);
        const double ox = 1000.0 * s, oy = -3000.0 * s;
        CHECK(tolerance(box(ox, oy, ox, oy + 8.0 * s)) == std::ldexp(4.0 * s, -32));
        CHECK(tolerance(box(ox, oy, ox, std::nextafter(oy + 8.0 * s, inf))) == std::ldexp(8.0 * s, -32));
        CHECK(tolerance(box(ox, oy, ox, std::nextafter(oy + 8.0 * s, -inf))) == std::ldexp(4.0 * s, -32));
        CHECK(tolerance(box(ox, oy, std::nextafter(ox, inf), oy + 8.0 * s)) == std::ldexp(8.0 * s, -32));
    }

    // T0.7. The ends of the range: the half diagonal itself may be no double.
    const Box ends[] = {
        box(-1e308, -1e308, 1e308, 1e308),      // half diagonal 1.41e308: M = 2^1024
        box(-huge, 0.0, huge, 0.0),             // just under 2^1024
        box(-huge, -huge, huge, huge),          // 2.54e308, above the largest double: 2^1025
        box(0.0, 0.0, huge, huge),
        box(0.0, 0.0, tiny, 0.0),               // half diagonal 2^-1075
        box(0.0, 0.0, tiny, tiny),
        box(-tiny, -tiny, tiny, tiny),
        box(0.0, 0.0, DBL_MIN, 0.0),
    };
    const double wantExponent[] = {1024 - 32, 1024 - 32, 1025 - 32, 1024 - 32,
                                   -1018,     -1018,     -1018,     -1018};
    for (int i = 0; i < 8; ++i) {
        const double eps = tolerance(ends[i]), least = minTolerance(ends[i]);
        GUARANTEE("T0.7 boxes whose tolerance is not finite and positive",
                  std::isfinite(eps) && eps > 0.0 && std::isfinite(least) && least > 0.0 ? 0.0 : 1.0,
                  0.0);
        CHECK(exponentOf(eps) == wantExponent[i]);
        CHECK(least == eps / 16.0 && exponentOf(least) == wantExponent[i] - 4.0);
    }
    CHECK(tolerance(box(huge, huge, huge, huge)) == 0.0);       // one point: no extent
    // The smallest tolerance returned is 2^-1018, so that the floor 2^-1022 is still a
    // normal double. It is reached by a half diagonal of 2^-986 and applies below that.
    CHECK(tolerance(box(0.0, 0.0, std::ldexp(1.0, -984), 0.0)) == std::ldexp(1.0, -1017));
    CHECK(tolerance(box(0.0, 0.0, std::ldexp(1.0, -985), 0.0)) == std::ldexp(1.0, -1018));
    CHECK(tolerance(box(0.0, 0.0, std::ldexp(1.0, -986), 0.0)) == std::ldexp(1.0, -1018));
    CHECK(minTolerance(box(0.0, 0.0, std::ldexp(1.0, -986), 0.0)) == DBL_MIN);
    // A box that is not finite has no tolerance.
    CHECK(tolerance(box(0.0, 0.0, inf, 1.0)) == 0.0 && tolerance(box(-inf, 0.0, 0.0, 1.0)) == 0.0);
    CHECK(tolerance(box(0.0, 0.0, 1.0, nan)) == 0.0 && minTolerance(box(nan, 0.0, 1.0, 1.0)) == 0.0);

    // Every power of two and its two neighbours as the width of a box from 0: the whole
    // range, through the switch between the two ways the decision is made.
    for (int k = -1073; k <= 1023; ++k) {
        const double p = std::ldexp(1.0, k);                    // half diagonal 2^(k - 1)
        const double want = k - 1 - 32 > -1018 ? k - 1 - 32 : -1018;
        const double above = k - 32 > -1018 ? k - 32 : -1018;
        GUARANTEE("T0.6 widths 2^k and neighbours with the wrong M",
                  (exponentOf(tolerance(box(0.0, 0.0, p, 0.0))) == want ? 0.0 : 1.0)
                      + (exponentOf(tolerance(box(0.0, 0.0, 0.0, std::nextafter(p, 0.0)))) == want ? 0.0 : 1.0)
                      + (exponentOf(tolerance(box(0.0, 0.0, std::nextafter(p, inf), 0.0))) == above ? 0.0 : 1.0),
                  0.0);
    }
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261129, 100000);
    table();
    random(args.seed, args.count);
    general(args.seed, args.count);
    edges();
    far();
    std::printf("T0.4: %ld moved boxes with X < 2^16 M; T0.6: %ld boxes decided by the grid term\n",
                g_nearOrigin, g_gridDecides);
    CHECK(g_nearOrigin > 0 && g_gridDecides > 0);
    return camclip::test::finish();
}
