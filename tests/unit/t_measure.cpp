// CamClip v1. SPDX-License-Identifier: MIT
//
// Module measure: area, length and bounds of a path against closed forms and
// against the Real oracle (guarantee G11), the shape tests and
// the positions by arc length.
//
//   G11 area     relative 1e-13 on circles, sectors, segments, rounded rectangles, lenses
//                (closed forms) and on random loops at 8 orientations, 21 scales and far
//                from the origin (oracle)
//   G11 area, thin   shapes whose arc terms cancel (crescents): 1e-13 of the sum of the
//                sizes of the terms. No evaluation in doubles can promise 1e-13 of a result
//                that is the small difference of two transcendental terms);
//                the polygon part is summed without rounding and needs no such note.
//   G11 area, below the doubles: |area - A| <= 1e-13 (|A| + S) + 2^-1075 (options.h); thin
//                loops whose area is subnormal or under 2^-1075 are D8 of t_domain
//   G11 length   relative 1e-13
//   G11 bounds   exact to rounding: each side within 8 units in the last place of the
//                largest coordinate of the box, against a search in Real. An extreme
//                is centre + r, or chord middle + reach for a flat arc; counting half a unit
//                for each rounding on the way (the chord, the bulge terms, the centre, the
//                radius, the sum) gives at most 6.25 units, and 8 is the bound stated
//   M1.x  isCircle, isConvex; M1.4 to M1.6 convex as a whole: hidden reflex corners and folds
//         refused, turned rounded rectangles accepted, what is accepted within eps of its hull
//   M2.x  pointAt, splitAt, rotateStart, longestSegment; M2.10 the pieces of an arc near a
//         full turn stay on its circle, to the conditioning of a circle through two stored
//         points a small chord apart

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "camclip/measure.h"
#include "camclip/options.h"
#include "camclip/types.h"
#include "check.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const Real kPiL = realPi();
const double kPi = 3.14159265358979323846;
const double kInf = std::numeric_limits<double>::infinity();

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

double ulp(double x)
{
    x = fabs(x);
    return std::nextafter(x, kInf) - x;
}

double hyp(Point a, Point b)
{
    return hypot(a.x - b.x, a.y - b.y);
}

bool samePoint(Point a, Point b)
{
    return a.x == b.x && a.y == b.y;
}

double rel(double got, Real want)
{
    return static_cast<double>(fabs(got - want) / fabs(want));
}

void refPointChord(Point a, Point b, double bulge, Real t, Real& x, Real& y)
{
    const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
    if (bulge == 0.0) {
        x = a.x + t * dx;
        y = a.y + t * dy;
        return;
    }
    const Real phi2 = 2.0L * atan(static_cast<Real>(bulge));
    const Real ratio = sin(t * phi2) / sin(phi2);
    const Real ang = -(1.0L - t) * phi2;
    const Real cs = cos(ang), sn = sin(ang);
    x = a.x + ratio * (dx * cs - dy * sn);
    y = a.y + ratio * (dx * sn + dy * cs);
}

Real searchMax(Point a, Point b, double bulge, Real t0, Real t1, Real ex, Real ey)
{
    auto f = [&](Real t) {
        Real x = 0, y = 0;
        refPointChord(a, b, bulge, t, x, y);
        return ex * x + ey * y;
    };
    Real best = fmax(f(t0), f(t1));
    Real lo = t0, hi = t1;
    for (int i = 0; i < 72; ++i) {
        const Real m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
        const Real f1 = f(m1), f2 = f(m2);
        best = fmax(best, fmax(f1, f2));
        if (f1 < f2)
            lo = m1;
        else
            hi = m2;
    }
    return best;
}

// The box of a path by a search along every arc (each has at most one inner extreme per
// direction once it is at most half a turn).
void checkBounds(const Path& path, const char* id)
{
    const Box box = bounds(path);
    const Real ex[4] = {1, -1, 0, 0}, ey[4] = {0, 0, 1, -1};
    Real want[4];
    bool first = true;
    for (std::size_t k = 0; k < path.segmentCount(); ++k) {
        const Point a = path.start(k), b = path.end(k);
        const double bulge = path.v[k].bulge;
        for (int d = 0; d < 4; ++d) {
            Real m = fmax(ex[d] * a.x + ey[d] * a.y, ex[d] * b.x + ey[d] * b.y);
            if (bulge != 0.0 && !samePoint(a, b)) {
                if (fabs(bulge) > 1.0)
                    m = fmax(searchMax(a, b, bulge, 0, 0.5L, ex[d], ey[d]),
                                  searchMax(a, b, bulge, 0.5L, 1, ex[d], ey[d]));
                else
                    m = searchMax(a, b, bulge, 0, 1, ex[d], ey[d]);
            }
            want[d] = first ? m : fmax(want[d], m);
        }
        first = false;
    }
    if (first)
        return;
    const double got[4] = {box.xmax, -box.xmin, box.ymax, -box.ymin};
    double scale = 0.0;
    for (double x : got)
        scale = fmax(scale, fabs(x));
    for (int d = 0; d < 4; ++d)
        GUARANTEE(id, static_cast<double>(fabs(got[d] - want[d])) / ulp(scale), 8.0);
}

void checkAgainstOracle(const Path& path)
{
    const Real a = refAreaR(path);
    GUARANTEE("G11 area, random loops against the oracle, relative", rel(area(path), a), 1e-13);
    GUARANTEE("G11 length, random loops against the oracle, relative", rel(length(path), refLengthR(path)),
              1e-13);
    checkBounds(path, "G11 bounds, random loops against a search [ulp]");
}

// ------------------------------------------------------------------------ closed forms

void circles(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double r = ldexp(rng.uniform(0.5, 1.0), rng.range(-10, 10));
        const Point c = pt(rng.uniform(-3, 3) * r, rng.uniform(-3, 3) * r);
        Path p = i % 2 ? circle(c, r) : orient8(genCircle(c, r), rng.range(0, 7));
        if (rng.coin())
            p = reversed(p);
        const double sign = p.v[0].bulge > 0.0 ? 1.0 : -1.0;
        // The circle that is stored: half the distance of its two vertices.
        const Real rr = 0.5L * hypot(static_cast<Real>(p.v[1].p.x) - p.v[0].p.x,
                                           static_cast<Real>(p.v[1].p.y) - p.v[0].p.y);
        const Real cx = 0.5L * (static_cast<Real>(p.v[0].p.x) + p.v[1].p.x);
        const Real cy = 0.5L * (static_cast<Real>(p.v[0].p.y) + p.v[1].p.y);
        GUARANTEE("G11 area, circle pi r^2, relative", rel(area(p), sign * kPiL * rr * rr), 1e-13);
        GUARANTEE("G11 length, circle 2 pi r, relative", rel(length(p), 2 * kPiL * rr), 1e-13);
        const Box b = bounds(p);
        const double unit = ulp(4.0 * r);
        GUARANTEE("G11 bounds, circle centre +- r [ulp]",
                  static_cast<double>(fmax(fmax(fabs(b.xmin - (cx - rr)), fabs(b.xmax - (cx + rr))),
                                                fmax(fabs(b.ymin - (cy - rr)), fabs(b.ymax - (cy + rr))))) /
                      unit,
                  8.0);
        CHECK(isCounterClockwise(p) == (sign > 0.0));
        Point centre;
        double radius = 0.0;
        CHECK(isCircle(p, &centre, &radius));
        CHECK_NEAR(radius, static_cast<double>(rr), 2.0 * ulp(r));
        CHECK_NEAR(centre.x, static_cast<double>(cx), unit);
        CHECK_NEAR(centre.y, static_cast<double>(cy), unit);
        CHECK(isConvex(p));
    }
}

// A sector: two radii and the arc between them. Area r^2 theta / 2, length 2 r + r theta.
void sectors(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double r = std::exp(rng.uniform(-3.0, 5.0));
        const double a0 = rng.uniform(0.0, 2.0 * kPi);
        const double theta = rng.uniform(0.02, 2.0 * kPi - 0.02);
        const Point a = pt(r * cos(a0), r * sin(a0));
        const Point b = pt(r * cos(a0 + theta), r * sin(a0 + theta));
        Path p;
        p.moveTo(pt(0, 0)).lineTo(a).arcTo(b, pt(0, 0), false).close();
        CHECK(p.v.size() == 3);
        // The sector that is stored has the radius and the angle of its stored corners.
        const Real ra = hypot(static_cast<Real>(a.x), static_cast<Real>(a.y));
        const Real rb = hypot(static_cast<Real>(b.x), static_cast<Real>(b.y));
        const Real rm = 0.5L * (ra + rb);
        Real th = atan2(static_cast<Real>(b.y), static_cast<Real>(b.x)) -
                  atan2(static_cast<Real>(a.y), static_cast<Real>(a.x));
        while (th <= 0)
            th += 2 * kPiL;
        while (th > 2 * kPiL)
            th -= 2 * kPiL;
        GUARANTEE("G11 area, sector r^2 theta / 2, relative", rel(area(p), rm * rm * th / 2), 1e-13);
        GUARANTEE("G11 length, sector 2 r + r theta, relative", rel(length(p), ra + rb + rm * th), 1e-13);
        checkBounds(p, "G11 bounds, sector against a search [ulp]");
        CHECK(isConvex(p) == (theta <= kPi));
        CHECK(!isCircle(p));

        // A segment of a disc: the part beyond a chord. Area r^2 (alpha - sin alpha cos alpha).
        const double cut = rng.uniform(-0.95, 0.95) * r;
        const Point c = pt(rng.uniform(-2, 2) * r, rng.uniform(-2, 2) * r);
        const Path dee = genDShape(c, r, cut);
        const Real hh = 0.5L * (static_cast<Real>(dee.v[0].p.y) - dee.v[1].p.y);        // half the chord
        // The stored arc: its bulge and its chord define it.
        const Real bl = dee.v[1].bulge;
        const Real rs = hh * (1 + bl * bl) / (2 * bl);
        const Real alpha = 2 * atan(bl);                 // half the sweep
        GUARANTEE("G11 area, disc segment r^2 (a - sin a cos a), relative",
                  rel(area(dee), rs * rs * (alpha - sin(alpha) * cos(alpha))), 1e-13);
        GUARANTEE("G11 length, disc segment, relative", rel(length(dee), 2 * hh + 2 * rs * alpha), 1e-13);
        checkBounds(dee, "G11 bounds, disc segment against a search [ulp]");
        CHECK(isConvex(dee));
    }
}

void roundedRects(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double hx = rng.uniform(0.5, 20.0), hy = rng.uniform(0.5, 20.0);
        const int kind = rng.range(0, 5);
        double r = rng.uniform(0.05, 1.0) * fmin(hx, hy);
        if (kind == 0)
            r = fmin(hx, hy);                                // a stadium
        // About the origin and with whole binary fractions the stored shape is the nominal
        // one; the closed form then holds for it exactly.
        const double q = 1.0 / 1024.0;
        const double X = round(hx / q) * q, Y = round(hy / q) * q;
        const double R = kind == 0 ? fmin(X, Y) : fmin(round(r / q) * q + q, fmin(X, Y));
        const int e = rng.range(-10, 10);
        const int k8 = rng.range(0, 7);
        const Path p = scalePow2(orient8(genRoundedRect(pt(0, 0), X, Y, R), k8), e);
        const Real s = ldexp(1.0L, e);
        const Real areaWant = (4.0L * X * Y - (4.0L - kPiL) * R * R) * s * s * (k8 >= 4 ? -1 : 1);
        const Real lengthWant = (4.0L * (X + Y) - 8.0L * R + 2.0L * kPiL * R) * s;
        GUARANTEE("G11 area, rounded rectangle, relative", rel(area(p), areaWant), 1e-13);
        GUARANTEE("G11 length, rounded rectangle, relative", rel(length(p), lengthWant), 1e-13);
        const Box b = bounds(p);
        const double bx = ldexp((k8 & 1) ? Y : X, e), by = ldexp((k8 & 1) ? X : Y, e);
        GUARANTEE("G11 bounds, rounded rectangle [ulp]",
                  fmax(fmax(fabs(b.xmin + bx), fabs(b.xmax - bx)),
                            fmax(fabs(b.ymin + by), fabs(b.ymax - by))) /
                      ulp(fmax(bx, by)),
                  8.0);
        CHECK(isConvex(p));
        CHECK(isCircle(p) == (X == Y && R == X));
        // Anywhere: against the oracle.
        checkAgainstOracle(shifted(p, rng.uniform(-1e3, 1e3) * static_cast<double>(s),
                                   rng.uniform(-1e3, 1e3) * static_cast<double>(s)));
        // A slot is the rounded rectangle whose corner radius is half its width.
        const Path slot = genSlot(pt(0, 0), 2.0 * X, 2.0 * R);
        GUARANTEE("G11 area, slot, relative", rel(area(slot), 4.0L * X * R + kPiL * R * R), 1e-13);
        GUARANTEE("G11 length, slot, relative", rel(length(slot), 4.0L * X + 2.0L * kPiL * R), 1e-13);
    }
}

// The lens common to two circles of radius r whose centres are d apart:
// area 2 r^2 acos(d / 2r) - (d / 2) sqrt(4 r^2 - d^2), boundary 4 r acos(d / 2r),
// width 2 r - d, height sqrt(4 r^2 - d^2).
void lenses(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double r = ldexp(rng.uniform(0.5, 1.0), rng.range(-6, 6));
        const double d = r * (i % 3 == 0 ? std::exp(rng.uniform(std::log(1e-6), std::log(1.9)))
                                         : rng.uniform(0.01, 1.9));
        const Point c = pt(rng.uniform(-2, 2) * r, rng.uniform(-2, 2) * r);
        const Path lens = genLens(c, r, d);
        // The stored lens: two equal arcs over the stored chord with the stored bulge.
        const Real hh = 0.5L * (static_cast<Real>(lens.v[1].p.y) - lens.v[0].p.y);      // half the chord
        const Real bl = lens.v[0].bulge;
        const Real rs = hh * (1 + bl * bl) / (2 * bl);        // radius of the stored arcs
        const Real half = 2 * atan(bl);                  // half the sweep of one arc
        const Real ds = 2 * rs * cos(half);              // distance of their centres
        // acos(d / 2r) is that half sweep.
        const Real areaWant = 2 * rs * rs * half - (ds / 2) * 2 * hh;
        const Real lengthWant = 4 * rs * half;
        if (d < 0.05 * r) {
            // Nearly a full circle: the two terms of the closed form do not cancel.
            GUARANTEE("G11 area, lens of near circles, relative", rel(area(lens), areaWant), 1e-13);
        } else {
            GUARANTEE("G11 area, lens 2 r^2 acos(d / 2r) - (d / 2) sqrt(4 r^2 - d^2), relative",
                      rel(area(lens), areaWant), 1e-13);
        }
        GUARANTEE("G11 length, lens 4 r acos(d / 2r), relative", rel(length(lens), lengthWant), 1e-13);
        // The nominal lens, where rounding of the stored corners is small against it.
        if (d > 0.01 * r && d < 1.5 * r) {
            const Real rn = r, dn = d;
            const Real nominal = 2 * rn * rn * acos(dn / (2 * rn)) - (dn / 2) * sqrt(4 * rn * rn - dn * dn);
            GUARANTEE("G11 area, lens against its nominal size, relative", rel(area(lens), nominal), 1e-13);
        }
        GUARANTEE("G11 area, lens against the oracle, relative", rel(area(lens), refAreaR(lens)), 1e-13);
        const Box b = bounds(lens);
        const Real width = 2 * (rs - ds / 2);
        CHECK_NEAR(b.ymax - b.ymin, static_cast<double>(2 * hh), 0.0);
        GUARANTEE("G11 bounds, lens width 2 r - d [ulp]",
                  static_cast<double>(fabs((static_cast<Real>(b.xmax) - b.xmin) - width)) / ulp(4.0 * r), 8.0);
        checkBounds(lens, "G11 bounds, lens against a search [ulp]");
        CHECK(isConvex(lens) && !isCircle(lens));
    }
}

// --------------------------------------------------------------- random loops, G11

void randomLoops(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point centre = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        const Paths loops = randomLoopWithHoles(rng, rng.range(3, 40), centre, 5.0, 30.0, 0.6, 3);
        const int k8 = rng.range(0, 7);
        const int e = rng.range(-10, 10);
        for (const Path& loop : loops) {
            const Path p = scalePow2(orient8(loop, k8), e);
            checkAgainstOracle(p);
            // A power of two scales the measures exactly (G14).
            CHECK(area(p) == ldexp(area(orient8(loop, k8)), 2 * e));
            CHECK(length(p) == ldexp(length(orient8(loop, k8)), e));
            // Far from the origin the loop keeps its digits.
            const double far = ldexp(rng.coin() ? 1e3 : 1e6, e) * 30.0;
            const Path moved = shifted(p, far * rng.uniform(0.5, 1.0), -far * rng.uniform(0.5, 1.0));
            GUARANTEE("G11 area, far from the origin against the oracle, relative",
                      rel(area(moved), refAreaR(moved)), 1e-13);
            GUARANTEE("G11 length, far from the origin against the oracle, relative",
                      rel(length(moved), refLengthR(moved)), 1e-13);
            checkBounds(moved, "G11 bounds, far from the origin against a search [ulp]");
            CHECK(isCounterClockwise(p) == (refAreaR(p) > 0));
            const Path ccw = orientedCounterClockwise(p);
            CHECK(area(ccw) > 0.0 && ccw.v.size() == p.v.size());
        }
        const Box all = bounds(loops);
        const Box outer = bounds(loops[0]);
        CHECK(all.xmin == outer.xmin && all.xmax == outer.xmax && all.ymin == outer.ymin &&
              all.ymax == outer.ymax);
        // Loops that cross themselves and arcs over half a turn (input before normalising).
        const Path wild = randomCrossingLoop(rng, rng.range(2, 12), Box{-9, -9, 9, 9}, 0.7, 6.0);
        const Real wa = refAreaR(wild);
        Real terms = 0;
        for (std::size_t k = 0; k < wild.v.size(); ++k) {
            Path dee;
            dee.closed = true;
            dee.v.resize(2);
            dee.v[0] = wild.v[k];
            dee.v[1].p = wild.end(k);
            terms += fabs(refAreaR(dee));
        }
        if (terms + fabs(wa) > 0)
            GUARANTEE("G11 area, crossing loops, relative to the sum of the sizes of its terms",
                      static_cast<double>(fabs(area(wild) - wa) / (terms + fabs(wa))), 1e-13);
        else
            CHECK(area(wild) == 0.0);
        GUARANTEE("G11 length, crossing loops, relative", rel(length(wild), refLengthR(wild)), 1e-13);
        checkBounds(wild, "G11 bounds, arcs of any sweep against a search [ulp]");
    }
    CHECK(bounds(Path()).empty() && bounds(Paths()).empty());
    Path one;
    one.moveTo(pt(3, 4));
    CHECK(!bounds(one).empty() && bounds(one).xmin == 3 && bounds(one).ymax == 4);
    CHECK(area(one) == 0.0 && length(one) == 0.0 && area(Path()) == 0.0 && length(Path()) == 0.0);
}

// Crescents: two arcs over one chord that bulge the same way. Their area is the difference
// of two arc terms and can be as small as one likes against either.
void crescents(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const Point b = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const double b1 = std::exp(rng.uniform(std::log(1e-6), 0.0));
        const double b2 = b1 * (1.0 - std::exp(rng.uniform(std::log(1e-9), std::log(0.5))));
        Path p;
        p.closed = true;
        p.v.resize(2);
        p.v[0].p = a;
        p.v[0].bulge = b1;
        p.v[1].p = b;
        p.v[1].bulge = -b2;
        Path d1 = p, d2 = p;
        d1.v[1].bulge = 0.0;
        d2.v[0].bulge = 0.0;
        const Real t1 = refAreaR(d1), t2 = refAreaR(d2);
        GUARANTEE("G11 area, thin crescents, relative to the sum of the sizes of its terms",
                  static_cast<double>(fabs(area(p) - (t1 + t2)) / (fabs(t1) + fabs(t2))), 1e-13);
        CHECK(area(p) > 0.0);
    }
    // The catalogue arc of 11.4: radius 1e4, sagitta 1e-3, closed by its chord.
    Path flat = genFlatArc(1e4, 1e-3);
    flat.closed = true;
    GUARANTEE("G11 area, arc of radius 1e4 and sagitta 1e-3 over its chord, relative",
              rel(area(flat), refAreaR(flat)), 1e-13);
    GUARANTEE("G11 length, arc of radius 1e4 and sagitta 1e-3 over its chord, relative",
              rel(length(flat), refLengthR(flat)), 1e-13);
    checkBounds(flat, "G11 bounds, random loops against a search [ulp]");
    // The polygon part has no such limit: a thin triangle far from the origin, exactly.
    // Corners (X, X), (X + 1, X + 1), (X + 2, X + 2 + 2^-30): twice its area is 2^-30.
    const double X = 1048576.0, tiny = ldexp(1.0, -30);
    Path thin;
    thin.moveTo(pt(X, X)).lineTo(pt(X + 1, X + 1)).lineTo(pt(X + 2, X + 2 + tiny)).close();
    CHECK(area(thin) == 0.5 * tiny);
    // A square of side 2^-20 at 2^30: its area is exact although the products are 2^60.
    const double O = 1073741824.0, sd = ldexp(1.0, -20);
    CHECK(area(rect(O, O, O + sd, O + sd)) == sd * sd);
}

// ------------------------------------------------------------------- isCircle, isConvex

void shapeTests(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double r = std::exp(rng.uniform(-2.0, 4.0));
        const Point c = pt(rng.uniform(-20, 20), rng.uniform(-20, 20));
        const Path base = genCircle(c, r);
        const double eps = tolerance(bounds(base));
        // A circle in pieces, started anywhere, either way round.
        Path pieces = splitArcs(base, rng.uniform(0.3, 3.0));
        pieces = rotateStart(pieces, static_cast<std::size_t>(rng.range(0, static_cast<int>(pieces.v.size()) - 1)),
                             rng.uniform(0.0, 1.0));
        if (rng.coin())
            pieces = reversed(pieces);
        Point centre;
        double radius = 0.0;
        CHECK(isCircle(pieces, &centre, &radius));
        GUARANTEE("M1.1 centre of a circle in pieces [eps]", hyp(centre, c) / eps, 1.0);
        GUARANTEE("M1.2 radius of a circle in pieces [eps]", fabs(radius - r) / eps, 1.0);
        CHECK(isConvex(pieces));
        GUARANTEE("G11 area, circle in pieces, relative", rel(fabs(area(pieces)), kPiL * r * r), 1e-13);

        // Four quarter arcs with one vertex moved off the circle: by a tenth of eps it is
        // still the circle, by a hundred eps it is not.
        Path quarters = rotateStart(splitArcs(base, kPi / 2), static_cast<std::size_t>(rng.range(0, 3)));
        if (rng.coin())
            quarters = reversed(quarters);
        CHECK(quarters.v.size() == 4 && isCircle(quarters));
        const std::size_t k = static_cast<std::size_t>(rng.range(0, 3));
        const double ang = atan2(quarters.v[k].p.y - c.y, quarters.v[k].p.x - c.x);
        Path near = quarters, off = quarters;
        near.v[k].p = pt(quarters.v[k].p.x + 0.1 * eps * cos(ang), quarters.v[k].p.y + 0.1 * eps * sin(ang));
        off.v[k].p = pt(quarters.v[k].p.x + 100.0 * eps * cos(ang), quarters.v[k].p.y + 100.0 * eps * sin(ang));
        CHECK(isCircle(near));
        CHECK(!isCircle(off));
        // One piece made a line, or bulging the other way: not a circle.
        Path line = quarters;
        line.v[k].bulge = 0.0;
        CHECK(!isCircle(line));
        Path flipped = quarters;
        flipped.v[k].bulge = -flipped.v[k].bulge;
        CHECK(!isCircle(flipped) && !isConvex(flipped));
        Path opened = pieces;
        opened.closed = false;
        CHECK(!isCircle(opened) && !isConvex(opened));
        // Twice around.
        Path twice = base;
        twice.v.push_back(base.v[0]);
        twice.v.push_back(base.v[1]);
        CHECK(!isCircle(twice) && !isConvex(twice));

        // Convex polygons: points on a circle in order, either way round, with some arcs
        // that bulge outwards.
        const int n = rng.range(6, 12);
        std::vector<double> angles;
        for (int j = 0; j < n; ++j)
            angles.push_back(2.0 * kPi * (j + rng.uniform(0.1, 0.9)) / n);
        Path convex;
        convex.closed = true;
        for (double a : angles) {
            Vertex vx;
            vx.p = pt(c.x + r * cos(a), c.y + r * sin(a));
            vx.bulge = rng.coin(0.3) ? rng.uniform(0.0, 0.01) : 0.0;     // far flatter than the corners
            convex.v.push_back(vx);
        }
        CHECK(isConvex(convex) && isConvex(reversed(convex)) && !isCircle(convex));
        // One arc bulging inwards, or one corner pushed in: not convex.
        Path dent = convex;
        dent.v[0].bulge = -0.05;
        CHECK(!isConvex(dent));
        Path pushed = convex;
        pushed.v[1].bulge = 0.0;
        pushed.v[0].bulge = 0.0;
        pushed.v[1].p = pt(c.x + 0.05 * (pushed.v[1].p.x - c.x), c.y + 0.05 * (pushed.v[1].p.y - c.y));
        CHECK(!isConvex(pushed));
        // A vertex added on a side leaves it convex; moved inwards by 100 eps it is a dent,
        // by a hundredth of eps it is within the tolerance.
        Path sided = polyline({pt(c.x - r, c.y - r), pt(c.x + r, c.y - r), pt(c.x + r, c.y + r), pt(c.x - r, c.y + r)},
                              true);
        const double tol = tolerance(bounds(sided));
        for (double dy : {0.0, 0.01 * tol, 100.0 * tol}) {
            Path q = sided;
            Vertex mid;
            mid.p = pt(c.x, c.y - r + dy);
            q.v.insert(q.v.begin() + 1, mid);
            CHECK(isConvex(q) == (dy < tol));
        }
        // Star loops are convex only by accident; a random one with 8 or more corners whose
        // radii differ is not.
        const Path star = randomStarLoop(rng, rng.range(10, 20), c, 0.3 * r, r, 0.3);
        CHECK(!isConvex(star) && !isCircle(star));
    }
    // Fixed shapes.
    CHECK(isConvex(rect(0, 0, 2, 1)) && isConvex(reversed(rect(0, 0, 2, 1))));
    CHECK(isConvex(genRegularPolygon(7, pt(1, 1), 3.0)));
    CHECK(isConvex(genSlot(pt(0, 0), 5.0, 2.0)));
    CHECK(!isConvex(genKinkedFillet(10.0, 4.0, 1.0, 0.0)));            // an L with a fillet
    // A pentagram turns twice.
    Path star;
    star.closed = true;
    for (int k = 0; k < 5; ++k) {
        Vertex vx;
        vx.p = pt(cos(2.0 * kPi * (2 * k) / 5), sin(2.0 * kPi * (2 * k) / 5));
        star.v.push_back(vx);
    }
    CHECK(!isConvex(star));
    // No area, one point, two points.
    CHECK(!isConvex(polyline({pt(0, 0), pt(1, 0)}, true)) && !isConvex(Path()));
    CHECK(!isCircle(Path()) && !isCircle(rect(0, 0, 1, 1)));
    // A fillet that is tangent to within rounding does not make a rounded rectangle concave.
    CHECK(isConvex(roundedRect(pt(123.456, -78.9), 10.0, 7.0, 1.3, 0.37)));
    // A thin triangle in no axis direction: exactly convex, its edges'
    // cross products all about +1.1e-11, while the rounded unit tangents at its sharp corner
    // give a sine of -2^-54 and a cosine of -1. It was not convex either way round.
    const Path thin = polyline({pt(0x1.3ecaf773b34eap+8, -0x1.07e143841e885p+7),
                                pt(-0x1.5f35a1bab520ep+9, 0x1.bf3cf88191e4ap+8),
                                pt(-0x1.72ca5d4ad207p+9, 0x1.d572e467b8fccp+8)},
                               true);
    CHECK(isCounterClockwise(thin) && isConvex(thin) && isConvex(reversed(thin)));
    // M1.3: every triangle with an area is convex, in every direction and thickness (the full
    // family over the domain is D9 of t_domain).
    {
        Rng tr(20261130);
        long tried = 0, bad = 0;
        for (int i = 0; i < 20000; ++i) {
            const double L = ldexp(tr.uniform(0.5, 1.0), tr.range(-60, 60));
            const double h = ldexp(L, -tr.range(0, 70)) * tr.uniform(0.5, 1.0);
            const double t = tr.uniform(0.0, 2.0 * kPi), c = cos(t), s = sin(t);
            const Point a = pt(tr.uniform(-1, 1) * L, tr.uniform(-1, 1) * L);
            const double f = tr.uniform(0.05, 0.95);
            const Path tri = polyline({a, pt(a.x + L * c, a.y + L * s), pt(a.x + f * L * c - h * s, a.y + f * L * s + h * c)},
                                      true);
            if (!isCounterClockwise(tri) && !isCounterClockwise(reversed(tri)))
                continue;                                // no area: exactly on one line
            ++tried;
            if (!isConvex(tri) || !isConvex(reversed(tri)))
                ++bad;
        }
        CHECK(tried > 10000);
        GUARANTEE("M1.3 rotated thin triangles with an area not convex", static_cast<double>(bad), 0.0);
    }
}

// ------------------------------------- M1.4 to M1.6: convex as a whole
//
// A test of the corners one at a time cannot bound how far a loop is from a convex one: a
// reflex corner cut into corners joined by sides under eps passes it, and a figure-8 whose one
// long thin fold is read the loop's way turns once in all. These loops are far from convex
// (by a tenth of their size and more) and every one hides its reflex corners so; isConvex
// must refuse them.
//
//   M1.4 the hidden reflex corners: an L, a C and a five-pointed star with their reflex
//        corners chamfered by 1e-12 of their size, figure-8s with a fold of up to a fifth of
//        their size read the loop's way and their other reflex corner chamfered (the case of
//        the report, and the fold laid along an edge of the hull), and a square with an arc of
//        three quarters of a turn on one side whose reflex ends are chamfered; as given and
//        turned to 4000 random directions, moved and scaled: not convex either way round
//   M1.5 rounded rectangles turned to any direction and moved far from the origin, corner
//        radii from 2^-60 of the size (arcs flatter than eps) to the stadium: convex
//   M1.6 what is accepted is convex within eps: random polygons near a convex one (edges
//        dented by points up to 1.5 eps inside, corners cut by sides under eps, folds back by
//        up to 3 eps, thin and turned): for every one isConvex accepts, every vertex and every
//        sixteenth of every edge is within eps of the boundary of the hull of the vertices
//        (hull from the exact sign of the area of three points, distances in Real; the
//        bound allows 2^-40 eps for the rounding of the distances isConvex forms), worst printed

Point toward(Point a, Point b, double h)
{
    const double l = hypot(b.x - a.x, b.y - a.y);
    return pt(a.x + h * (b.x - a.x) / l, a.y + h * (b.y - a.y) / l);
}

Path turnedBy(const Path& p, double t, Point o)
{
    Path q = p;
    const double c = cos(t), s = sin(t);
    for (Vertex& v : q.v)
        v.p = pt(o.x + v.p.x * c - v.p.y * s, o.y + v.p.x * s + v.p.y * c);
    return q;
}

// The loops of M1.4, about size 1 to 4: h the chamfer, f the fold.
std::vector<Path> hiddenReflexLoops(double h, double f)
{
    std::vector<Path> out;
    out.push_back(polyline({pt(0, 0), pt(2, 0), pt(2, 1), pt(1 + h, 1), pt(1, 1 + h), pt(1, 2), pt(0, 2)}, true));
    out.push_back(polyline({pt(0, 0), pt(3, 0), pt(3, 1), pt(1 + h, 1), pt(1, 1 + h), pt(1, 2 - h), pt(1 + h, 2),
                            pt(3, 2), pt(3, 3), pt(0, 3)},
                           true));
    {
        std::vector<Point> star;
        for (int i = 0; i < 5; ++i) {
            const double ao = kPi / 2 + i * 2 * kPi / 5, ai = ao + kPi / 5, an = ao + 2 * kPi / 5;
            const Point inner = pt(0.4 * cos(ai), 0.4 * sin(ai));
            star.push_back(pt(cos(ao), sin(ao)));
            star.push_back(toward(inner, star.back(), h));
            star.push_back(toward(inner, pt(cos(an), sin(an)), h));
        }
        out.push_back(polyline(star, true));
    }
    // The figure-8 A(0, 0) B(4, 3) C(4, 0) D(0, 2), clockwise (the larger lobe), turning
    // left at D and A. The case of the report: at D a fold of length f back along C -> D,
    // tilted 1e-12 so that it turns left, and A chamfered.
    {
        const Point D = pt(0, 2);
        const double ux = 4.0 / hypot(4.0, 2.0), uy = -2.0 / hypot(4.0, 2.0);
        const Point D2 = pt(D.x + f * (ux - 1e-12 * uy), D.y + f * (uy + 1e-12 * ux));
        out.push_back(polyline({pt(h * 0.894, -h * 0.447), pt(4, 3), pt(4, 0), D, D2, pt(0, 0)}, true));
    }
    // The same figure-8 with the fold at A, back up along D -> A (an edge of the hull), and D
    // chamfered.
    {
        const Point C = pt(4, 0), D = pt(0, 2), A = pt(0, 0);
        out.push_back(polyline({A, pt(1e-12 * f, f), pt(4, 3), C, toward(D, C, h), toward(D, A, h)}, true));
    }
    // A unit square whose top is an arc of three quarters of a turn bulging up: its ends meet
    // the sides at reflex corners of 45 degrees, each cut by a side of length h.
    {
        Path p = polyline({pt(0, 0), pt(1, 0), pt(1, 1 - h), pt(1 + h, 1), pt(-h, 1), pt(0, 1 - h)}, true);
        p.v[3].bulge = tan(3.0 * kPi / 8.0);
        out.push_back(p);
    }
    return out;
}

// The sign of the turn a -> b -> c, exactly (the sign of the exact area of the triangle).
int turnOf(Point a, Point b, Point c)
{
    const Path t = polyline({a, b, c}, true);
    return isCounterClockwise(t) ? 1 : isCounterClockwise(reversed(t)) ? -1 : 0;
}

// The corners of the hull of the points, counter-clockwise (gift wrapping on turnOf).
std::vector<Point> hullOf(const std::vector<Point>& pts)
{
    std::size_t first = 0;
    for (std::size_t i = 1; i < pts.size(); ++i)
        if (pts[i].x < pts[first].x || (pts[i].x == pts[first].x && pts[i].y < pts[first].y))
            first = i;
    std::vector<Point> h;
    Point cur = pts[first];
    for (std::size_t guard = 0; guard <= pts.size(); ++guard) {
        h.push_back(cur);
        Point next = cur;
        for (const Point& p : pts) {
            if (p.x == cur.x && p.y == cur.y)
                continue;
            if (next.x == cur.x && next.y == cur.y) {
                next = p;
                continue;
            }
            const int t = turnOf(cur, next, p);
            const Real dn = hypot(static_cast<Real>(next.x) - cur.x, static_cast<Real>(next.y) - cur.y);
            const Real dp = hypot(static_cast<Real>(p.x) - cur.x, static_cast<Real>(p.y) - cur.y);
            if (t < 0 || (t == 0 && dp > dn))
                next = p;
        }
        if (next.x == pts[first].x && next.y == pts[first].y)
            break;
        cur = next;
    }
    return h;
}

Real distToSegment(Real px, Real py, Point a, Point b)
{
    const Real ax = a.x, ay = a.y, dx = static_cast<Real>(b.x) - ax, dy = static_cast<Real>(b.y) - ay;
    const Real dd = dx * dx + dy * dy;
    Real t = dd > 0 ? ((px - ax) * dx + (py - ay) * dy) / dd : 0;
    t = t < 0 ? 0 : t > 1 ? 1 : t;
    return hypot(px - (ax + t * dx), py - (ay + t * dy));
}

void convexAsAWhole(Rng& rng)
{
    // M1.4
    long hidden = 0, hiddenBad = 0;
    for (int i = 0; i <= 4000; ++i) {
        const double f = i == 0 ? 0.05 : rng.uniform(0.01, 0.2);
        const std::vector<Path> loops = hiddenReflexLoops(1e-12, f);
        for (std::size_t j = 0; j < loops.size(); ++j) {
            Path p = loops[j];
            if (i > 0)
                p = scalePow2(turnedBy(p, rng.uniform(0.0, 2.0 * kPi), pt(rng.uniform(-50, 50), rng.uniform(-50, 50))),
                              rng.range(-30, 30));
            ++hidden;
            if (isConvex(p) || isConvex(reversed(p))) {
                if (++hiddenBad <= 5)
                    std::printf("M1.4 loop %zu with hidden reflex corners convex (turn %d)\n", j, i);
            }
        }
    }
    std::printf("M1.4: %ld loops with hidden reflex corners, %ld convex\n", hidden, hiddenBad);
    GUARANTEE("M1.4 loops far from convex with their reflex corners hidden, convex", static_cast<double>(hiddenBad),
              0.0);

    // M1.5
    long rounded = 0, roundedBad = 0;
    for (int i = 0; i < 4000; ++i) {
        const double X = rng.uniform(0.5, 20.0), Y = rng.uniform(0.5, 20.0), m = fmin(X, Y);
        const double R = i % 4 == 0 ? m : m * ldexp(rng.uniform(0.5, 1.0), -rng.range(0, 60));
        const Path p = scalePow2(turnedBy(genRoundedRect(pt(0, 0), X, Y, R), rng.uniform(0.0, 2.0 * kPi),
                                          pt(rng.uniform(-1e4, 1e4), rng.uniform(-1e4, 1e4))),
                                 rng.range(-40, 40));
        ++rounded;
        if (!isConvex(p) || !isConvex(reversed(p))) {
            if (++roundedBad <= 5)
                std::printf("M1.5 rounded rectangle not convex: %a %a %a\n", X, Y, R);
        }
    }
    std::printf("M1.5: %ld turned rounded rectangles, %ld not convex\n", rounded, roundedBad);
    GUARANTEE("M1.5 rounded rectangles in any direction, not convex", static_cast<double>(roundedBad), 0.0);

    // M1.6
    long tried = 0, accepted = 0, refused = 0;
    double worst = 0.0;
    for (int i = 0; i < 6000; ++i) {
        const int n = rng.range(5, 16);
        const double a = 1.0, b = ldexp(1.0, -rng.range(0, 20));
        const double t = rng.uniform(0.0, 2.0 * kPi), c = cos(t), s = sin(t);
        const Point o = pt(rng.uniform(-8, 8), rng.uniform(-8, 8));
        std::vector<Point> ring;
        for (int j = 0; j < n; ++j) {
            const double phi = 2.0 * kPi * (j + rng.uniform(0.1, 0.9)) / n;
            const double u = a * cos(phi), w = b * sin(phi);
            ring.push_back(pt(o.x + u * c - w * s, o.y + u * s + w * c));
        }
        const double eps = tolerance(bounds(polyline(ring, true)));
        std::vector<Point> loop;
        for (int j = 0; j < n; ++j) {
            const Point prev = ring[static_cast<std::size_t>((j + n - 1) % n)];
            const Point next = ring[static_cast<std::size_t>((j + 1) % n)];
            const Point v = ring[static_cast<std::size_t>(j)];
            if (rng.coin(0.15)) {                        // the corner cut by a side under eps
                const double h = eps * ldexp(1.0, -rng.range(0, 20));
                loop.push_back(toward(v, prev, h));
                loop.push_back(toward(v, next, h));
            } else {
                loop.push_back(v);
            }
            if (rng.coin(0.1)) {                         // forward and back along the next edge
                const double back = rng.uniform(0.0, 3.0) * eps;
                loop.push_back(toward(loop.back(), next, 2.0 * back));
                loop.push_back(toward(loop.back(), loop[loop.size() - 2], back));
            }
            if (rng.coin(0.15)) {                        // dents in the next edge, up to 1.5 eps deep
                const int dents = rng.range(1, 3);
                const double side = (next.x - v.x) * (o.y - v.y) - (next.y - v.y) * (o.x - v.x) > 0 ? 1.0 : -1.0;
                const double ex = next.x - v.x, ey = next.y - v.y, el = hypot(ex, ey);
                std::vector<double> at;
                for (int d = 0; d < dents; ++d)
                    at.push_back(rng.uniform(0.05, 0.95));
                std::sort(at.begin(), at.end());
                for (double f : at) {
                    const double depth = rng.uniform(0.0, 1.5) * eps;
                    loop.push_back(pt(v.x + f * ex - side * depth * ey / el, v.y + f * ey + side * depth * ex / el));
                }
            }
        }
        Path p = polyline(loop, true);
        if (rng.coin())
            p = reversed(p);
        if (!inDomain(p))
            continue;
        ++tried;
        if (!isConvex(p)) {
            ++refused;
            continue;
        }
        ++accepted;
        const std::vector<Point> h = hullOf(loop);
        const double e = tolerance(bounds(p));
        for (std::size_t j = 0; j < loop.size(); ++j) {
            const Point p0 = loop[j], p1 = loop[(j + 1) % loop.size()];
            for (int k = 0; k <= 16; ++k) {
                const Real px = p0.x + (static_cast<Real>(p1.x) - p0.x) * k / 16;
                const Real py = p0.y + (static_cast<Real>(p1.y) - p0.y) * k / 16;
                Real d = std::numeric_limits<Real>::infinity();
                for (std::size_t m = 0; m < h.size(); ++m)
                    d = std::min(d, distToSegment(px, py, h[m], h[(m + 1) % h.size()]));
                worst = std::max(worst, static_cast<double>(d / e));
            }
        }
    }
    std::printf("M1.6: %ld loops near a convex one, %ld accepted, %ld refused; accepted: worst distance from the "
                "hull boundary %.3g eps\n",
                tried, accepted, refused, worst);
    CHECK(accepted > 1000 && refused > 1000);
    GUARANTEE("M1.6 accepted loops: distance from the boundary of the hull [eps]", worst, 1.0 + 0x1p-40);
}

// --------------------------------------------------- pointAt, splitAt, rotateStart

void positions(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const bool closed = rng.coin();
        Path path = closed ? randomStarLoop(rng, rng.range(3, 14), pt(1, 2), 2.0, 9.0, 0.6)
                           : randomOpenPath(rng, rng.range(2, 12), Box{-9, -9, 9, 9}, 0.6, 3.0);
        for (std::size_t k = 0; k < path.v.size(); ++k) {
            path.v[k].tag.seg = static_cast<int>(k);
            path.v[k].tag.user = 7;
        }
        const std::size_t segs = path.segmentCount();
        const double total = length(path);
        const double unit = ulp(64.0 + total);

        // pointAt at a fraction of a chosen segment.
        const std::size_t seg = static_cast<std::size_t>(rng.range(0, static_cast<int>(segs) - 1));
        const double t = rng.uniform(0.0, 1.0);
        Real before = 0;
        for (std::size_t k = 0; k < seg; ++k) {
            Path one;
            one.v.resize(2);
            one.v[0] = path.v[k];
            one.v[1].p = path.end(k);
            before += refLengthR(one);
        }
        Path cut;
        cut.v.resize(2);
        cut.v[0] = path.v[seg];
        cut.v[1].p = path.end(seg);
        const Real segLen = refLengthR(cut);
        const double s = static_cast<double>(before + t * segLen);
        Point tangent;
        const Point p = pointAt(path, s, &tangent);
        Real x = 0, y = 0;
        refPointChord(path.start(seg), path.end(seg), path.v[seg].bulge, t, x, y);
        // The arc length is rounded to a double and so is the sum of the lengths before it.
        GUARANTEE("M2.1 pointAt [ulp]", static_cast<double>(hypot(p.x - x, p.y - y)) / unit, 16.0);
        CHECK_NEAR(hypot(tangent.x, tangent.y), 1.0, 1e-15);
        // The tangent is the direction of travel: a short step along it stays on the path.
        // (A step h along a curve of curvature k leaves the tangent by h^2 k / 2.)
        const double step = 1e-6;
        if (static_cast<double>(segLen) * (1.0 - t) > 4.0 * step) {
            const Point ahead = pointAt(path, s + step);
            const double bl = path.v[seg].bulge;
            const double curvature = bl == 0.0 ? 0.0 : 4.0 * fabs(bl) / (hyp(path.start(seg), path.end(seg)) * (1.0 + bl * bl));
            GUARANTEE("M2.2 tangent of pointAt",
                      hypot(ahead.x - p.x - step * tangent.x, ahead.y - p.y - step * tangent.y),
                      0.6 * step * step * curvature + 64.0 * unit);
        }
        // Ends and beyond.
        CHECK(samePoint(pointAt(path, 0.0), path.v[0].p) && samePoint(pointAt(path, -5.0), path.v[0].p));
        const Point last = closed ? path.v[0].p : path.v.back().p;
        CHECK(samePoint(pointAt(path, total * 2.0 + 1.0), last));

        // splitAt.
        const std::vector<Path> parts = splitAt(path, s);
        CHECK(parts.size() == 2 && !parts[0].closed && !parts[1].closed);
        if (closed) {
            CHECK(parts[0].empty());
            CHECK(samePoint(parts[1].v.front().p, parts[1].v.back().p));
            CHECK(parts[1].v.size() == path.v.size() + 2);
            GUARANTEE("M2.3 splitAt keeps the length, relative", fabs(length(parts[1]) - total) / total,
                      1e-14);
            GUARANTEE("M2.4 splitAt keeps the area, relative",
                      fabs(area(parts[1]) - area(path)) / fabs(area(path)), 1e-13);
        } else {
            CHECK(samePoint(parts[0].v.front().p, path.v.front().p) &&
                  samePoint(parts[1].v.back().p, path.v.back().p));
            CHECK(samePoint(parts[0].v.back().p, parts[1].v.front().p));
            CHECK(parts[0].v.size() + parts[1].v.size() == path.v.size() + 2);
            GUARANTEE("M2.3 splitAt keeps the length, relative",
                      fabs(length(parts[0]) + length(parts[1]) - total) / total, 1e-14);
            GUARANTEE("M2.5 splitAt cuts at the arc length",
                      fabs(length(parts[0]) - s) / total, 1e-14);
        }
        GUARANTEE("M2.6 splitAt cuts at pointAt [ulp]", hyp(parts[1].v.front().p, p) / unit, 4.0);
        // The two parts of the cut segment carry its tag; the others are copied whole.
        bool ok = true;
        for (const Path& part : parts)
            for (std::size_t k = 0; k < part.segmentCount(); ++k) {
                const int src = part.v[k].tag.seg;
                ok = ok && src >= 0 && static_cast<std::size_t>(src) < segs && part.v[k].tag.user == 7;
                if (ok && src != static_cast<int>(seg))
                    ok = samePoint(part.start(k), path.start(static_cast<std::size_t>(src))) &&
                         samePoint(part.end(k), path.end(static_cast<std::size_t>(src))) &&
                         part.v[k].bulge == path.v[static_cast<std::size_t>(src)].bulge;
            }
        CHECK(ok);
        // At a vertex nothing is computed.
        const std::vector<Path> atStart = splitAt(path, 0.0);
        if (closed) {
            CHECK(atStart[1].v.size() == path.v.size() + 1 && samePoint(atStart[1].v.back().p, path.v[0].p));
            bool same = true;
            for (std::size_t k = 0; k < path.v.size(); ++k)
                same = same && samePoint(atStart[1].v[k].p, path.v[k].p) && atStart[1].v[k].bulge == path.v[k].bulge;
            CHECK(same);
        } else {
            CHECK(atStart[0].v.size() == 1 && atStart[1].v.size() == path.v.size());
            const std::vector<Path> atEnd = splitAt(path, total + 1.0);
            CHECK(atEnd[0].v.size() == path.v.size() && atEnd[1].v.size() == 1);
        }

        // rotateStart.
        if (closed) {
            const Path turned = rotateStart(path, seg);
            bool same = turned.v.size() == path.v.size();
            for (std::size_t k = 0; same && k < path.v.size(); ++k) {
                const Vertex& from = path.v[(seg + k) % path.v.size()];
                same = samePoint(turned.v[k].p, from.p) && turned.v[k].bulge == from.bulge &&
                       turned.v[k].tag.seg == from.tag.seg;
            }
            CHECK(same);
            const Path moved = rotateStart(path, seg, t);
            CHECK(moved.closed && moved.v.size() == path.v.size() + 1);
            GUARANTEE("M2.7 rotateStart starts at the point asked [ulp]",
                      static_cast<double>(hypot(moved.v[0].p.x - x, moved.v[0].p.y - y)) / unit, 4.0);
            GUARANTEE("M2.8 rotateStart keeps the length, relative", fabs(length(moved) - total) / total,
                      1e-14);
            GUARANTEE("M2.9 rotateStart keeps the area, relative",
                      fabs(area(moved) - area(path)) / fabs(area(path)), 1e-13);
            CHECK(moved.v[0].tag.seg == static_cast<int>(seg) && moved.v.back().tag.seg == static_cast<int>(seg));
            CHECK(samePoint(rotateStart(path, seg, 1.0).v[0].p, path.end(seg)));
            CHECK(rotateStart(path, path.v.size() + 3).v.size() == path.v.size());   // no such segment
        }
        // longestSegment agrees with a scan.
        std::size_t best = 0, bestLine = segs;
        Real bestLen = -1, bestLineLen = 0;
        for (std::size_t k = 0; k < segs; ++k) {
            Path one;
            one.v.resize(2);
            one.v[0] = path.v[k];
            one.v[1].p = path.end(k);
            const Real len = refLengthR(one);
            if (len > bestLen * (1 + 1e-12L)) {
                bestLen = len;
                best = k;
            }
            if (path.v[k].bulge == 0.0 && len > bestLineLen * (1 + 1e-12L)) {
                bestLineLen = len;
                bestLine = k;
            }
        }
        CHECK(longestSegment(path, false) == best);
        CHECK(longestSegment(path, true) == (bestLine < segs ? bestLine : best));
    }
    // A profile start: the middle of the longest line.
    const Path r = rect(0, 0, 6, 2);
    CHECK(longestSegment(r) == 0);
    const Path started = rotateStart(r, longestSegment(r), 0.5);
    CHECK(samePoint(started.v[0].p, pt(3, 0)) && started.v.size() == 5 && area(started) == 12.0);
    CHECK(longestSegment(Path()) == 0);
    const Path slot = genSlot(pt(0, 0), 1.0, 4.0);             // arcs longer than lines
    CHECK(longestSegment(slot, true) == 0 && longestSegment(slot, false) == 1);
    CHECK(longestSegment(genCircle(pt(0, 0), 1.0), true) == 0);
    Point tangent;
    CHECK(samePoint(pointAt(Path(), 1.0, &tangent), pt(0, 0)) && tangent.x == 0.0 && tangent.y == 0.0);
    const Point quarter = pointAt(circle(pt(0, 0), 2.0), kPi, &tangent);     // from (-2, 0) ccw: (0, -2)
    CHECK_NEAR(quarter.x, 0.0, 1e-15);
    CHECK_NEAR(quarter.y, -2.0, 1e-15);
    CHECK_NEAR(tangent.x, 1.0, 1e-15);
    CHECK_NEAR(tangent.y, 0.0, 1e-15);
}

// The circle of the arc a..b with the given bulge, in Real from its stored ends.
struct RefCircle {
    Real cx = 0, cy = 0, r = 0;
    RefCircle(Point a, Point b, double bulge)
    {
        const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
        const Real B = bulge, k = (1 - B * B) / (4 * B);
        cx = (static_cast<Real>(a.x) + b.x) / 2 - dy * k;
        cy = (static_cast<Real>(a.y) + b.y) / 2 + dx * k;
        r = sqrt(dx * dx + dy * dy) * (1 + B * B) / (4 * fabs(B));
    }
};

// Largest distance from the circle c of the arc piece a..b. Up to a half turn: 65 points
// placed in Real from the chord form of the piece. Over a half turn the chord form
// divides by sin(2 atan b), which is small near a full turn and holds the rounding of the
// Real angle; there the bound |r' - r| + |centre' - centre| of the circle of the
// piece is used, which is the distance of its far side for a piece near a full turn.
Real pieceOffCircle(const RefCircle& c, Point a, Point b, double bulge)
{
    if (fabs(bulge) > 1.0) {
        const RefCircle own(a, b, bulge);
        return fabs(own.r - c.r) + hypot(own.cx - c.cx, own.cy - c.cy);
    }
    const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
    const Real phi2 = 2 * atan(static_cast<Real>(bulge));
    Real worst = 0;
    for (int j = 0; j <= 64; ++j) {
        const Real t = j / 64.0L;
        const Real ratio = sin(t * phi2) / sin(phi2);
        const Real ang = -(1 - t) * phi2;
        const Real x = a.x + ratio * (dx * cos(ang) - dy * sin(ang));
        const Real y = a.y + ratio * (dx * sin(ang) + dy * cos(ang));
        worst = fmax(worst, fabs(hypot(x - c.cx, y - c.cy) - c.r));
    }
    return worst;
}

// A piece of an arc near a full turn has its circle fixed by two stored points a chord c
// apart. The point placed by splitAt is off the circle by its rounding u (a unit in the last
// place of its coordinates), which turns the circle of the piece about the far end by u / c
// and moves its far side by up to 2 r u / c: no bulge can do better. The bound is that, plus
// 16 units of the radius. A bulge taken from the fraction alone (tan near pi / 2) missed it
// by up to 81 eps (about 20 times this bound) and changed the length by 4e-9 relative.
void checkPiecesOnCircle(const RefCircle& c, const Path& piece, double r)
{
    for (std::size_t k = 0; k < piece.segmentCount(); ++k) {
        if (piece.v[k].bulge == 0.0)
            continue;
        const Point a = piece.start(k), b = piece.end(k);
        const double u = ulp(fmax(fmax(fabs(a.x), fabs(a.y)),
                                       fmax(fabs(b.x), fabs(b.y))));
        const double chord = hyp(a, b);
        const double bound = 2.0 * r * u / chord + 16.0 * ulp(r);
        GUARANTEE("M2.10 pieces of an arc near a full turn stay on its circle [of 2 r ulp / chord]",
                  static_cast<double>(pieceOffCircle(c, a, b, piece.v[k].bulge)) / bound, 1.0);
    }
}

// splitAt and rotateStart on arcs within 1e-12 to 1e-2 of a full turn (in the centre form of
// the 6-decimal encoding, and as a bulge over a chord of 1), cut from 1e-13 of the length up
// to the middle, from either end.
void nearFullTurns(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        Path p;
        const double r0 = std::pow(10.0, rng.uniform(0.0, 4.0));
        if (rng.coin(0.7)) {
            const double gap = std::pow(10.0, rng.uniform(-12.0, -2.0));        // angle left open
            const double at = rng.uniform(0.0, 2.0 * kPi);
            const bool cw = rng.coin();
            const double end = cw ? at + gap : at - gap;
            p.moveTo(pt(r0 * cos(at), r0 * sin(at)));
            p.arcTo(pt(r0 * cos(end), r0 * sin(end)), pt(0, 0), cw);
        } else {
            p.moveTo(pt(0, 0));
            p.bulgeTo(pt(1, 0), (rng.coin() ? 1.0 : -1.0) * std::pow(10.0, rng.uniform(5.0, 13.0)));
        }
        if (p.v.size() != 2 || p.v[0].bulge == 0.0)
            continue;
        const RefCircle c(p.v[0].p, p.v[1].p, p.v[0].bulge);
        const double r = static_cast<double>(c.r);
        const double total = length(p);
        const double frac = rng.coin(0.8) ? std::pow(10.0, rng.uniform(-13.0, -0.3)) : rng.uniform(0.0, 1.0);
        const double s = rng.coin() ? frac * total : total - frac * total;
        if (!(s > 0.0 && s < total))
            continue;
        const std::vector<Path> parts = splitAt(p, s);
        GUARANTEE("M2.3 splitAt keeps the length, relative",
                  fabs(length(parts[0]) + length(parts[1]) - total) / total, 1e-14);
        GUARANTEE("M2.5 splitAt cuts at the arc length", fabs(length(parts[0]) - s) / total, 1e-14);
        checkPiecesOnCircle(c, parts[0], r);
        checkPiecesOnCircle(c, parts[1], r);

        Path closed = p;                         // the arc, and a line back to its start
        closed.closed = true;
        const double closedLen = length(closed), closedArea = area(closed);
        const Path moved = rotateStart(closed, 0, s / total);
        GUARANTEE("M2.8 rotateStart keeps the length, relative",
                  fabs(length(moved) - closedLen) / closedLen, 1e-14);
        GUARANTEE("M2.9 rotateStart keeps the area, relative",
                  fabs(area(moved) - closedArea) / fabs(closedArea), 1e-13);
        checkPiecesOnCircle(c, moved, r);
        const std::vector<Path> opened = splitAt(closed, s);
        GUARANTEE("M2.3 splitAt keeps the length, relative",
                  fabs(length(opened[1]) - closedLen) / closedLen, 1e-14);
        GUARANTEE("M2.4 splitAt keeps the area, relative",
                  fabs(area(opened[1]) - closedArea) / fabs(closedArea), 1e-13);
        checkPiecesOnCircle(c, opened[1], r);
    }
    // The reported case: a circle of radius 10 in the centre form, open by 1e-7 rad, split
    // 1e-7 after its start. The second piece had bulge 36363636.5036669 (exact
    // 36363636.3636...) and radius 10 + 3.9e-8.
    Path p;
    p.moveTo(pt(10, 0));
    p.arcTo(pt(10 * cos(-1e-7), 10 * sin(-1e-7)), pt(0, 0), false);
    const std::vector<Path> parts = splitAt(p, 1e-7);
    const double total = length(p);
    GUARANTEE("M2.3 splitAt keeps the length, relative",
              fabs(length(parts[0]) + length(parts[1]) - total) / total, 1e-14);
    CHECK(parts[1].v.size() == 2 && fabs(parts[1].v[0].bulge - 36363636.363636363) < 1e-6);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 20000);
    Rng rng(args.seed);
    circles(rng, args.count);
    sectors(rng, args.count / 2);
    roundedRects(rng, args.count / 4);
    lenses(rng, args.count / 2);
    randomLoops(rng, args.count / 10);
    crescents(rng, args.count);
    shapeTests(rng, args.count / 10);
    convexAsAWhole(rng);
    positions(rng, args.count / 4);
    nearFullTurns(rng, args.count);
    return finish();
}
