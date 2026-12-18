// CamClip v1. SPDX-License-Identifier: MIT
//
// Module geom: the curvature form of a supporting curve, the arithmetic of one arc,
// and the distances between primitives, each against a reference in Real that is
// written here or in tests/support/oracle.cpp and shares no code with the library.
//
//   Q1.1  sd against | |p - centre| - r | in Real, radii up to Rmax (bound eps / 16,
//         the share)
//   Q1.2  sd against the chord form in Real, radii up to a million times Rmax
//   Q2.x  points, parameters, projections and offsets of a curve
//   Q3.x  the point and tangent at a fraction of an arc; Q3.7 the bulge of a part over a
//         half turn, to the last places of the bulge
//   Q4    the box of an arc: its extremes against a search in Real (G11: bounds exact
//         to rounding)
//   Q5.x  the area between an arc and its chord, and the length of an arc; Q5.5 the arc term
//         of the area at every size of the doubles
//   Q7.x  nearest point of a segment
//   Q8.x  smallest distance of two segments against a search over one of them

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

#include "camclip/options.h"
#include "camclip/types.h"
#include "check.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "geom/chords.h"
#include "geom/curve.h"
#include "geom/primdist.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;
const Real kPiL = realPi();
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

Path arcPath(Point a, Point b, double bulge)
{
    Path p;
    p.v.resize(2);
    p.v[0].p = a;
    p.v[0].bulge = bulge;
    p.v[1].p = b;
    return p;
}

// |bulge| of the arc under half a turn with the given radius over half the chord h.
double bulgeOfRadius(double radius, double h)
{
    if (radius <= h)
        return 1.0;
    return h / (radius + sqrt((radius - h) * (radius + h)));
}

// Signed distance from the circle through a and b with the given bulge, positive on the
// right, in the frame of the chord: with X along the chord from its middle, Y to its left
// and h half the chord,
//   g = (b (X^2 + Y^2 - h^2) / h - Y (1 - b^2)) / (1 + b^2),
//   sd = 2 g / (1 + sqrt(1 + 4 b g / (h (1 + b^2)))).
Real refSdChord(Point a, Point b, double bulge, Point p)
{
    const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
    const Real c = sqrt(dx * dx + dy * dy);
    const Real h = 0.5L * c;
    const Real ux = dx / c, uy = dy / c;
    const Real mx = 0.5L * (static_cast<Real>(a.x) + b.x), my = 0.5L * (static_cast<Real>(a.y) + b.y);
    const Real px = p.x - mx, py = p.y - my;
    const Real X = px * ux + py * uy;
    const Real Y = -px * uy + py * ux;
    const Real bl = bulge;
    const Real q = 1.0L + bl * bl;
    const Real g = (bl * ((X - h) * (X + h) + Y * Y) / h - Y * (1.0L - bl) * (1.0L + bl)) / q;
    Real root = 1.0L + 4.0L * bl * g / (h * q);
    if (root < 0.0L)
        root = 0.0L;
    return 2.0L * g / (1.0L + sqrt(root));
}

// The point at the fraction t of the arc length, in Real, from the chord.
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

// ----------------------------------------------------------------------------------- sd

void signedDistance(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const int k = rng.range(-10, 10);
        const double M = ldexp(1.0, k);
        const double side = 0.7 * M;                            // half diagonal 0.99 M
        Box box;
        box.xmin = box.ymin = -side;
        box.xmax = box.ymax = side;
        const double eps = tolerance(box);
        CHECK(eps == ldexp(M, -32));
        const double rmax = eps * ldexp(1.0, 44);

        const Point a = pt(rng.uniform(-side, side), rng.uniform(-side, side));
        Point b = pt(rng.uniform(-side, side), rng.uniform(-side, side));
        if (rng.range(0, 9) == 0) {                             // a short segment
            const double len = M * std::exp(rng.uniform(-20.0, -3.0));
            const double ang = rng.uniform(0.0, 2.0 * kPi);
            b = pt(a.x + len * cos(ang), a.y + len * sin(ang));
        }
        const double h = 0.5 * hyp(a, b);
        if (!(h > 0.0))
            continue;
        const bool beyond = i % 4 == 3;                         // radii above the cap as well
        const double top = beyond ? rmax * 1e6 : rmax;
        const double radius = h * std::exp(rng.uniform(0.0, std::log(top / h)));
        double bulge = bulgeOfRadius(radius, h);
        const int shape = rng.range(0, 19);
        if (shape == 0) bulge = 0.0;
        if (shape == 1) bulge = 1.0;
        if (rng.coin()) bulge = -bulge;
        const detail::Curve cv = detail::makeCurve(a, b, bulge);
        CHECK(cv.base == -1 && cv.off == 0.0);
        GUARANTEE("Q2.1 tangent is a unit vector [ulp]",
                  fabs(hypot(cv.t.x, cv.t.y) - 1.0) / 2.220446049250313e-16, 2.0);

        const Path path = arcPath(a, b, bulge);
        Real cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
        const bool isArc = refArcR(path, 0, cx, cy, r, a0, sweep);
        for (int j = 0; j < 9; ++j) {
            Point p = pt(rng.uniform(-side, side), rng.uniform(-side, side));
            bool nearCentre = false;
            if (j == 8) {
                // Deep inside the circle, down to its centre: where 1 + 2 k f is small.
                if (!isArc || beyond || !(r < 4.0L * M))
                    continue;
                const double rho = static_cast<double>(r) * std::exp(rng.uniform(std::log(1e-17), 0.0));
                const double ang = rng.uniform(0.0, 2.0 * kPi);
                p = pt(static_cast<double>(cx) + rho * cos(ang), static_cast<double>(cy) + rho * sin(ang));
                nearCentre = true;
            }
            if (j == 6 || j == 7) {
                // Next to the curve: a point of it moved by a few eps.
                Real x = 0, y = 0;
                refPointChord(a, b, bulge, rng.uniform(-0.5, 1.5), x, y);
                p = pt(static_cast<double>(x) + rng.uniform(-4, 4) * eps,
                       static_cast<double>(y) + rng.uniform(-4, 4) * eps);
            }
            const double got = detail::sd(cv, p);
            const Real chordForm = refSdChord(a, b, bulge, p);
            // (Next to the centre the chord form itself cancels, in Real as well.)
            if (!nearCentre) {
                GUARANTEE("Q1.2 sd against the chord form, any radius [eps / 16]",
                          static_cast<double>(fabs(got - chordForm)) / (eps / 16.0), 1.0);
                GUARANTEE("Q1.3 sd against the chord form, any radius [ulp M]",
                          static_cast<double>(fabs(got - chordForm)) / ulp(M), 16.0);
            }
            if (beyond)
                continue;
            Real centreForm;
            if (isArc) {
                const Real rho = hypot(p.x - cx, p.y - cy);
                centreForm = bulge > 0.0 ? rho - r : r - rho;
            } else {
                const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
                centreForm = -(dx * (p.y - static_cast<Real>(a.y)) - dy * (p.x - static_cast<Real>(a.x))) /
                             sqrt(dx * dx + dy * dy);
            }
            GUARANTEE("Q1.1 sd against long double, radius <= Rmax [eps / 16]",
                      static_cast<double>(fabs(got - centreForm)) / (eps / 16.0), 1.0);
            // There sd is r (|k d - n| - 1): as exact as the radius is. Half a unit in the
            // last place for each rounding (the curvature 5, k d 2, the normal 3, the sum
            // and the length 3, the division 6) is 19 half units of r at most, between 9.5
            // and 19 units in the last place of r; 16 is the bound stated.
            if (nearCentre)
                GUARANTEE("Q1.4 sd deep inside a circle, down to its centre [ulp of r or M]",
                          static_cast<double>(fabs(got - centreForm)) /
                              ulp(fmax(M, static_cast<double>(r))),
                          16.0);
        }

        // The curve passes through both ends, and the cached circle is that of the arc.
        GUARANTEE("Q2.2 sd at the ends [ulp M]",
                  fmax(fabs(detail::sd(cv, a)), fabs(detail::sd(cv, b))) / ulp(M), 4.0);
        if (bulge != 0.0) {
            Point c;
            double rr = 0.0;
            detail::arcCentre(a, b, bulge, c, rr);
            CHECK(cv.c.x == c.x && cv.c.y == c.y && cv.r == rr);
            CHECK((cv.k > 0.0) == (bulge > 0.0));
            GUARANTEE("Q2.3 curvature is 1 / r, relative", fabs(fabs(cv.k) * rr - 1.0), 1e-15);
        } else {
            CHECK(cv.k == 0.0);
        }

        // Points by arc length, parameters, projections.
        const double len = detail::segLength(a, b, bulge);
        const double s = rng.uniform(0.0, 1.0) * len;
        Point tangent;
        const Point q = detail::pointAtParam(cv, s, &tangent);
        Real qx = 0, qy = 0;
        refPointChord(a, b, bulge, static_cast<Real>(s) / len, qx, qy);
        GUARANTEE("Q2.4 point at arc length [ulp M]",
                  static_cast<double>(hypot(q.x - qx, q.y - qy)) / ulp(M), 8.0);
        GUARANTEE("Q2.5 parameter of that point [ulp M]", fabs(detail::paramOf(cv, q) - s) / ulp(M),
                  16.0);
        const Point end = detail::pointAtParam(cv, len);
        GUARANTEE("Q2.6 the point at the full length is the end [ulp M]", hyp(end, b) / ulp(M), 8.0);

        const Point p = pt(rng.uniform(-side, side), rng.uniform(-side, side));
        Point g;
        if (detail::sdGradient(cv, p, g)) {
            const Point foot = detail::projectOn(cv, p);
            const double d = detail::sd(cv, p);
            GUARANTEE("Q2.7 projection lies on the curve [ulp M]",
                      static_cast<double>(fabs(refSdChord(a, b, bulge, foot))) / ulp(M), 8.0);
            GUARANTEE("Q2.8 projection is |sd| away [ulp M]", fabs(hyp(foot, p) - fabs(d)) / ulp(M),
                      8.0);
            // sd grows at rate 1 along its gradient (as long as the step does not pass
            // the centre of the circle).
            const double step = 0.01 * M;
            const double ahead = detail::sd(cv, pt(p.x + step * g.x, p.y + step * g.y));
            if (bulge == 0.0 || hypot(p.x - cv.c.x, p.y - cv.c.y) > 2.0 * step)
                GUARANTEE("Q2.9 gradient of sd [ulp M]", fabs(ahead - d - step) / ulp(M), 16.0);
        }

        // An offset curve is its base moved by D, by its own geometry and by definition.
        const double D = rng.uniform(-0.5, 0.5) * M;
        detail::Curve table[2];
        table[0] = cv;
        if (detail::offsetCurve(cv, 0, D, table[1])) {
            CHECK(table[1].base == 0 && table[1].off == D);
            CHECK(detail::sd(table, 1, p) == detail::sd(cv, p) - D);
            CHECK(detail::sd(table, 0, p) == detail::sd(cv, p));
            GUARANTEE("Q2.10 offset curve by its own geometry [eps / 16]",
                      fabs(detail::sd(table[1], p) - (detail::sd(cv, p) - D)) / (eps / 16.0), 1.0);
            if (bulge != 0.0)
                GUARANTEE("Q2.11 radius of an offset arc, relative",
                          fabs(table[1].r - (cv.r + (bulge > 0.0 ? D : -D))) /
                              fmax(cv.r, table[1].r),
                          4e-16);
        } else {
            CHECK(1.0 + cv.k * D <= 0.0);
        }
    }
    // Past the centre there is no offset curve.
    const detail::Curve unit = detail::makeCurve(pt(1, 0), pt(-1, 0), 1.0);     // ccw, r = 1
    detail::Curve out;
    CHECK(!detail::offsetCurve(unit, 0, -1.0, out) && !detail::offsetCurve(unit, 0, -2.0, out));
    CHECK(detail::offsetCurve(unit, 0, -0.5, out) && out.r == 0.5);
    CHECK(detail::offsetCurve(unit, 0, 3.0, out) && out.r == 4.0);
    CHECK_NEAR(detail::sd(unit, pt(0, 0)), -1.0, 1e-15);       // the centre: r inside
    CHECK_NEAR(detail::sd(unit, pt(3, 0)), 2.0, 1e-15);
    Point g;
    CHECK(!detail::sdGradient(unit, pt(0, 0), g));
    const detail::Curve line = detail::makeLine(pt(1, 1), pt(0, 1));           // upwards
    CHECK(detail::sd(line, pt(3, 5)) == 2.0 && detail::sd(line, pt(0, -7)) == -1.0);  // right > 0
    CHECK(detail::paramOf(line, pt(3, 5)) == 4.0);
}

// --------------------------------------------------------------------- points on arcs

void pointsOnArcs(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const Point b = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        double bulge = std::exp(rng.uniform(std::log(1e-12), std::log(50.0)));
        if (rng.range(0, 9) == 0) bulge = 0.0;
        if (rng.range(0, 9) == 0) bulge = 1.0;
        if (rng.coin()) bulge = -bulge;
        const double t = rng.uniform(0.0, 1.0);
        const double scale = 20.0 + (fabs(bulge) > 1.0 ? 20.0 * fabs(bulge) : 0.0);
        Point tangent;
        const Point p = detail::pointOnSeg(a, b, bulge, t, &tangent);
        Real x = 0, y = 0;
        refPointChord(a, b, bulge, t, x, y);
        GUARANTEE("Q3.1 point on a segment [ulp]", static_cast<double>(hypot(p.x - x, p.y - y)) / ulp(scale),
                  4.0);
        // The oracle works from the centre; it is as good as its radius is small.
        const Path path = arcPath(a, b, bulge);
        if (fabs(bulge) > 1e-3 || bulge == 0.0) {
            const Point o = refPointOn(path, 0, t);
            GUARANTEE("Q3.2 point on a segment against the oracle [ulp]", hyp(p, o) / ulp(scale), 16.0);
        }
        CHECK_NEAR(hypot(tangent.x, tangent.y), 1.0, 1e-15);       // a unit vector, turned
        Real cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
        if (refArcR(path, 0, cx, cy, r, a0, sweep) && fabs(bulge) > 1e-6) {
            // The tangent is square to the radius and points along the direction of travel.
            const Real rx = (p.x - cx) / r, ry = (p.y - cy) / r;
            GUARANTEE("Q3.3 tangent square to the radius", static_cast<double>(fabs(rx * tangent.x + ry * tangent.y)),
                      1e-9);
            const Real turn = rx * tangent.y - ry * tangent.x;
            CHECK((turn > 0) == (bulge > 0.0));
        }
        // The ends, bit for bit.
        const Point p0 = detail::pointOnSeg(a, b, bulge, 0.0), p1 = detail::pointOnSeg(a, b, bulge, 1.0);
        CHECK(p0.x == a.x && p0.y == a.y && p1.x == b.x && p1.y == b.y);
        // The apex is the point at one half, and splits the arc into two of half the bulge.
        const Point apex = detail::arcApex(a, b, bulge);
        const Point half = detail::pointOnSeg(a, b, bulge, 0.5);
        GUARANTEE("Q3.4 apex is the middle [ulp]", hyp(apex, half) / ulp(scale), 4.0);
        if (bulge != 0.0) {
            const double hb = detail::halfBulge(bulge);
            GUARANTEE("Q3.5 half bulge [ulp]",
                      static_cast<double>(fabs(hb - tan(atan(static_cast<Real>(bulge)) / 2))) / ulp(hb),
                      4.0);
            // The bulge of a part is as exact as its sweep: a bulge is a tangent, and next
            // to a quarter turn of its argument a tangent magnifies any rounding.
            const Real partSweep = 4 * atan(static_cast<Real>(detail::partBulge(bulge, t)));
            GUARANTEE("Q3.6 sweep of a part of an arc [ulp of the sweep]",
                      static_cast<double>(fabs(partSweep - t * 4 * atan(static_cast<Real>(bulge)))) /
                          ulp(4.0 * atan(fabs(bulge))),
                      4.0);
            CHECK_NEAR(detail::sweepOfBulge(bulge), static_cast<double>(4 * atan(static_cast<Real>(bulge))),
                       1e-15);
        }
    }
}

// --------------------------------------------------------------------- box of an arc

Real searchMax(Point a, Point b, double bulge, Real t0, Real t1, Real ex, Real ey)
{
    auto f = [&](Real t) {
        Real x = 0, y = 0;
        refPointChord(a, b, bulge, t, x, y);
        return ex * x + ey * y;
    };
    Real best = fmax(f(t0), f(t1));
    Real lo = t0, hi = t1;
    for (int i = 0; i < 200; ++i) {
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

void checkBox(Point a, Point b, double bulge, const char* id, double allowedUlps)
{
    const Box box = detail::segBounds(a, b, bulge);
    const double got[4] = {box.xmax, -box.xmin, box.ymax, -box.ymin};
    const Real ex[4] = {1, -1, 0, 0}, ey[4] = {0, 0, 1, -1};
    double scale = 0.0;
    for (double x : {box.xmin, box.xmax, box.ymin, box.ymax})
        scale = fmax(scale, fabs(x));
    for (int d = 0; d < 4; ++d) {
        // An arc of at most half a turn has at most one inner extreme in a direction, so a
        // search finds its largest value; an arc over half a turn is searched in two halves.
        Real want;
        if (fabs(bulge) > 1.0)
            want = fmax(searchMax(a, b, bulge, 0, 0.5L, ex[d], ey[d]),
                             searchMax(a, b, bulge, 0.5L, 1, ex[d], ey[d]));
        else
            want = searchMax(a, b, bulge, 0, 1, ex[d], ey[d]);
        GUARANTEE(id, static_cast<double>(fabs(got[d] - want)) / ulp(scale), allowedUlps);
    }
    CHECK(box.xmin <= fmin(a.x, b.x) && box.xmax >= fmax(a.x, b.x) &&
          box.ymin <= fmin(a.y, b.y) && box.ymax >= fmax(a.y, b.y));
}

void boxes(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        Point b = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const int dir = rng.range(0, 9);
        if (dir == 0) b.x = a.x;                 // chords along the axes: extremes at the apex
        if (dir == 1) b.y = a.y;
        double bulge = std::exp(rng.uniform(std::log(1e-12), std::log(1.0)));
        const int shape = rng.range(0, 19);
        if (shape == 0) bulge = 0.0;
        if (shape == 1) bulge = 1.0;
        if (shape == 2) bulge = tan(kPi / 8);
        if (shape == 3) bulge = 1.0 + rng.uniform(0.0, 30.0);
        if (rng.coin()) bulge = -bulge;
        // 8 units: see the count in t_measure.cpp.
        checkBox(a, b, bulge, "Q4 box of an arc against a search [ulp]", 8.0);
    }
    // Quarter arcs between the axis points of a circle: the extremes are the ends.
    const double q = tan(kPi / 8);
    const Point e(pt(7, 2)), n(pt(4, 5)), w(pt(1, 2)), s(pt(4, -1));
    const Box b1 = detail::segBounds(e, n, q);
    CHECK(b1.xmin == 4 && b1.xmax == 7 && b1.ymin == 2 && b1.ymax == 5);
    const Box b2 = detail::segBounds(n, e, -q);
    CHECK(b2.xmin == 4 && b2.xmax == 7 && b2.ymin == 2 && b2.ymax == 5);
    const Box b3 = detail::segBounds(w, e, 1.0);                // the lower half
    CHECK(b3.xmin == 1 && b3.xmax == 7 && b3.ymin == -1 && b3.ymax == 2);
    const Box b4 = detail::segBounds(w, e, -1.0);               // the upper half
    CHECK(b4.xmin == 1 && b4.xmax == 7 && b4.ymin == 2 && b4.ymax == 5);
    const Box b5 = detail::segBounds(s, w, 1.0 / q);            // three quarters, ccw
    CHECK_NEAR(b5.xmin, 1.0, 2e-15);
    CHECK_NEAR(b5.xmax, 7.0, 2e-15);
    CHECK_NEAR(b5.ymin, -1.0, 2e-15);
    CHECK_NEAR(b5.ymax, 5.0, 2e-15);
    // A flat arc of a huge circle: its box is the chord plus the sagitta, with no trace of
    // the radius. Chord 2 along x, sagitta 1e-9, bulging to -y.
    const Box flat = detail::segBounds(pt(-1, 3), pt(1, 3), 1e-9);
    CHECK(flat.xmin == -1 && flat.xmax == 1 && flat.ymax == 3);
    CHECK_NEAR(flat.ymin, 3.0 - 1e-9, 4.5e-16);
    Box grown;
    CHECK(grown.empty());
    detail::extendBox(grown, pt(2, 3));
    CHECK(!grown.empty() && grown.xmin == 2 && grown.xmax == 2 && grown.ymin == 3 && grown.ymax == 3);
    detail::extendBox(grown, Box());
    CHECK(grown.xmin == 2 && grown.xmax == 2);
}

// ------------------------------------------------------------------------ area, length

void areaAndLength(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const Point b = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        double bulge = std::exp(rng.uniform(std::log(1e-12), std::log(100.0)));
        if (i % 16 == 0) bulge = 0.3 + rng.uniform(-1e-3, 1e-3);        // where the two forms meet
        if (rng.coin()) bulge = -bulge;
        // The D shape of the arc and its chord has no polygon area: all of it is the arc term.
        Path dee;
        dee.closed = true;
        dee.v.resize(2);
        dee.v[0].p = a;
        dee.v[0].bulge = bulge;
        dee.v[1].p = b;
        const Real want = refAreaR(dee);
        const double got = detail::arcAreaTerm(a, b, bulge);
        GUARANTEE("Q5.1 area between arc and chord, relative",
                  static_cast<double>(fabs(got - want) / fabs(want)), 1e-14);
        // The closed form, where it does not cancel.
        if (fabs(bulge) > 0.5) {
            const Real bl = bulge, theta = 4 * atan(bl);
            const Real cc = hypot(static_cast<Real>(b.x) - a.x, static_cast<Real>(b.y) - a.y);
            const Real r = cc * (1 + bl * bl) / (4 * fabs(bl));
            const Real closed = r * r * (theta - sin(theta)) / 2;
            GUARANTEE("Q5.2 area term against r^2 (sweep - sin sweep) / 2, relative",
                      static_cast<double>(fabs(got - closed) / fabs(closed)), 1e-14);
        }
        const Path open = arcPath(a, b, bulge);
        const Real len = refLengthR(open);
        GUARANTEE("Q5.3 length of an arc, relative",
                  static_cast<double>(fabs(detail::segLength(a, b, bulge) - len) / len), 1e-15);
        // Against the exact value, not this platform's hypot. The library forms |bulge| c / 2
        // with c = sqrt(dx^2 + dy^2): the differences (u), the squares and sum (2 u after the
        // root), the root (u) and the product (u) make 4 u = 4.4e-16, so 5e-16 with the terms
        // of second order.
        const Real sagExact = 0.5L * fabs(static_cast<Real>(bulge)) *
                              hypot(static_cast<Real>(b.x) - a.x, static_cast<Real>(b.y) - a.y);
        GUARANTEE("Q5.4 sagitta, relative",
                  static_cast<double>(fabs(detail::arcSagitta(a, b, bulge) - sagExact) / sagExact),
                  5e-16);
    }
    CHECK(detail::arcAreaTerm(pt(0, 0), pt(1, 0), 0.0) == 0.0);
    CHECK(detail::arcAreaFactor(-0.25) == -detail::arcAreaFactor(0.25));
    CHECK(detail::segLength(pt(0, 0), pt(3, 4), 0.0) == 5.0);
    CHECK_NEAR(detail::segLength(pt(-1, 0), pt(1, 0), 1.0), kPi, 4e-16);
    CHECK_NEAR(detail::arcAreaTerm(pt(-1, 0), pt(1, 0), 1.0), kPi / 2, 4e-16);
}

// Q5.5. The arc term of the area at every size: a loop of an arc and its
// chord (its polygon part cancels exactly), chords 2^-1074 to 2^1000 in units of the last place
// and at random directions, bulges 2^-1074 to 2^1023 of either sign, at places up to 2^40 chords
// from the origin. pathAreaScaled gives the area as m 2^e without overflow or underflow; against
// c^2 g(b) / 8 in Real it is within 1e-14 relative (the arc term is formed from numbers
// of size about 1 at every scale), and its sign is the bulge's. The reference is formed scaled,
// as W 2^E with W of size about 1: c^2 = c2s 2^(2 kc), b = mb 2^eb, and
// g(b) as b (g / b) for |b|^2 <= 0.09, b^2 (g / b^2) for |b| > 2^100, itself between, so that no
// step leaves the range of a double-double (x87's long double held c^2 and b^2 unscaled).
Real refArcTermScaled(Real c2s, int kc, double b, int& E)
{
    int eb = 0;
    const Real mb = static_cast<Real>(frexp(b, &eb));          // b = mb 2^eb, exact
    const Real bb = b;
    const Real b2 = bb * bb;
    E = 2 * kc - 3;                                             // c^2 / 8
    if (b2 <= 0.09L) {
        // g / b = 8 (1/3 - b^2/15 + b^4/105 - ...): the series of g divided by b.
        Real power = 1, sum = Real(1) / 3;
        for (int n = 2; n < 60; ++n) {
            power *= -b2;
            const Real m = 2.0L * n;
            const Real term = power / ((m + 1) * (m - 1) * (m - 3));
            sum -= term;
            if (fabs(term) <= 1e-25L * fabs(sum))
                break;
        }
        E += eb;
        return c2s * 8 * sum * mb;
    }
    if (fabs(bb) > 0x1p100L) {
        // g / b^2 = (1 + 1/b^2)^2 atan b - (1/b^3 - 1/b).
        // 1 / b from the mantissa (a double-double quotient splits its operands, which overflows
        // near 2^1000; the power of two is exact).
        const Real inv = ldexp(Real(1) / mb, -eb), q = 1 + inv * inv;
        const Real gs = q * q * atan(bb) - (inv * inv * inv - inv);
        E += 2 * eb;
        return c2s * gs * mb * mb;
    }
    const Real q = 1 + b2;
    return c2s * (q * q * atan(bb) - bb * (1 - bb) * (1 + bb)) / b2;
}

void arcTermEverySize(Rng& rng, long count)
{
    double worst = 0.0;
    long cases = 0, signBad = 0;
    for (long i = 0; i < 40 * count; ++i) {
        const int ce = rng.range(-1074, 1000);
        const double ang = rng.uniform(0, 6.283185307179586);
        const double c = ldexp(rng.uniform(1.0, 2.0), ce);
        const double where = ldexp(c, rng.range(0, 40)) * (rng.coin() ? 0.0 : 1.0);
        const Point a = pt(where * rng.uniform(-1, 1), where * rng.uniform(-1, 1));
        const Point b = pt(a.x + c * cos(ang), a.y + c * sin(ang));
        if (!isfinite(b.x) || !isfinite(b.y) || (a.x == b.x && a.y == b.y))
            continue;
        const double bulge = (rng.coin() ? 1.0 : -1.0) * ldexp(rng.uniform(1.0, 2.0), rng.range(-1074, 1022));
        Path p;
        p.closed = true;
        p.v.resize(2);
        p.v[0].p = a;
        p.v[0].bulge = bulge;
        p.v[1].p = b;
        const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
        const int kc = ilogb(fabs(dx) > fabs(dy) ? dx : dy);
        const Real sx = ldexp(dx, -kc), sy = ldexp(dy, -kc);
        int E = 0;
        const Real want = refArcTermScaled(sx * sx + sy * sy, kc, bulge, E);
        int e = 0;
        const double m = detail::pathAreaScaled(p, e);
        const Real got = ldexp(static_cast<Real>(m), e - E);
        ++cases;
        if ((m > 0.0) != (bulge > 0.0) || m == 0.0)
            ++signBad;
        const double rel = static_cast<double>(fabs((got - want) / want));
        worst = std::max(worst, isnan(rel) ? HUGE_VAL : rel);
        if (!(rel <= 1e-14)) { static int nn = 0; if (nn++ < 6) std::printf("Q55 c %a bulge %a m %a e %d E %d kc %d want %a got %a\n", c, bulge, m, e, E, kc, static_cast<double>(want), static_cast<double>(got)); }
    }
    std::printf("Q5.5: %ld arcs, chords 2^-1074 to 2^1001, bulges 2^-1074 to 2^1023: worst %.3g relative\n", cases,
                worst);
    CHECK(cases > 1000);
    GUARANTEE("Q5.5 arc term at every size (pathAreaScaled), relative", worst, 1e-14);
    GUARANTEE("Q5.5 arc term at every size: sign not that of the bulge", static_cast<double>(signBad), 0.0);
}

// ----------------------------------------------------------------- nearest point

// Distance from p to the arc of at most half a turn from a to b, in the frame of the chord
// (X along it from its middle, Y to its left, h half of it). The foot of p on the circle is
// on the arc iff p is in the wedge of the two ends seen from the centre, which is
//   (1 - b^2)(h + X) - 2 b Y >= 0   and   (1 - b^2)(h - X) - 2 b Y >= 0;
// then the distance is that from the circle, otherwise that from the nearer end. The oracle
// in tests/support works from the centre and loses r * 2^-63, which for a flat arc is more
// than the last place of a double; this form has no such loss.
Real refDistMinor(Real ax, Real ay, Real bx, Real by, Real bl, Real px, Real py)
{
    const Real dx = bx - ax, dy = by - ay;
    const Real c = sqrt(dx * dx + dy * dy);
    const Real h = 0.5L * c;
    const Real ux = dx / c, uy = dy / c;
    const Real qx = px - 0.5L * (ax + bx), qy = py - 0.5L * (ay + by);
    const Real X = qx * ux + qy * uy;
    const Real Y = -qx * uy + qy * ux;
    const Real toA = hypot(px - ax, py - ay), toB = hypot(px - bx, py - by);
    const Real ends = fmin(toA, toB);
    if (bl == 0.0L) {
        if (X >= -h && X <= h)
            return fabs(Y);
        return ends;
    }
    const Real k = (1.0L - bl) * (1.0L + bl);
    if (k * (h + X) - 2.0L * bl * Y < 0.0L || k * (h - X) - 2.0L * bl * Y < 0.0L)
        return ends;
    const Real q = 1.0L + bl * bl;
    const Real g = (bl * ((X - h) * (X + h) + Y * Y) / h - Y * k) / q;
    Real root = 1.0L + 4.0L * bl * g / (h * q);
    if (root < 0.0L)
        root = 0.0L;
    return fabs(2.0L * g / (1.0L + sqrt(root)));
}

Real refDistChord(Point a, Point b, double bulge, Point p)
{
    const Real bl = bulge;
    if (fabs(bulge) <= 1.0)
        return refDistMinor(a.x, a.y, b.x, b.y, bl, p.x, p.y);
    // Over half a turn: two halves that meet at the apex.
    const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
    const Real mx = 0.5L * (static_cast<Real>(a.x) + b.x) + 0.5L * bl * dy;
    const Real my = 0.5L * (static_cast<Real>(a.y) + b.y) - 0.5L * bl * dx;
    const Real half = tan(0.5L * atan(bl));
    return fmin(refDistMinor(a.x, a.y, mx, my, half, p.x, p.y),
                     refDistMinor(mx, my, b.x, b.y, half, p.x, p.y));
}

void nearestPoints(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        const Point b = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
        double bulge = std::exp(rng.uniform(std::log(1e-9), std::log(20.0)));
        if (rng.range(0, 9) == 0) bulge = 0.0;
        if (rng.range(0, 9) == 0) bulge = 1.0;
        if (rng.coin()) bulge = -bulge;
        const Path path = arcPath(a, b, bulge);
        const double big = fabs(bulge) > 1.0 ? fabs(bulge) : 1.0;
        double unit = ulp(40.0 * big);
        Point p = pt(rng.uniform(-20, 20), rng.uniform(-20, 20));
        const int where = rng.range(0, 9);
        Real cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
        const bool isArc = refArcR(path, 0, cx, cy, r, a0, sweep);
        bool atCentre = false;
        if (where == 0 && isArc && fabs(bulge) > 1e-3) {
            p = pt(static_cast<double>(cx), static_cast<double>(cy));       // the centre
            atCentre = true;
            unit = ulp(40.0 * big + fabs(p.x) + fabs(p.y) + static_cast<double>(r));
        }
        if (where == 1) {                                                   // on the segment
            Real x = 0, y = 0;
            refPointChord(a, b, bulge, rng.uniform(0.0, 1.0), x, y);
            p = pt(static_cast<double>(x), static_cast<double>(y));
        }
        const detail::Closest c = detail::closestOnSeg(a, b, bulge, p);
        // At the centre the chord form cancels (in Real as well) and the centre
        // form of the oracle is the exact one; the radius is moderate there.
        const Real want = atCentre ? refDistanceR(path, p) : refDistChord(a, b, bulge, p);
        GUARANTEE("Q7.1 distance to a segment [ulp]", static_cast<double>(fabs(c.dist - want)) / unit,
                  8.0);
        GUARANTEE("Q7.2 nearest point is on the segment [ulp]",
                  static_cast<double>(refDistChord(a, b, bulge, c.p)) / unit, 8.0);
        // The oracle of tests/support, where its centre form is exact enough.
        if (bulge == 0.0 || fabs(bulge) > 1e-2)
            GUARANTEE("Q7.5 distance to a segment against the oracle [ulp]",
                      static_cast<double>(fabs(c.dist - refDistanceR(path, p))) / unit, 8.0);
        GUARANTEE("Q7.3 nearest point is that far away [ulp]", fabs(hyp(c.p, p) - c.dist) / unit, 8.0);
        CHECK(c.t >= 0.0 && c.t <= 1.0);
        // t is its place by arc length. Near the centre of the circle the place of the
        // nearest point is not determined, only its distance.
        // nearest point is not determined, only its distance: the position is as well
        // conditioned as the point is far from the centre.
        const double rho = isArc ? static_cast<double>(hypot(p.x - cx, p.y - cy)) : 1.0;
        const double cond = isArc ? 1.0 + static_cast<double>(r) / rho : 1.0;
        if (rho > 0.0)
            GUARANTEE("Q7.4 position of the nearest point [ulp, conditioned]",
                      hyp(detail::pointOnSeg(a, b, bulge, c.t), c.p) / (unit * cond), 16.0);
        CHECK(detail::distPointSeg(a, b, bulge, p) == c.dist);
    }
    // The centre of an arc: every point is as near; the start is returned.
    const detail::Closest c = detail::closestOnSeg(pt(1, 0), pt(-1, 0), 1.0, pt(0, 0));
    CHECK(c.dist == 1.0 && c.t == 0.0 && c.p.x == 1.0);
    const detail::Closest z = detail::closestOnSeg(pt(2, 2), pt(2, 2), 0.5, pt(5, 6));
    CHECK(z.dist == 5.0 && z.t == 0.0);
}

// ----------------------------------------------------------- distance of two segments

// The smallest distance from a point of A to B: a search over A with the exact distance to
// B at each point. Every local minimum of a fine sampling is refined.
Real searchGap(const detail::Seg& A, const Path& pathB)
{
    const int samples = 400;
    auto f = [&](Real t) {
        Real x = 0, y = 0;
        refPointChord(A.a, A.b, A.bulge, t, x, y);
        return refDistanceR(pathB, pt(static_cast<double>(x), static_cast<double>(y)));
    };
    std::vector<Real> d(static_cast<std::size_t>(samples) + 1);
    for (int i = 0; i <= samples; ++i)
        d[static_cast<std::size_t>(i)] = f(static_cast<Real>(i) / samples);
    Real best = fmin(d.front(), d.back());
    for (int i = 0; i <= samples; ++i) {
        const Real here = d[static_cast<std::size_t>(i)];
        const Real left = i > 0 ? d[static_cast<std::size_t>(i - 1)] : here;
        const Real right = i < samples ? d[static_cast<std::size_t>(i + 1)] : here;
        if (here > left || here > right)
            continue;
        Real lo = static_cast<Real>(i > 0 ? i - 1 : i) / samples;
        Real hi = static_cast<Real>(i < samples ? i + 1 : i) / samples;
        for (int k = 0; k < 90; ++k) {
            const Real m1 = lo + (hi - lo) / 3, m2 = hi - (hi - lo) / 3;
            if (f(m1) < f(m2))
                hi = m2;
            else
                lo = m1;
        }
        best = fmin(best, f(0.5L * (lo + hi)));
    }
    return best;
}

detail::Seg segOf2(Point a, Point b, double bulge)
{
    detail::Seg s;
    s.a = a;
    s.b = b;
    s.bulge = bulge;
    return s;
}

void checkGap(const detail::Seg& A, const detail::Seg& B)
{
    const double got = detail::distSegSeg(A, B);
    const double back = detail::distSegSeg(B, A);
    const Real want = searchGap(A, arcPath(B.a, B.b, B.bulge));
    // The search works on points rounded to doubles and stops at a finite step; where the
    // two segments cross at a shallow angle its smallest value is the square root of that.
    const double tol = 1e-9;
    GUARANTEE("Q8.1 gap of two segments against a search", static_cast<double>(fabs(got - want)), tol);
    // Two arcs are compared through their centres, so their gap is as exact as the larger
    // radius is.
    double scale = 40.0;
    for (const detail::Seg* s : {&A, &B})
        if (s->bulge != 0.0)
            scale = fmax(scale, detail::arcRadius(s->a, s->b, s->bulge));
    GUARANTEE("Q8.2 gap is the same both ways [ulp of the larger radius]", fabs(got - back) / ulp(scale),
              16.0);
    if (want > tol)
        CHECK(got > 0.0);
}

void gaps(Rng& rng, long count)
{
    long zero = 0, positive = 0;
    for (long i = 0; i < count; ++i) {
        detail::Seg s[2];
        for (int k = 0; k < 2; ++k) {
            const Point a = pt(rng.uniform(-10, 10), rng.uniform(-10, 10));
            const double len = std::exp(rng.uniform(std::log(0.5), std::log(25.0)));
            const double ang = rng.uniform(0.0, 2.0 * kPi);
            double bulge = std::exp(rng.uniform(std::log(1e-4), std::log(8.0)));
            if (rng.range(0, 3) == 0) bulge = 0.0;
            if (rng.range(0, 9) == 0) bulge = 1.0;
            if (rng.coin()) bulge = -bulge;
            s[k] = segOf2(a, pt(a.x + len * cos(ang), a.y + len * sin(ang)), bulge);
        }
        checkGap(s[0], s[1]);
        if (detail::distSegSeg(s[0], s[1]) == 0.0)
            ++zero;
        else
            ++positive;
    }
    CHECK(zero > count / 50 && positive > count / 20);
    std::printf("gaps: %ld pairs meet, %ld do not\n", zero, positive);

    // Fixed pairs with known answers.
    const double q = tan(kPi / 8);
    // Parallel lines, crossing lines, a T.
    CHECK(detail::distSegSeg(segOf2(pt(0, 0), pt(4, 0), 0), segOf2(pt(1, 3), pt(9, 3), 0)) == 3.0);
    CHECK(detail::distSegSeg(segOf2(pt(0, 0), pt(4, 4), 0), segOf2(pt(0, 4), pt(4, 0), 0)) == 0.0);
    CHECK(detail::distSegSeg(segOf2(pt(0, 0), pt(4, 0), 0), segOf2(pt(2, 0), pt(2, 5), 0)) == 0.0);
    CHECK(detail::distSegSeg(segOf2(pt(0, 0), pt(4, 0), 0), segOf2(pt(6, 0), pt(9, 0), 0)) == 2.0);
    // A line under a half circle of radius 2 about (0, 5) that opens upwards.
    const detail::Seg lower = segOf2(pt(-2, 5), pt(2, 5), 1.0);          // through (0, 3)
    CHECK_NEAR(detail::distSegSeg(segOf2(pt(-9, 1), pt(9, 1), 0), lower), 2.0, 1e-15);
    CHECK_NEAR(detail::distSegSeg(lower, segOf2(pt(-9, 1), pt(9, 1), 0)), 2.0, 1e-15);
    CHECK(detail::distSegSeg(segOf2(pt(-9, 4), pt(9, 4), 0), lower) == 0.0);       // cuts it twice
    CHECK_NEAR(detail::distSegSeg(segOf2(pt(-9, 3), pt(9, 3), 0), lower), 0.0, 1e-15);   // tangent
    CHECK_NEAR(detail::distSegSeg(segOf2(pt(-1, 5), pt(1, 5), 0), lower), 1.0, 1e-15);   // inside
    CHECK_NEAR(detail::distSegSeg(segOf2(pt(-0.5, 4.5), pt(0.5, 4.5), 0), lower), 2.0 - sqrt(0.5),
               1e-15);
    // Concentric quarter arcs, facing: the difference of the radii.
    const detail::Seg inner = segOf2(pt(1, 0), pt(0, 1), q), outer = segOf2(pt(3, 0), pt(0, 3), q);
    CHECK_NEAR(detail::distSegSeg(inner, outer), 2.0, 1e-15);
    // Two circles' arcs facing each other across a gap: on the line of centres.
    const detail::Seg left = segOf2(pt(0, -1), pt(0, 1), 1.0);           // about (0, 0), right half
    const detail::Seg right = segOf2(pt(5, 1), pt(5, -1), 1.0);          // about (5, 0), left half
    CHECK_NEAR(detail::distSegSeg(left, right), 3.0, 1e-15);
    // Facing away: the ends decide.
    const detail::Seg leftAway = segOf2(pt(0, 1), pt(0, -1), 1.0);
    CHECK_NEAR(detail::distSegSeg(leftAway, right), sqrt(26.0) - 1.0, 1e-15);
    // Circles tangent from outside at a common point of both arcs.
    const detail::Seg kiss = segOf2(pt(2, 1), pt(2, -1), 1.0);           // about (2, 0), left half
    CHECK_NEAR(detail::distSegSeg(left, kiss), 0.0, 1e-15);
    // An arc over half a turn around a small segment in its mouth.
    const detail::Seg mouth = segOf2(pt(1, 0.5), pt(1, -0.5), -8.0);
    CHECK(detail::distSegSeg(mouth, segOf2(pt(-9, 0.25), pt(9, 0.25), 0)) == 0.0);
    CHECK_NEAR(detail::distSegSeg(mouth, segOf2(pt(-9, 0.25), pt(0.5, 0.25), 0)), hypot(0.5, 0.25),
               1e-15);
    // A point against a segment.
    CHECK(detail::distSegSeg(segOf2(pt(3, 4), pt(3, 4), 0), segOf2(pt(0, 0), pt(0, 9), 0)) == 3.0);
    CHECK(detail::distSegSeg(segOf2(pt(0, 0), pt(0, 9), 0), segOf2(pt(3, 4), pt(3, 4), 0.3)) == 3.0);
}

// ----------------------------------------------------------------------- chord counts

void chordCounts(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double r = std::exp(rng.uniform(-5.0, 12.0));
        const double sweep = rng.uniform(1e-3, 2.0 * kPi);
        const double tol = r * std::exp(rng.uniform(std::log(1e-12), std::log(3.0)));
        const std::size_t in = detail::insideChordCount(r, sweep, tol);
        const std::size_t out = detail::outsideChordCount(r, sweep, tol);
        // Enough, and not one more than enough (the margin of 2^-40 aside).
        GUARANTEE("Q9.1 inside count meets the tolerance", detail::insideDeviation(r, sweep, in) / tol, 1.0);
        GUARANTEE("Q9.2 outside count meets the tolerance", detail::outsideDeviation(r, sweep, out) / tol, 1.0);
        if (in > 1)
            CHECK(detail::insideDeviation(r, sweep, in - 1) * detail::chordMargin > tol);
        if (out > 1)
            CHECK(detail::outsideDeviation(r, sweep, out - 1) * detail::chordMargin > tol);
        CHECK(out >= in);
        // With two chords or more a chord angle is at most half a turn, and up to there
        // the centred deviation r tan^2(x / 2) is below the sagitta 2 r sin^2(x / 2). (One
        // chord has no vertex to move.)
        if (in > 1)
            GUARANTEE("Q9.3 centred deviation at the inside count", detail::centredDeviation(r, sweep, in) / tol,
                      1.0);
    }
    CHECK(detail::insideChordCount(1.0, kPi, 5.0) == 1);
    CHECK(detail::outsideChordCount(1.0, kPi, 1e30) == 2);       // a half turn needs a corner pair
    CHECK(detail::outsideChordCount(1.0, 2.0 * kPi, 1e30) == 3);

    // Q9.4 radii up to DBL_MAX and tolerances up to infinity. 2 r overflows above
    // DBL_MAX / 2, and 2 (r + tol) when tol is huge: the quarter sine became 0 and the count
    // jumped to the cap of 2^30 (16 GB of points from flatten) where one chord was enough.
    // An infinite tolerance made every deviation look small enough, also the infinite one
    // of a chord angle of half a turn, which has no tangent corner.
    const double dblMax = std::numeric_limits<double>::max();
    for (long i = 0; i < count; ++i) {
        const double r = std::pow(10.0, rng.uniform(250.0, 308.25));
        const double sweep = rng.coin(0.3) ? std::pow(10.0, rng.uniform(-308.0, -1.0))
                                           : rng.uniform(1e-3, 2.0 * kPi);
        const double tol = rng.coin(0.1) ? kInf
                                         : fmin(dblMax, r * std::pow(10.0, rng.uniform(-6.0, 10.0)));
        const std::size_t in = detail::insideChordCount(r, sweep, tol);
        const std::size_t out = detail::outsideChordCount(r, sweep, tol);
        CHECK(in < detail::chordCountLimit && out < detail::chordCountLimit);
        // (An infinite tolerance takes any deviation, also one that overflows.)
        const double worstDev = fmax(detail::insideDeviation(r, sweep, in), detail::outsideDeviation(r, sweep, out));
        GUARANTEE("Q9.4 counts at radii up to DBL_MAX meet the tolerance", tol < kInf ? worstDev / tol : 0.0, 1.0);
        CHECK(detail::outsideDeviation(r, sweep, out) < kInf);      // tangent corners exist
        if (in > 1)
            CHECK(detail::insideDeviation(r, sweep, in - 1) * detail::chordMargin > tol);
        if (out > 1)
            CHECK(!(detail::outsideDeviation(r, sweep, out - 1) * detail::chordMargin <= tol) ||
                  !(detail::outsideDeviation(r, sweep, out - 1) < kInf));
    }
    // The reported cases: a subnormal bulge 2.7e-309 over a chord of 1 (radius 9.26e307,
    // sweep 1.08e-308, sagitta 1.35e-309) at 1e-3, and tolerances of DBL_MAX and infinity.
    CHECK(detail::insideChordCount(9.259e307, 1.08e-308, 1e-3) == 1);
    CHECK(detail::outsideChordCount(9.259e307, 1.08e-308, 1e-3) == 1);
    CHECK(detail::outsideChordCount(1.0, 0.1, dblMax) == 1);
    CHECK(detail::outsideChordCount(1.0, 0.1, kInf) == 1);
    CHECK(detail::insideChordCount(1.0, 0.1, kInf) == 1);
    CHECK(detail::outsideChordCount(1.0, kPi, kInf) == 2);
    CHECK(detail::outsideChordCount(1.0, 5.0, kInf) == 2);
    CHECK(detail::outsideChordCount(1.0, 2.0 * kPi, kInf) == 3);
    CHECK(detail::outsideChordCount(dblMax, 2.0 * kPi, kInf) == 3);
    CHECK(detail::insideDeviation(dblMax, 1e-300, 1) < 1e-200);   // 2 r s^2 without 2 r
    CHECK(detail::outsideDeviation(dblMax, 1e-300, 1) < 1e-200);
}

// Q3.7 the bulge of a part of an arc over a half turn, relative to itself. partBulge is
// tan(t atan b); near a quarter turn of the argument the tangent magnifies the rounding of
// the argument by 1 / (pi / 2 - t atan b), so it was good to 4 ulp of the sweep (Q3.6) but
// not of the bulge: the bulge of a part near a full turn was off by up to 4e-9 of itself.
// The reference is the cotangent of the complement (1 - t) pi / 2 + t atan(1 / b) in long
// double, with 1 - t exact.
void partBulges(Rng& rng, long count)
{
    const Real halfPi = kPiL / 2;
    for (long i = 0; i < count; ++i) {
        const double bulge = (rng.coin() ? 1.0 : -1.0) * std::pow(10.0, rng.uniform(0.0, 18.0));
        const double t = rng.coin(0.5) ? 1.0 - std::pow(10.0, rng.uniform(-15.0, -0.31)) : rng.uniform(0.5, 1.0);
        const Real ab = fabs(static_cast<Real>(bulge));
        const Real quarter = t * atan(ab);
        if (!(quarter > kPiL / 4))
            continue;
        const Real rest = (1 - static_cast<Real>(t)) * halfPi + t * atan(1 / ab);
        const Real ref = (bulge > 0 ? 1 : -1) / tan(rest);
        const double got = detail::partBulge(bulge, t);
        GUARANTEE("Q3.7 bulge of a part over a half turn [ulp of the bulge]",
                  static_cast<double>(fabs(got - ref)) / ulp(static_cast<double>(ref)), 8.0);
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 20000);
    Rng rng(args.seed);
    signedDistance(rng, 5 * args.count);
    pointsOnArcs(rng, args.count);
    boxes(rng, args.count);
    areaAndLength(rng, args.count);
    arcTermEverySize(rng, args.count);
    nearestPoints(rng, args.count);
    gaps(rng, args.count / 10);
    chordCounts(rng, args.count);
    partBulges(rng, args.count);
    return finish();
}
