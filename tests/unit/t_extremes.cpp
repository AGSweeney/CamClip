// CamClip v1. SPDX-License-Identifier: MIT
//
// Modules core, geom, measure and polyline at the edges of their ranges: the cases that an
// independent verification of these modules found. Each check is a regression test: it
// fails on code without the handling of its case.
//
//   X1  distSegSeg of two arcs finds a crossing with either arc first: a flat arc of a
//       radius up to Rmax crossed by a small arc near its end
//   X2  area of a polygon far from the origin: the polygon part is exact, rounded once,
//       whatever the vertex count and the distance from the origin (G11)
//   X3  arcTo with the centre on an end point: a half turn, by the bulge rule
//   X4  an eps under the floor M 2^-36 is raised to it
//   X5  halfBulge and arcTo for any finite bulge or centre
//   X6  length, bounds, area and the shape tests over the whole input domain (options.h):
//       exact at its edges and at every scale 2^-250 .. 2^250 that keeps
//       the shape inside it, refused beyond (X6.7); sd and distSegSeg of geom over the whole
//       range of doubles
//   X7  flatten with a tolerance under the coordinate grid: the grid is used
//   X8  splitArcs keeps its promise or fails as an allocation does
//   X9  bounds of an arc whose radius is beyond the doubles: finite, cut to the finite plane,
//       and a finite tolerance; a cut box moved out by 16 units of the uncut one.
//       These are the box of geom (pathBounds); the public bounds() gives the exact box
//       (pathBoundsExact) for a path inside the domain, finite and with both ends, and the
//       empty box for one outside it (X9.0)
//   X9.5 the radius cap where the radius or the cap eps 2^44 is beyond the doubles: an arc is
//       chorded exactly when its radius is above the cap, into the right number of chords
//       on the arc
//   X9.6 the extremes of arcs against long double: within 8 units of the largest coordinate of
//       the box (G11) in range, and inside a cut box
//   X9.7 normalizePath of arcs over half a turn whose apex is beyond the doubles: InvalidInput,
//       at once; otherwise Ok with finite vertices
//   X9.8 length of arcs up to the end of the range of doubles against long double: relative
//       1e-13 (G11), +inf beyond DBL_MAX, never NaN, by geom's pathLength; the public
//       length() refuses all of these paths (outside the domain) with 0
//   X9.9 area and orientation of loops whose arcs reach far beyond their vertices: the sign
//       of the bulge, relative 1e-13, +-inf beyond DBL_MAX, never NaN
//   X9.10 distPointSeg of a line by its short way equals closestOnSeg, bit for bit
//   X10 distSegSeg of an arc near a full turn (bulge 2^10 to 2^40) and a line or a small
//       arc whose first end is lexically smaller, near the origin and moved far: within
//       eps / 16 of the gap in long double and of the point distances

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <new>
#include <utility>
#include <vector>

#include "camclip/measure.h"
#include "camclip/options.h"
#include "camclip/polyline.h"
#include "camclip/types.h"
#include "check.h"
#include "real.h"
#include "core/pathops.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "geom/curve.h"
#include "geom/primdist.h"
#ifndef CAMCLIP_TEST_BEFORE_S1_FIXES
#include "geom/chords.h"
#endif

using namespace camclip;
using namespace camclip::test;

namespace {

using Real = camclip::test::RealX;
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

detail::Seg seg(Point a, Point b, double bulge)
{
    detail::Seg s;
    s.a = a;
    s.b = b;
    s.bulge = bulge;
    return s;
}

double relErr(double got, double want)
{
    if (got == want)
        return 0.0;
    return fabs(got - want) / fabs(want);
}

// The input domain (options.h), decided here on its own terms: every
// vertex within 2^250, and the half diagonal of the box (geom's exact box, in long double) in
// [2^-250, 2^250] for a path with an extent.
bool expectInDomain(const Path& path)
{
    for (const Vertex& v : path.v)
        if (!(fabs(v.p.x) <= 0x1p+250 && fabs(v.p.y) <= 0x1p+250))
            return false;
    if (path.v.size() < 2)
        return true;
    const Box b = detail::pathBounds(path);
    if (b.xmin == b.xmax && b.ymin == b.ymax)
        return true;
    const Real half = 0.5L * hypot(static_cast<Real>(b.xmax) - b.xmin, static_cast<Real>(b.ymax) - b.ymin);
    return half <= ldexp(1.0L, 250) && half >= ldexp(1.0L, -250);
}

// The answers of the measures for a path outside the domain: those of the empty path.
bool measuresRefused(const Path& p)
{
    Point c;
    double r = 0.0;
    const Box b = bounds(p);
    return length(p) == 0.0 && area(p) == 0.0 && b.empty() && !isConvex(p) && !isCounterClockwise(p) &&
           !isCircle(p, &c, &r) && orientedCounterClockwise(p).v.empty() && reversed(p).v.empty();
}

void section(const char* name)
{
    std::printf("%s\n", name);
    std::fflush(stdout);
}

// ------------------------------------------------------------------------------------- X1

void arcCrossings(Rng& rng, long count)
{
    // The case of the report: B crosses A 2.52e-8 of arc length before A's end.
    {
        const detail::Seg A = seg(pt(-0.79127050525389298, -7.8554328184043953e-05),
                                  pt(0.79127050525389298, -7.8554328184043953e-05), -9.927619905268753e-05);
        const detail::Seg B = seg(pt(0.77621426084996314, 0.083545274106419112),
                                  pt(0.87489430846485639, 0.014977664862120309), 1.0);
        GUARANTEE("X1.1 the reported crossing, flat arc first", detail::distSegSeg(A, B), 0.0);
        GUARANTEE("X1.1 the reported crossing, small arc first", detail::distSegSeg(B, A), 0.0);
    }
    // A flat arc A of radius R (10 to Rmax = 4096 for this box) and chord up to 2, and a small
    // arc B through a point of A at an arc length delta from one of its ends, at an angle.
    const double eps = ldexp(1.0, -32);
    long cases = 0;
    for (long i = 0; i < count; ++i) {
        const double R = std::exp(rng.uniform(std::log(10.0), std::log(4000.0)));
        const double L = rng.uniform(0.05, 1.0);                  // half the chord
        const double turn = rng.uniform(0.0, 2.0 * kPi);
        const double c = cos(turn), s = sin(turn);
        const Point a = pt(-L * c, -L * s), b = pt(L * c, L * s);
        const double bulgeA = (rng.coin() ? 1.0 : -1.0) * tan(0.5 * asin(L / R));
        const detail::Seg A = seg(a, b, bulgeA);
        const double len = detail::segLength(a, b, bulgeA);
        const double delta = std::exp(rng.uniform(std::log(1e-8), std::log(1e-2)));
        const double t = rng.coin() ? 1.0 - delta / len : delta / len;
        const Point X = detail::pointOnSeg(a, b, bulgeA, t);
        const double r2 = rng.uniform(0.01, 0.2);
        const double phi = rng.uniform(0.0, 2.0 * kPi);
        const Point C2 = pt(X.x + r2 * cos(phi), X.y + r2 * sin(phi));
        const double psi = phi + kPi;                              // X seen from C2
        const double before = rng.uniform(0.2, 1.2), after = rng.uniform(0.2, 1.2);
        Point ba = pt(C2.x + r2 * cos(psi - before), C2.y + r2 * sin(psi - before));
        Point bb = pt(C2.x + r2 * cos(psi + after), C2.y + r2 * sin(psi + after));
        double bulgeB = tan(0.25 * (before + after));
        if (rng.coin()) {
            std::swap(ba, bb);
            bulgeB = -bulgeB;
        }
        const detail::Seg B = seg(ba, bb, bulgeB);
        // B must pass from one side of A's circle to the other, well clear of rounding.
        const detail::Curve cvA = detail::makeCurve(a, b, bulgeA);
        const double sa = detail::sd(cvA, ba), sb = detail::sd(cvA, bb);
        if (!((sa > 1e-6 && sb < -1e-6) || (sa < -1e-6 && sb > 1e-6)))
            continue;
        ++cases;
        const double got = detail::distSegSeg(A, B), back = detail::distSegSeg(B, A);
        GUARANTEE("X1.2 flat arc crossed near its end: gap, flat arc first [eps]", got / eps, 0.0);
        GUARANTEE("X1.2 flat arc crossed near its end: gap, small arc first [eps]", back / eps, 0.0);
    }
    CHECK(cases > count / 2);
}

// ------------------------------------------------------------------------------------- X2

// The exact area of a loop whose coordinates all lie within a factor of 2 of one another
// (Sterbenz: every difference to vertex 0 is then exact), as a fan from vertex 0 summed in
// long double. Each term is a product of two exact differences, rounded to 64 bits; for a
// convex loop the terms have one sign, so the sum is within n 2^-64 of the area.
Real fanArea(const std::vector<Point>& p)
{
    Real sum = 0;
    for (std::size_t i = 1; i + 1 < p.size(); ++i) {
        const double ux = p[i].x - p[0].x, uy = p[i].y - p[0].y;
        const double vx = p[i + 1].x - p[0].x, vy = p[i + 1].y - p[0].y;
        CHECK(ux + p[0].x == p[i].x && vy + p[0].y == p[i + 1].y);      // exact differences
        sum += static_cast<Real>(ux) * vy - static_cast<Real>(uy) * vx;
    }
    return 0.5L * sum;
}

void farPolygons(Rng& rng)
{
    // The two triangles of the report.
    {
        const std::vector<Point> t1 = {pt(1000000.1, 1000000.3), pt(1000000.100104, 1000000.3000384801),
                                       pt(1000000.10002184, 1000000.300104)};
        const std::vector<Point> t2 = {pt(100000000.09999999, 100000000.3), pt(100000000.100107, 100000000.30003959),
                                       pt(100000000.10002246, 100000000.300107)};
        for (const std::vector<Point>* t : {&t1, &t2}) {
            const double want = static_cast<double>(fanArea(*t));
            GUARANTEE("X2.1 area of the reported triangles, relative [G11]",
                      relErr(area(polyline(*t, true)), want), 1e-13);
            GUARANTEE("X2.2 area of the reported triangles [ulp of the area]",
                      fabs(area(polyline(*t, true)) - want) / ulp(want), 2.0);
        }
    }
    // Convex loops of radius rho at a distance X from the origin, n vertices.
    const double rhos[] = {1e-4, 1e-2, 1.0};
    const double offsets[] = {1e6, 1e8, 1e10, 1e14};
    const int counts[] = {3, 4, 10, 100, 1000, 10000};
    for (double rho : rhos)
        for (double X : offsets)
            for (int n : counts) {
                for (int rep = 0; rep < 3; ++rep) {
                    std::vector<double> angles(static_cast<std::size_t>(n));
                    for (double& a : angles)
                        a = rng.uniform(0.0, 2.0 * kPi);
                    std::sort(angles.begin(), angles.end());
                    const double cx = X * rng.uniform(0.7, 1.3), cy = X * rng.uniform(0.7, 1.3);
                    std::vector<Point> p;
                    for (double a : angles)
                        p.push_back(pt(cx + rho * cos(a), cy + rho * sin(a)));
                    const Real exact = fanArea(p);
                    if (exact == 0)
                        continue;
                    const double got = area(polyline(p, true));
                    // The reference is within n 2^-64 relative; the library rounds once.
                    const double refSlack = static_cast<double>(n) * 5.5e-20;
                    GUARANTEE("X2.3 polygon far from the origin, relative [G11]",
                              relErr(got, static_cast<double>(exact)), 1e-13);
                    GUARANTEE("X2.4 polygon far from the origin: rounded once [ulp of the area]",
                              fabs(static_cast<double>((got - exact) / exact)) /
                                  (2.220446049250313e-16 + refSlack),
                              2.0);
                }
            }
}

// ------------------------------------------------------------------------------------- X3

void centreOnEnd()
{
    struct Case {
        Point centre;
        bool clockwise;
        double want;
    };
    const Case cases[] = {{pt(0, 0), false, 1.0},  {pt(2, 0), true, -1.0},  {pt(1e-300, 1e-300), false, 1.0},
                          {pt(0, 0), true, -1.0},  {pt(2, 0), false, 1.0},  {pt(2.0, -1e-300), true, -1.0},
                          {pt(1e-320, 0), false, 1.0}};
    for (const Case& c : cases) {
        Path p;
        p.moveTo(pt(0, 0));
        double mismatch = -1.0;
        p.arcTo(pt(2, 0), c.centre, c.clockwise, Tag(), &mismatch);
        CHECK_MSG(p.v[0].bulge == c.want, "X3.1 arcTo with the centre on an end point is a half turn");
        CHECK_NEAR(mismatch, 2.0, 1e-15);
        p.lineTo(pt(0, 0)).close();
        Path n;
        CHECK(detail::normalizePath(p, 0.0, n) == Status::Ok && n.v.size() == 2);
        GUARANTEE("X3.2 area of that half disc, relative", relErr(fabs(area(p)), 0.5 * kPi), 4.5e-16);
    }
}

// ------------------------------------------------------------------------------------- X4

void epsFloor(Rng& rng)
{
    // A flat arc of radius 100 over a chord of 2: the floor of its box (M = 2) is 2^-35 and
    // its cap 2^9, so it stays one arc. At the unraised 2^-40 the cap would be 16, and the arc
    // would be cut into about 1e5 chords.
    {
        Path p;
        p.moveTo(pt(-1, 0));
        p.bulgeTo(pt(1, 0), -tan(0.5 * asin(0.01)));
        p.lineTo(pt(-1, 0)).close();
        Path out;
        int chorded = -1;
        double used = 0.0;
        CHECK(detail::normalizePath(p, ldexp(1.0, -40), out, &chorded, &used) == Status::Ok);
        CHECK_MSG(used == minTolerance(bounds(p)) && used > ldexp(1.0, -40), "X4.1 eps raised to the floor");
        CHECK_MSG(chorded == 0 && out.v.size() == 2, "X4.1 the arc is kept");
    }
    // The case of the report, through the public function: a unit circle at 1e-14 (before:
    // 31 million vertices, so not run on the code before the change).
#ifndef CAMCLIP_TEST_BEFORE_S1_FIXES
    {
        const Path c = circle(pt(0, 0), 1.0);
        Path out;
        int chorded = -1;
        double used = 0.0;
        CHECK(detail::normalizePath(c, 1e-14, out, &chorded, &used) == Status::Ok);
        CHECK_MSG(used == minTolerance(bounds(c)) && chorded == 0 && out.v.size() == 2,
                  "X4.2 unit circle at 1e-14: two half arcs");
        CHECK(normalized(c, 1e-14).v.size() == 2);
    }
#endif
    // Random paths that hold big arcs, at tolerances from 2^-44 to 2^-28 of their scale: the
    // tolerance used is max(eps, floor), and the output is no larger than the cap of the
    // tolerance used allows.
    long raised = 0;
    for (int i = 0; i < 400; ++i) {
        const int e2 = rng.range(-20, 20);
        const double scale = ldexp(1.0, e2);
        Path p;
        p.moveTo(pt(-scale, 0));
        const double R = scale * std::exp(rng.uniform(std::log(2.0), std::log(1e5)));
        p.bulgeTo(pt(scale, 0), tan(0.5 * asin(scale / R)));
        p.bulgeTo(pt(0, scale), rng.uniform(-1, 1));
        p.close();
        const double eps = scale * ldexp(1.0, rng.range(-44, -28));
        Path out;
        int chorded = 0;
        double used = 0.0;
        CHECK(detail::normalizePath(p, eps, out, &chorded, &used) == Status::Ok);
        const double floor = minTolerance(bounds(p));
        raised += eps < floor;
        CHECK_MSG(used == fmax(eps, floor), "X4.3 eps used is max(eps, floor)");
        GUARANTEE("X4.3 vertices after normalising at or above the floor [of 2 sqrt(M / floor) + 8]",
                  static_cast<double>(out.v.size()), 2.0 * sqrt(ldexp(1.0, 36)) + 8.0);
    }
    CHECK(raised > 50);
}

// ------------------------------------------------------------------------------------- X5

void hugeBulges(Rng& rng)
{
    // halfBulge against tan(atan(b) / 2) in long double, for |b| from 1e-300 to 1e300.
    for (int k = -300; k <= 300; ++k) {
        for (double m : {1.0, 3.7, 9.9}) {
            const double b = m * std::pow(10.0, k);
            if (!isfinite(b))
                continue;
            for (double sign : {1.0, -1.0}) {
                const double got = detail::halfBulge(sign * b);
                const Real want = tan(atan(static_cast<Real>(sign * b)) / 2);
                GUARANTEE("X5.1 halfBulge for any bulge, relative [ulp]",
                          relErr(got, static_cast<double>(want)) / 2.220446049250313e-16, 4.0);
            }
        }
    }
    CHECK(detail::halfBulge(1e155) > 0.99999 && detail::halfBulge(-1e200) < -0.99999);
    // A near full circle of bulge 1e200 over a chord of 1 is two arcs of a circle of radius
    // 2.5e199, not two lines.
    {
        Path p;
        p.moveTo(pt(0, 0));
        p.bulgeTo(pt(1, 0), 1e200);
        p.lineTo(pt(0, 0)).close();
        Path out;
        // eps 1 is raised to the floor of the box (about 1e188), so the closing line of
        // length 1 is welded away and the two half arcs make the circle.
        double used = 0.0;
        CHECK(detail::normalizePath(p, 1.0, out, nullptr, &used) == Status::Ok);
        CHECK_MSG(out.v.size() == 2 && fabs(out.v[0].bulge - 1.0) < 1e-15 &&
                      fabs(out.v[1].bulge - 1.0) < 1e-15 && used > 1e180,
                  "X5.2 bulge 1e200 splits into two half arcs");
        GUARANTEE("X5.2 the apex of bulge 1e200 is 5e199 from the chord, relative",
                  out.v.size() == 2 ? relErr(out.v[1].p.y, -5e199) : 1.0, 4.5e-16);
    }
    // arcTo with a centre far from the chord: the bulge is finite where it can be, and that
    // of the bulge rule to the last places (reference in long double, which holds the squares).
    {
        Path p;
        p.moveTo(pt(0, 0));
        p.arcTo(pt(2, 0), pt(1, -1e200), false);
        GUARANTEE("X5.3 arcTo with the centre at 1e200: bulge 2e200, relative",
                  isfinite(p.v[0].bulge) ? relErr(p.v[0].bulge, 2e200) : 1.0, 1e-15);
        Path q;
        q.moveTo(pt(0, 0));
        q.arcTo(pt(2, 0), pt(1, -1e200), true);
        GUARANTEE("X5.3 arcTo with the centre at 1e200, minor: bulge -5e-201, relative",
                  relErr(q.v[0].bulge, -5e-201), 1e-15);
    }
    for (int i = 0; i < 20000; ++i) {
        const Point a = pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
        const Point b = pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
        const double h = 0.5 * hypot(b.x - a.x, b.y - a.y);
        if (h < 1e-3)
            continue;
        // The far form starts at 2^60 h; the band 2^50 to 2^70 crosses it.
        const double dExp = i % 4 == 0 ? rng.uniform(50.0, 70.0) : rng.uniform(1.0, 1000.0);
        const double dist = ldexp(h, static_cast<int>(dExp)) * rng.uniform(1.0, 2.0);
        const double ang = rng.uniform(0.0, 2.0 * kPi);
        const Point m = pt(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
        const Point centre = pt(m.x + dist * cos(ang), m.y + dist * sin(ang));
        if (!isfinite(centre.x) || !isfinite(centre.y))
            continue;
        const bool cw = rng.coin();
        Path p;
        p.moveTo(a);
        p.arcTo(b, centre, cw);
        const double got = p.v[0].bulge;
        const Real ax = a.x, ay = a.y, bx = b.x, by = b.y, cx = centre.x, cy = centre.y;
        const Real hl = 0.5L * hypot(bx - ax, by - ay);
        const Real r = 0.5L * (hypot(cx - ax, cy - ay) + hypot(cx - bx, cy - by));
        const Real q = sqrt((r - hl) * (r + hl));
        const Real side = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);     // > 0: on the left
        const bool minor = cw ? side <= 0 : side >= 0;
        Real want = minor ? hl / (r + q) : (r + q) / hl;
        if (cw)
            want = -want;
        if (!(fabs(want) < static_cast<Real>(std::numeric_limits<double>::max())) ||
            fabs(want) < static_cast<Real>(std::numeric_limits<double>::min()))
            continue;                            // not a normal double
        GUARANTEE("X5.4 arcTo with a far centre: bulge, relative [ulp]",
                  isfinite(got) ? relErr(got, static_cast<double>(want)) / 2.220446049250313e-16 : 1e300,
                  16.0);
    }
}

// ------------------------------------------------------------------------------------- X6

void wholeRange()
{
    // X6.1 at the edges of the domain: a 3-4-5 rectangle with a half diagonal of 1.25 2^-250
    // and one with its far corner at 2^250, circles of radius 2^-249 and 2^249 (half diagonals
    // 2^-248.5 and 2^249.5); just beyond, refused (the circle of radius 2^-251 has a half
    // diagonal of 0.71 2^-250, that of 2^250 one of 1.41 2^250).
    {
        const double lo = 0x1p-251, hi = 0x1p+248;
        CHECK_MSG(length(rect(0, 0, 3 * lo, 4 * lo)) == 14 * lo, "X6.1 length at the lower edge");
        CHECK_MSG(length(rect(0, 0, 3 * hi, 4 * hi)) == 14 * hi, "X6.1 length at the upper edge");
        CHECK_MSG(area(rect(0, 0, 3 * lo, 4 * lo)) == 12 * lo * lo, "X6.1 area at the lower edge");
        CHECK_MSG(area(rect(0, 0, 3 * hi, 4 * hi)) == 12 * hi * hi, "X6.1 area at the upper edge");
        CHECK_MSG(bounds(circle(pt(0, 0), 0x1p+249)).xmax == 0x1p+249, "X6.1 bounds at the upper edge");
        CHECK_MSG(bounds(circle(pt(0, 0), 0x1p-249)).ymin == -0x1p-249, "X6.1 bounds at the lower edge");
        CHECK_MSG(isConvex(circle(pt(0, 0), 0x1p-249)), "X6.1 a circle of radius 2^-249 is convex");
        CHECK_MSG(isConvex(circle(pt(0, 0), 0x1p+249)), "X6.1 a circle of radius 2^249 is convex");
        CHECK_MSG(measuresRefused(circle(pt(0, 0), 0x1p-251)), "X6.1 a circle of radius 2^-251 is refused");
        CHECK_MSG(measuresRefused(circle(pt(0, 0), 0x1p+250)), "X6.1 a circle of radius 2^250 is refused");
        CHECK_MSG(measuresRefused(rect(0, 0, 3 * lo, 2 * lo)), "X6.1 a rectangle of half diagonal 0.9 2^-250 is refused");
        CHECK_MSG(measuresRefused(rect(0, 0, 3e-170, 4e-170)), "X6.1 a rectangle at 1e-170 is refused");
        CHECK_MSG(measuresRefused(rect(0, 0, 3e160, 4e160)), "X6.1 a rectangle at 1e160 is refused");
        CHECK_MSG(measuresRefused(circle(pt(0, 0), 1e200)) && measuresRefused(circle(pt(0, 0), 1e-200)),
                  "X6.1 circles of radius 1e200 and 1e-200 are refused");
    }
    {
        const detail::Curve line = detail::makeCurve(pt(0, 0), pt(1e155, 0), 0.0);
        CHECK_MSG(detail::sd(line, pt(2e155, 1e154)) == -1e154, "X6.1 sd from a line at 1e155");
        const detail::Curve tiny = detail::makeCurve(pt(0, 0), pt(1e-160, 0), 0.5);
        GUARANTEE("X6.2 tangent of a curve over a chord of 1e-160 is a unit vector",
                  fabs(hypot(tiny.t.x, tiny.t.y) - 1.0), 4.5e-16);
        const detail::Curve big = detail::makeCurve(pt(0, 0), pt(2e200, 0), 1.0);
        GUARANTEE("X6.2 sd from a half circle of radius 1e200, relative (positive outside)",
                  relErr(detail::sd(big, pt(1e200, -3e200)), 2e200), 4.5e-16);
        GUARANTEE("X6.2 sd from a half circle of radius 1e200, relative (positive outside)",
                  relErr(detail::sd(big, pt(1e200, -0.5e200)), -0.5e200), 4.5e-16);
    }
    // A shape with lines, quarter arcs and a flat arc, scaled by 2^k: every measure scales
    // with it, and the shape tests do not change.
    Path base = roundedRect(pt(3, 2), 2.0, 1.0, 0.5);
    const double baseArea = area(base), baseLength = length(base);
    const Box baseBox = bounds(base);
    Path shape;
    shape.moveTo(pt(-1, 0));
    shape.bulgeTo(pt(1, 0), 1e-3);
    shape.bulgeTo(pt(0, 2), 0.3);
    shape.close();
    const double shapeArea = area(shape);
    Path dented = shape;
    dented.v[0].bulge = -0.3;                    // the first side bends inwards
    const Path ring = circle(pt(5, -2), 3.0);
    // Every 25th exponent over the whole range of doubles, and every one near the edges of the
    // domain for these shapes: inside it the measures scale exactly, beyond it they are refused.
    std::vector<int> ks;
    for (int k = -1000; k <= 1000; k += 25)
        ks.push_back(k);
    for (int k = -256; k <= -246; ++k)
        ks.push_back(k);
    for (int k = 242; k <= 252; ++k)
        ks.push_back(k);
    long inside = 0, refusedOk = 0, refusedBad = 0, lowest = 1000, highest = -1000;
    for (int k : ks) {
        const Path s = scalePow2(base, k);
        const double f = ldexp(1.0, k);
        // The segment distances of geom hold over the whole range of doubles (below).
        const detail::Seg l1 = detail::Seg{pt(0, 0), pt(4 * f, 0), 0.0};
        const detail::Seg l2 = detail::Seg{pt(f, 3 * f), pt(9 * f, 3 * f), 0.0};
        const detail::Seg a1 = detail::Seg{pt(0, 4 * f), pt(4 * f, 4 * f), 0.25};    // apex (2, 3.5) f
        GUARANTEE("X6.6 gap of two scaled lines, relative [ulp]",
                  relErr(detail::distSegSeg(l1, l2), 3.0 * f) / 2.220446049250313e-16, 4.0);
        GUARANTEE("X6.6 gap of a scaled line and arc, relative [ulp]",
                  relErr(detail::distSegSeg(l2, a1), 0.5 * f) / 2.220446049250313e-16, 8.0);
        const Path sShape = scalePow2(shape, k), sDented = scalePow2(dented, k), sRing = scalePow2(ring, k);
        if (!expectInDomain(s) || !expectInDomain(sShape) || !expectInDomain(sDented) || !expectInDomain(sRing)) {
            // Refused, each path outside the domain on its own.
            bool ok = true;
            for (const Path* q : {&s, &sShape, &sDented, &sRing})
                if (!expectInDomain(*q))
                    ok = ok && measuresRefused(*q);
            if (ok)
                ++refusedOk;
            else
                ++refusedBad;
            continue;
        }
        ++inside;
        lowest = std::min(lowest, static_cast<long>(k));
        highest = std::max(highest, static_cast<long>(k));
        GUARANTEE("X6.3 length of a scaled shape, relative [ulp]",
                  relErr(length(s), baseLength * f) / 2.220446049250313e-16, 4.0);
        const Box b = bounds(s);
        GUARANTEE("X6.3 bounds of a scaled shape, relative [ulp]",
                  fmax(fmax(relErr(b.xmin, baseBox.xmin * f), relErr(b.xmax, baseBox.xmax * f)),
                            fmax(relErr(b.ymin, baseBox.ymin * f), relErr(b.ymax, baseBox.ymax * f))) /
                      2.220446049250313e-16,
                  4.0);
        CHECK_MSG(isConvex(s) && isCounterClockwise(s) && !isCircle(s), "X6.4 shape tests of a scaled shape");
        CHECK_MSG(!isConvex(scalePow2(dented, k)) && isConvex(scalePow2(shape, k)) &&
                      isConvex(scalePow2(reversed(shape), k)),
                  "X6.4 isConvex of a scaled shape");
        Point c;
        double r = 0.0;
        CHECK_MSG(isCircle(scalePow2(ring, k), &c, &r) && relErr(r, 3.0 * f) < 1e-15 &&
                      relErr(c.x, 5.0 * f) < 1e-15 && relErr(c.y, -2.0 * f) < 1e-15,
                  "X6.4 isCircle of a scaled circle");
        // These shapes are fat (area about M^2), so their areas are normal doubles at every scale
        // of the domain; thin loops, whose areas are not, are D8 of t_domain.
        GUARANTEE("X6.5 area of a scaled shape, relative [ulp]",
                  relErr(area(s), baseArea * f * f) / 2.220446049250313e-16, 4.0);
        GUARANTEE("X6.5 area of a scaled shape, relative [ulp]",
                  relErr(area(sShape), shapeArea * f * f) / 2.220446049250313e-16, 4.0);
    }
    std::printf("X6: %ld scales inside the domain (2^%ld .. 2^%ld), %ld refused beyond it\n", inside, lowest,
                highest, refusedOk + refusedBad);
    CHECK(lowest <= -248 && highest >= 245 && refusedOk > 0);
    GUARANTEE("X6.7 shapes outside the domain not refused", static_cast<double>(refusedBad), 0.0);
}

// ------------------------------------------------------------------------------------- X7

#ifndef CAMCLIP_TEST_BEFORE_S1_FIXES
// Distance of p from the circle of the arc from (-h, 0) to (h, 0) with the given bulge,
// positive outside, in long double in the frame of the chord: the centre is at (0, k), on
// the left of the chord, k = h (1 - b^2) / (2 b), and R^2 - k^2 = h^2, so
// |p - centre|^2 - R^2 = x^2 + y^2 - 2 y k - h^2 without cancellation of R.
Real outsideOfFlatArc(Point p, double h, double bulge)
{
    const Real b = bulge, hl = h;
    const Real k = hl * (1 - b * b) / (2 * b);
    const Real R = hl * (1 + b * b) / (2 * fabs(b));
    const Real x = p.x, y = p.y;
    const Real f = x * x + y * y - 2 * y * k - hl * hl;
    return f / (sqrt(x * x + (y - k) * (y - k)) + R);
}

void gridTolerances()
{
    CHECK(detail::gridTolerance(1e-300, 1.0) == ldexp(1.0, -53));
    CHECK(detail::gridTolerance(1e-3, 1.0) == 1e-3);
    // At the grid tolerance no arc reaches the chord count limit: a half circle and a near full
    // circle at the origin and far from it, flat arcs of every radius.
    double worst = 0.0;
    for (double r : {1e-6, 1.0, 1e6, 1e12}) {
        for (double bulge : {1.0, 1e3, 1e8, 0.3, 1e-3, 1e-6, 1e-9}) {
            for (double off : {0.0, 1.0, 1e3}) {
                const Point a = pt(off * r - r, off * r), b = pt(off * r + r, off * r);
                const Box box = detail::segBounds(a, b, bulge);
                const double maxCoord = fmax(fmax(fabs(box.xmin), fabs(box.xmax)),
                                                  fmax(fabs(box.ymin), fabs(box.ymax)));
                const double tol = detail::gridTolerance(1e-300, maxCoord);
                const double radius = detail::arcRadius(a, b, bulge);
                const double sweep = fabs(detail::sweepOfBulge(bulge));
                worst = fmax(worst, static_cast<double>(detail::insideChordCount(radius, sweep, tol)));
                worst = fmax(worst, static_cast<double>(detail::outsideChordCount(radius, sweep, tol)));
            }
        }
    }
    GUARANTEE("X7.1 chords per arc at the grid tolerance [of 2^28]", worst / ldexp(1.0, 28), 1.0);
    // flatten of a flat arc (chord 1, bulge 1e-6, radius 2.5e5) at a tolerance of 1e-300: the
    // grid 2^-53 of its largest coordinate (0.5) is used, the count is that of the grid, and
    // the polygon is within it on the side asked.
    const double h = 0.5, bulge = 1e-6;
    Path path;
    path.moveTo(pt(-h, 0));
    path.bulgeTo(pt(h, 0), bulge);
    const double grid = detail::gridTolerance(1e-300, h);
    const double allowance = 4.0 * ulp(h);
    for (ChordSide side : {ChordSide::Inside, ChordSide::Outside, ChordSide::Centred}) {
        const std::vector<Point> pts = flatten(path, 1e-300, side);
        const std::vector<Point> atGrid = flatten(path, grid, side);
        CHECK_MSG(pts.size() == atGrid.size() && pts.size() < 1000000, "X7.2 flatten under the grid uses the grid");
        Real out = 0, in = 0;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            const Real d = outsideOfFlatArc(pts[i], h, bulge);
            out = fmax(out, d);
            in = fmax(in, -d);
            if (i + 1 < pts.size()) {
                // The middle of the chord: the farthest point of it from the circle.
                const Point m = pt(0.5 * (pts[i].x + pts[i + 1].x), 0.5 * (pts[i].y + pts[i + 1].y));
                const Real dm = outsideOfFlatArc(m, h, bulge);
                out = fmax(out, dm);
                in = fmax(in, -dm);
            }
        }
        const double outBound = side == ChordSide::Inside ? allowance : grid + allowance;
        const double inBound = side == ChordSide::Outside ? allowance : grid + allowance;
        GUARANTEE("X7.3 flatten under the grid: outwards [grid + 4 ulp]", static_cast<double>(out), outBound);
        GUARANTEE("X7.3 flatten under the grid: inwards [grid + 4 ulp]", static_cast<double>(in), inBound);
    }
}
#endif

// ------------------------------------------------------------------------------------- X8

void splitLimits()
{
    const Path c = circle(pt(0, 0), 1.0);
#ifndef CAMCLIP_TEST_BEFORE_S1_FIXES             // before: 2^31 vertices were attempted
    bool threw = false;
    try {
        (void)splitArcs(c, 1e-300);
    } catch (const std::bad_alloc&) {
        threw = true;
    }
    CHECK_MSG(threw, "X8.1 splitArcs into an unstorable count fails as an allocation");
#endif
    const double maxSweep = 1e-4;
    const Path s = splitArcs(c, maxSweep);
    double worst = 0.0;
    for (std::size_t i = 0; i < s.segmentCount(); ++i)
        worst = fmax(worst, fabs(detail::sweepOfBulge(s.v[i].bulge)) / maxSweep);
    GUARANTEE("X8.2 splitArcs: no arc over maxSweep [of maxSweep]", worst, 1.0);
    const std::size_t want = 2 * static_cast<std::size_t>(ceil(kPi / maxSweep));
    CHECK(s.v.size() >= want && s.v.size() <= want + 2);
}

// X9. The box of an arc of finite ends and finite bulge whose radius is
// beyond the doubles: every side finite (cut to the finite plane), the ends inside it, every
// finite point of the arc inside it, and the tolerance and floor of the box finite and
// positive. Where nothing is beyond the doubles the box is that of the arc scaled down by a
// power of two, scaled back, bit for bit (G14), and cut to +-DBL_MAX where that overflows.
double clampToFinite(double x)
{
    const double big = std::numeric_limits<double>::max();
    return x > big ? big : (x < -big ? -big : x);
}

void finiteBounds(Rng& rng)
{
    long notFinite = 0, endsOutside = 0, pointsOutside = 0, badTolerance = 0, cases = 0, points = 0;
    long scaleBad = 0, scaleCases = 0, clamped = 0, publicIn = 0, publicBad = 0;
    for (int i = 0; i < 20000; ++i) {
        // Ends anywhere from 2^-1000 to 2^1023, chords from tiny to the whole range, bulges of
        // either sign from 1e-300 to DBL_MAX.
        const int ea = rng.range(-1000, 1023);
        const double sa = ldexp(1.0, ea);
        Point a = pt(rng.uniform(-1, 1) * sa, rng.uniform(-1, 1) * sa);
        const int ec = rng.range(-60, 4);
        Point b = pt(a.x + rng.uniform(-1, 1) * ldexp(sa, ec), a.y + rng.uniform(-1, 1) * ldexp(sa, ec));
        if (rng.coin(0.2))
            b = pt(rng.uniform(-1, 1) * std::numeric_limits<double>::max(), rng.uniform(-1, 1) * std::numeric_limits<double>::max());
        if (!isfinite(b.x) || !isfinite(b.y) || (a.x == b.x && a.y == b.y))
            continue;
        const double mag = std::pow(10.0, rng.uniform(-300.0, 308.0));
        const double bulge = (rng.coin() ? 1.0 : -1.0) * (isfinite(mag) ? mag : 1e308);
        Path p;
        p.v.push_back(Vertex{a, bulge, Tag()});
        p.v.push_back(Vertex{b, 0.0, Tag()});
        p.closed = false;
        ++cases;
        const Box box = detail::pathBounds(p);
        {
            const Box pub = bounds(p);
            const bool in = expectInDomain(p);
            publicIn += in ? 1 : 0;
            // Inside the domain the public box is the exact box (measure.h: exact, arc extremes
            // included): detail::pathBoundsExact, finite, with both ends.
            // Not geom's rounded box (pathBounds), which is not exact.
            const Box ex = detail::pathBoundsExact(p);
            const bool exactOk = pub.xmin == ex.xmin && pub.xmax == ex.xmax && pub.ymin == ex.ymin && pub.ymax == ex.ymax &&
                                 isfinite(pub.xmin) && isfinite(pub.xmax) && isfinite(pub.ymin) &&
                                 isfinite(pub.ymax) && pub.xmin <= std::min(a.x, b.x) && pub.xmax >= std::max(a.x, b.x) &&
                                 pub.ymin <= std::min(a.y, b.y) && pub.ymax >= std::max(a.y, b.y);
            if (in ? !exactOk : !pub.empty())
                ++publicBad;
        }
        if (!(isfinite(box.xmin) && isfinite(box.xmax) && isfinite(box.ymin) && isfinite(box.ymax))) {
            if (notFinite < 3)
                std::printf("X9.1 not finite: a (%.17g, %.17g) b (%.17g, %.17g) bulge %.17g: box %g %g %g %g\n", a.x, a.y,
                            b.x, b.y, bulge, box.xmin, box.ymin, box.xmax, box.ymax);
            ++notFinite;
        }
        if (!(box.xmin <= std::min(a.x, b.x) && box.xmax >= std::max(a.x, b.x) && box.ymin <= std::min(a.y, b.y) &&
              box.ymax >= std::max(a.y, b.y)))
            ++endsOutside;
        const double eps = tolerance(box), least = minTolerance(box);
        if (!(eps > 0.0 && isfinite(eps) && least > 0.0 && isfinite(least)))
            ++badTolerance;
        if (box.xmax == std::numeric_limits<double>::max() || box.xmin == -std::numeric_limits<double>::max() ||
            box.ymax == std::numeric_limits<double>::max() || box.ymin == -std::numeric_limits<double>::max())
            ++clamped;
        // Points of the arc, placed in the frame of a scaled by 2^-s (exact) and moved back;
        // those that are finite must lie in the box, to 8 units in the last place.
        const int s = std::max(ilogb(std::max(fmax(fabs(a.x), fabs(a.y)),
                                                   fmax(fabs(b.x), fabs(b.y)))) + 1,
                               ilogb(fmax(fabs(0.5 * b.x - 0.5 * a.x), fabs(0.5 * b.y - 0.5 * a.y))) +
                                   std::max(0, ilogb(fabs(bulge))) - 990);
        const Point sa2 = pt(ldexp(a.x, -s), ldexp(a.y, -s));
        const Point sb2 = pt(ldexp(b.x, -s), ldexp(b.y, -s));
        for (int k = 1; k < 16; ++k) {
            const Point q = detail::pointOnSeg(sa2, sb2, bulge, k / 16.0);
            const Point w = pt(ldexp(q.x, s), ldexp(q.y, s));
            if (!isfinite(w.x) || !isfinite(w.y))
                continue;
            ++points;
            const double ux = 8.0 * ldexp(1.0, ilogb(fmax(fabs(w.x), 1e-300)) - 52);
            const double uy = 8.0 * ldexp(1.0, ilogb(fmax(fabs(w.y), 1e-300)) - 52);
            if (w.x < box.xmin - ux || w.x > box.xmax + ux || w.y < box.ymin - uy || w.y > box.ymax + uy)
                ++pointsOutside;
        }
    }
    // Exact scaling: an arc with ends near 1 and a bulge up to 2^990, scaled by 2^k up to the
    // top of the range.
    for (int i = 0; i < 4000; ++i) {
        const Point a = pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
        const Point b = pt(rng.uniform(-1, 1), rng.uniform(-1, 1));
        const double bulge = (rng.coin() ? 1.0 : -1.0) * std::pow(10.0, rng.uniform(-6.0, 290.0));
        Path p;
        p.v.push_back(Vertex{a, bulge, Tag()});
        p.v.push_back(Vertex{b, 0.0, Tag()});
        const Box unit = detail::pathBounds(p);
        const double unitLargest = fmax(fmax(fabs(unit.xmin), fabs(unit.xmax)),
                                             fmax(fabs(unit.ymin), fabs(unit.ymax)));
        for (int k : {1, 100, 500, 900, 990, 1000, 1010, 1020, 1022}) {
            Path q = p;
            for (Vertex& v : q.v)
                v.p = pt(ldexp(v.p.x, k), ldexp(v.p.y, k));
            const Box got = detail::pathBounds(q);
            ++scaleCases;
            // A box that reaches beyond the doubles is cut, and its finite sides are moved out
            // by 16 units in the last place of its largest coordinate, 2^(e + k - 48) for the
            // exponent e of that of the box at scale 1: exact, a power of two.
            const double big = std::numeric_limits<double>::max();
            const double sx0 = ldexp(unit.xmin, k), sx1 = ldexp(unit.xmax, k);
            const double sy0 = ldexp(unit.ymin, k), sy1 = ldexp(unit.ymax, k);
            const bool cut = !(sx0 >= -big && sx1 <= big && sy0 >= -big && sy1 <= big);
            const double margin = cut ? ldexp(1.0, ilogb(unitLargest) + k - 48) : 0.0;
            if (got.xmin != clampToFinite(sx0 - margin) || got.xmax != clampToFinite(sx1 + margin) ||
                got.ymin != clampToFinite(sy0 - margin) || got.ymax != clampToFinite(sy1 + margin)) {
                if (scaleBad < 3)
                    std::printf("X9.4 2^%d: a (%.17g, %.17g) b (%.17g, %.17g) bulge %.17g: box %.17g %.17g %.17g %.17g, "
                                "unit %.17g %.17g %.17g %.17g\n", k, a.x, a.y, b.x, b.y, bulge, got.xmin, got.ymin, got.xmax,
                                got.ymax, unit.xmin, unit.ymin, unit.xmax, unit.ymax);
                ++scaleBad;
            }
        }
    }
    std::printf("X9: %ld arcs (%ld boxes cut to the finite plane), %ld finite points of them; %ld scaled arcs\n",
                cases, clamped, points, scaleCases);
    CHECK(clamped > 0 && points > 0);
    GUARANTEE("X9.1 boxes with a side that is not finite", static_cast<double>(notFinite), 0.0);
    GUARANTEE("X9.1 boxes without both ends", static_cast<double>(endsOutside), 0.0);
    GUARANTEE("X9.2 finite arc points outside the box", static_cast<double>(pointsOutside), 0.0);
    GUARANTEE("X9.3 boxes whose eps or floor is not finite and > 0", static_cast<double>(badTolerance), 0.0);
    GUARANTEE("X9.4 boxes of 2^k-scaled arcs not 2^k x the box", static_cast<double>(scaleBad), 0.0);
    std::printf("X9.0: %ld of the arcs inside the domain\n", publicIn);
    CHECK(publicIn > 0);
    GUARANTEE("X9.0 public bounds not the exact box (finite, with the ends) inside the domain, or not empty outside", static_cast<double>(publicBad), 0.0);

    // A near full circle of radius beyond the doubles. Outside the domain:
    // the public box is empty, geom's is finite.
    Path big;
    big.v.push_back(Vertex{pt(0.0, 0.0), 1e300, Tag()});
    big.v.push_back(Vertex{pt(1e12, 0.0), 0.0, Tag()});
    CHECK(bounds(big).empty());
    const Box bb = detail::pathBounds(big);
    CHECK(isfinite(bb.xmin) && isfinite(bb.xmax) && isfinite(bb.ymin) && isfinite(bb.ymax));
    CHECK(tolerance(bb) > 0.0 && isfinite(tolerance(bb)));
}


// X9.5: the radius cap where the radius or the cap is beyond the doubles. Arcs over
// chords of 2^1000 to 2^1024, moved and turned, with bulges 2^-1 to 2^-60 of either sign, so
// that eps of their box runs up to 2^992 and the cap eps 2^44 up to 2^1036, past DBL_MAX, and
// the radius up to 2^1083. normalizePath at the automatic eps against a reference in long
// double (whose exponent range holds all of it): an arc with a sagitta of eps or more is
// chorded exactly when its radius is above eps 2^44 (ties within 2^-40 skipped); a kept arc
// keeps its bulge; the vertices of a chorded arc lie on the arc within eps / 16, every chord
// has a sagitta of at most eps / 2, and there are at most twice as many chords as that needs
// plus 2.
void radiusCapBeyond(Rng& rng)
{
    using Real = camclip::test::RealX;
    long cases = 0, chordedCases = 0, keptBeyond = 0, wrongDecision = 0, offArc = 0, deepChord = 0, tooMany = 0;
    long beyondCap = 0;
    double worstOff = 0.0, worstSagitta = 0.0;
    for (int ce = 1000; ce <= 1024; ++ce) {
        for (int be = 1; be <= 60; ++be) {
            for (int variant = 0; variant < 4; ++variant) {
                const double half = ldexp(rng.uniform(0.5, 1.0), ce - 1);    // half the chord
                const double ang = variant == 0 ? 0.0 : rng.uniform(0, 6.283185307179586);
                const double room = ldexp(1.0, 1023) - half;                  // keep it finite
                const double cx = variant < 2 ? 0.0 : rng.uniform(-0.5, 0.5) * room;
                const double cy = variant < 2 ? 0.0 : rng.uniform(-0.5, 0.5) * room;
                const Point a = pt(cx - half * cos(ang), cy - half * sin(ang));
                const Point b = pt(cx + half * cos(ang), cy + half * sin(ang));
                const double bulge = (rng.coin() ? 1.0 : -1.0) * ldexp(rng.uniform(1.0, 2.0), -be);
                Path p;
                p.v.push_back(Vertex{a, bulge, Tag()});
                p.v.push_back(Vertex{b, 0.0, Tag()});
                Path out;
                int chorded = 0;
                double eps = 0.0;
                if (detail::normalizePath(p, 0.0, out, &chorded, &eps) != Status::Ok || out.v.size() < 2) {
                    ++wrongDecision;
                    continue;
                }
                ++cases;
                const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
                const Real chord = sqrt(dx * dx + dy * dy);
                const Real B = bulge;
                const Real radius = chord * (1 + B * B) / (4 * fabs(B));
                const Real sagitta = 0.5L * fabs(B) * chord;
                const Real cap = ldexp(static_cast<Real>(eps), 44);
                if (sagitta < 2 * static_cast<Real>(eps) || fabs(radius / cap - 1) < 0x1p-40L)
                    continue;                              // a line, or a tie with the cap
                if (cap > static_cast<Real>(std::numeric_limits<double>::max()))
                    ++beyondCap;
                const bool want = radius > cap;
                if (want != (chorded == 1))
                    ++wrongDecision;
                if (!want) {
                    if (radius > static_cast<Real>(std::numeric_limits<double>::max()))
                        ++keptBeyond;
                    if (out.v.size() != 2 || out.v[0].bulge != bulge)
                        ++wrongDecision;
                    continue;
                }
                ++chordedCases;
                // In the frame of the chord: u along it from its middle, w towards the apex (the
                // chord middle moved by the sagitta to the right of a counter-clockwise arc,
                // arcApex). The arc is w(u) = S - u^2 / (r + sqrt(r^2 - u^2)), without the
                // cancellation of a distance from a centre 2^1083 away. The arc is flat (its
                // radius is above 2^44 eps), so the offset in w is its distance.
                const Real mx = 0.5L * (static_cast<Real>(a.x) + b.x), my = 0.5L * (static_cast<Real>(a.y) + b.y);
                const Real tx = dx / chord, ty = dy / chord;
                const Real nx = (B > 0 ? 1 : -1) * ty, ny = -(B > 0 ? 1 : -1) * tx;    // towards the apex
                const double e = eps;
                for (const Vertex& v : out.v) {
                    const Real qx = v.p.x - mx, qy = v.p.y - my;
                    const Real u = qx * tx + qy * ty, w = qx * nx + qy * ny;
                    const Real onArc = sagitta - u * u / (radius + sqrt(radius * radius - u * u));
                    const double off = static_cast<double>(fabs(w - onArc)) / e;
                    worstOff = std::max(worstOff, off);
                    if (off > 1.0 / 16.0)
                        ++offArc;
                }
                for (std::size_t i = 0; i + 1 < out.v.size(); ++i) {
                    const Real lx = static_cast<Real>(out.v[i + 1].p.x) - out.v[i].p.x;
                    const Real ly = static_cast<Real>(out.v[i + 1].p.y) - out.v[i].p.y;
                    const Real len2 = lx * lx + ly * ly;
                    const Real s = len2 / (4 * (radius + sqrt(radius * radius - 0.25L * len2)));
                    worstSagitta = std::max(worstSagitta, static_cast<double>(s) / e);
                    if (s > 0.5L * e)
                        ++deepChord;
                }
                const Real sweep = 4 * atan(fabs(B));
                const Real need = ceil(sweep / (4 * asin(sqrt(0.5L * e / (2 * radius)))));
                if (static_cast<Real>(out.v.size() - 1) > 2 * need + 2)
                    ++tooMany;
            }
        }
    }
    std::printf("X9.5: %ld arcs, %ld chorded, %ld kept with a radius beyond the doubles, %ld with a cap beyond them; "
                "vertices %.3g eps off the arc, chord sagittas %.3g eps\n",
                cases, chordedCases, keptBeyond, beyondCap, worstOff, worstSagitta);
    CHECK(chordedCases > 0 && keptBeyond > 0 && beyondCap > 0 && offArc == 0 && deepChord == 0);
    GUARANTEE("X9.5 chorded unless the radius is at most eps 2^44, mismatches", static_cast<double>(wrongDecision), 0.0);
    GUARANTEE("X9.5 chord vertices off the arc [eps]", worstOff, 1.0 / 16.0);
    GUARANTEE("X9.5 chord sagitta [eps]", worstSagitta, 0.5);
    GUARANTEE("X9.5 chords beyond twice the count needed", static_cast<double>(tooMany), 0.0);
    std::printf("INFO X9.5 the chord count for a radius that overflows: insideChordCount(inf) = %zu\n",
                detail::insideChordCount(HUGE_VAL, 0.5, 1.0));
}

// The circle of the arc (a, b, bulge) in long double, whose exponent range holds every radius
// of a finite arc: centre and radius by the rule of arcCentre, without rounding to doubles.
struct RefArc {
    Real cx, cy, r;
    Real ax, ay, dx, dy;
    double bulge;
};

RefArc refArc(Point a, Point b, double bulge)
{
    RefArc q;
    q.ax = a.x;
    q.ay = a.y;
    q.dx = static_cast<Real>(b.x) - a.x;
    q.dy = static_cast<Real>(b.y) - a.y;
    const Real B = bulge;
    const Real k = (1 - B) * (1 + B) / (4 * B);
    const Real mx = 0.5L * (static_cast<Real>(a.x) + b.x), my = 0.5L * (static_cast<Real>(a.y) + b.y);
    q.cx = mx - q.dy * k;
    q.cy = my + q.dx * k;
    q.r = sqrt(q.dx * q.dx + q.dy * q.dy) * (1 + B * B) / (4 * fabs(B));
    q.bulge = bulge;
    return q;
}

// Is the point (x, y) of the circle on the arc? On the side of the chord the arc bulges to (the
// right of a counter-clockwise arc, as arcApex), for any sweep. 0: too near the chord to say.
int onRefArc(const RefArc& q, Real x, Real y)
{
    const Real c = q.dx * (y - q.ay) - q.dy * (x - q.ax);
    const Real scale = (fabs(q.dx) + fabs(q.dy)) * (fabs(x - q.ax) + fabs(y - q.ay));
    if (!(fabs(c) > 0x1p-40L * scale))
        return 0;
    return (c < 0) == (q.bulge > 0) ? 1 : -1;
}

// X9.6. The four axis extremes of the circle that lie on the arc,
// against the sides of the box.
//   (a) In range, near-full arcs of radius 2^5 to 2^46 whose far side (the rightmost point) is
//       near 1: the side is within 8 units in the last place of the largest coordinate of the
//       box (G11). Its miss in units of the side itself is printed: it is not small, and
//       "every point of the arc that is a double lies in the box" did not hold there.
//   (b) Cut boxes: near-full arcs of radius 2^1024 to 2^1062 whose rightmost point is a double
//       near the top of the range: every extreme on the arc that is a double lies in the box,
//       to the error of the reference (8 units of 2^-64 of the radius); the extremes beyond the
//       doubles have their side at +-DBL_MAX.
void boundsExtremes(Rng& rng)
{
    const double big = std::numeric_limits<double>::max();
    // (a)
    double worstG11 = 0.0, worstSide = 0.0;
    long casesA = 0;
    for (int i = 0; i < 20000; ++i) {
        const Real R = ldexp(static_cast<Real>(rng.uniform(1.0, 2.0)), rng.range(5, 45));
        const Real xr = rng.uniform(0.5, 1.5);                     // the rightmost point
        const Real cx = xr - R, cy = rng.uniform(-1.0, 1.0);
        const Real h = ldexp(static_cast<Real>(rng.uniform(0.5, 1.0)), -rng.range(0, 30));   // half the gap
        Point a = pt(static_cast<double>(cx - R * cos(h)), static_cast<double>(cy + R * sin(h)));
        Point b = pt(static_cast<double>(cx - R * cos(h)), static_cast<double>(cy - R * sin(h)));
        // From the top the long way round is clockwise: through the top, the right and the bottom.
        double bulge = -static_cast<double>(1 / tan(h / 2));
        if (rng.coin()) {
            std::swap(a, b);
            bulge = -bulge;
        }
        const Box box = detail::segBounds(a, b, bulge);
        const RefArc q = refArc(a, b, bulge);
        const double largest = fmax(fmax(fabs(box.xmin), fabs(box.xmax)),
                                         fmax(fabs(box.ymin), fabs(box.ymax)));
        const double unit = ldexp(1.0, ilogb(largest) - 52);
        const Real ext[4][2] = {{q.cx + q.r, q.cy}, {q.cx - q.r, q.cy}, {q.cx, q.cy + q.r}, {q.cx, q.cy - q.r}};
        const double side[4] = {box.xmax, box.xmin, box.ymax, box.ymin};
        for (int e = 0; e < 4; ++e) {
            if (onRefArc(q, ext[e][0], ext[e][1]) <= 0)
                continue;
            const Real want = e < 2 ? ext[e][0] : ext[e][1];
            const Real miss = (e % 2 == 0) ? want - side[e] : side[e] - want;     // > 0: outside
            if (!(miss > 0))
                continue;
            worstG11 = std::max(worstG11, static_cast<double>(miss / unit));
            worstSide = std::max(worstSide, static_cast<double>(miss / ldexp(1.0L, ilogb(side[e]) - 52)));
        }
        ++casesA;
    }
    // (b)
    long casesB = 0, outside = 0, notCut = 0, extremesB = 0;
    double worstB = -HUGE_VAL;
    for (int i = 0; i < 20000; ++i) {
        const Real R = ldexp(static_cast<Real>(rng.uniform(1.0, 2.0)), rng.range(1024, 1061));
        const Real xr = static_cast<Real>(rng.uniform(-0.6, 0.9)) * big;   // the rightmost point
        const Real yr = static_cast<Real>(rng.uniform(-0.5, 0.5)) * big;
        const Real m = 1e306L / R;                                          // keeps R theta finite
        const Real ta = m * rng.uniform(0.2, 1.0);
        const Real tb = ta + ldexp(m * static_cast<Real>(rng.uniform(0.1, 1.0)), -rng.range(0, 70));
        // Above the rightmost point, in long double: x = xr - R theta^2 / 2 (without the
        // cancellation of R cos theta), y = yr + R sin theta.
        const Point a = pt(static_cast<double>(xr - R * (1 - cos(ta))), static_cast<double>(yr + R * sin(ta)));
        const Point b = pt(static_cast<double>(xr - R * (1 - cos(tb))), static_cast<double>(yr + R * sin(tb)));
        if (a.x == b.x && a.y == b.y)
            continue;
        // Clockwise from a the long way: down through the rightmost point, round the back to b.
        double bulge = -static_cast<double>(1 / tan((tb - ta) / 4));
        Point s = a, t = b;
        if (rng.coin()) {
            std::swap(s, t);
            bulge = -bulge;
        }
        if (!isfinite(bulge))
            continue;
        const Box box = detail::segBounds(s, t, bulge);
        const RefArc q = refArc(s, t, bulge);
        const Real tol = ldexp(q.r, -61);                    // 8 units of 2^-64 of R
        const Real ext[4][2] = {{q.cx + q.r, q.cy}, {q.cx - q.r, q.cy}, {q.cx, q.cy + q.r}, {q.cx, q.cy - q.r}};
        const double side[4] = {box.xmax, box.xmin, box.ymax, box.ymin};
        bool cut = false;
        for (int e = 0; e < 4; ++e)
            cut = cut || fabs(side[e]) == big;
        if (!cut)
            ++notCut;
        ++casesB;
        for (int e = 0; e < 4; ++e) {
            if (onRefArc(q, ext[e][0], ext[e][1]) <= 0)
                continue;
            const Real want = e < 2 ? ext[e][0] : ext[e][1];
            if (fabs(want) > static_cast<Real>(big) * (1 + 0x1p-40L)) {
                if (side[e] != (e % 2 == 0 ? big : -big))
                    ++outside;                                    // beyond: cut to +-DBL_MAX
                continue;
            }
            if (fabs(want) > static_cast<Real>(big) * (1 - 0x1p-40L))
                continue;                                         // a tie with DBL_MAX
            ++extremesB;
            const Real miss = (e % 2 == 0) ? want - side[e] : side[e] - want;
            worstB = std::max(worstB, static_cast<double>(miss / ldexp(q.r, -52)));
            if (miss > tol)
                ++outside;
        }
    }
    std::printf("X9.6: (a) %ld near-full arcs in range: an extreme outside the box by %.3g units of the largest "
                "coordinate of the box, %.3g units of the side itself; (b) %ld arcs of radius beyond the doubles (%ld "
                "boxes not cut), %ld finite extremes on them: the farthest outside is %.3g units of the radius "
                "(negative: inside)\n",
                casesA, worstG11, worstSide, casesB, notCut, extremesB, worstB);
    std::printf("INFO X9.6 an extreme of an arc in range can lie %.3g units of its own side outside the box; G11 "
                "bounds the side in units of the largest coordinate of the box\n",
                worstSide);
    CHECK(casesA > 0 && casesB > 0 && extremesB > 0);
    GUARANTEE("X9.6a extreme outside the box [ulp of the largest coordinate]", worstG11, 8.0);
    GUARANTEE("X9.6b finite extremes outside a cut box, and extremes beyond not at +-DBL_MAX",
              static_cast<double>(outside), 0.0);
}

// X9.7. normalizePath of arcs over half a turn with chords 2^900 to
// 2^1023, at the origin, near the corners of the finite plane and turned, bulges 1.5 to 1e300
// of either sign, open and closed (both segments of a closed path are the arc): the input is
// refused (InvalidInput, empty) exactly when the apex, in long double, is beyond the doubles
// (ties within 2^-40 skipped); otherwise it is Ok with every vertex finite and |bulge| <= 1.
// arcApex is never NaN; where the apex is a double it is within 4 units of its last place of
// the reference, and beyond it is +-inf on the right side. The run must end (an infinite apex
// carried into the chord count would not: 4.4 GB after 12 s).
void normalizeBeyond(Rng& rng)
{
    const double big = std::numeric_limits<double>::max();
    long cases = 0, wrongStatus = 0, badOutput = 0, refused = 0, apexBad = 0, overflowPlaces = 0;
    std::size_t mostVertices = 0;
    const double bulges[] = {1.5, 4.0, 1e3, 1e10, 1e100, 1e300};
    for (int ce : {900, 960, 1000, 1010, 1020, 1023}) {
        for (double magnitude : bulges) {
            for (int variant = 0; variant < 6; ++variant) {
                const double half = ldexp(rng.uniform(0.5, 1.0), ce - 1);
                const double ang = variant == 0 ? 0.0 : rng.uniform(0, 6.283185307179586);
                Point mid = pt(0.0, 0.0);
                if (variant >= 2) {
                    const double room = big - ldexp(1.0, ce);
                    mid = pt(rng.uniform(-1, 1) * room, rng.uniform(-1, 1) * room);
                }
                if (variant == 5)
                    mid = pt(big - ldexp(1.0, ce), -(big - ldexp(1.0, ce)));   // a corner
                const Point a = pt(mid.x - half * cos(ang), mid.y - half * sin(ang));
                const Point b = pt(mid.x + half * cos(ang), mid.y + half * sin(ang));
                if (!isfinite(a.x) || !isfinite(a.y) || !isfinite(b.x) || !isfinite(b.y))
                    continue;
                const double bulge = (rng.coin() ? 1.0 : -1.0) * magnitude;
                // The apex in long double.
                const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
                const Real ax = 0.5L * (static_cast<Real>(a.x) + b.x) + 0.5L * bulge * dy;
                const Real ay = 0.5L * (static_cast<Real>(a.y) + b.y) - 0.5L * bulge * dx;
                const Real m = fmax(fabs(ax), fabs(ay));
                // The apex of the way back, b to a with the same bulge (the second arc of the
                // closed path), is on the other side of the chord.
                const Real bx = 0.5L * (static_cast<Real>(a.x) + b.x) - 0.5L * bulge * dy;
                const Real by = 0.5L * (static_cast<Real>(a.y) + b.y) + 0.5L * bulge * dx;
                const Real mBack = fmax(fabs(bx), fabs(by));
                if (fabs(m / big - 1) < 0x1p-40L || fabs(mBack / big - 1) < 0x1p-40L)
                    continue;
                const bool beyondOpen = m > big, beyondBack = mBack > big;
                const bool beyond = beyondOpen;
                const Point apex = detail::arcApex(a, b, bulge);
                if (isnan(apex.x) || isnan(apex.y))
                    ++apexBad;
                else if (!beyond) {
                    const Real ex = fabs(apex.x - ax), ey = fabs(apex.y - ay);
                    const Real ux = ldexp(1.0L, ilogb(fmax(fabs(static_cast<double>(ax)), 1e-300)) - 52);
                    const Real uy = ldexp(1.0L, ilogb(fmax(fabs(static_cast<double>(ay)), 1e-300)) - 52);
                    if (ex > 4 * ux + ldexp(m, -60) || ey > 4 * uy + ldexp(m, -60))
                        ++apexBad;
                    if (!isfinite(0.5 * (a.x + b.x)) || !isfinite(0.5 * bulge * (b.y - a.y)))
                        ++overflowPlaces;
                } else {
                    const bool xOut = fabs(ax) > big, yOut = fabs(ay) > big;
                    if ((xOut && apex.x != (ax > 0 ? HUGE_VAL : -HUGE_VAL)) ||
                        (yOut && apex.y != (ay > 0 ? HUGE_VAL : -HUGE_VAL)))
                        ++apexBad;
                }
                for (int closed = 0; closed < 2; ++closed) {
                    Path p;
                    p.closed = closed != 0;
                    p.v.push_back(Vertex{a, bulge, Tag()});
                    p.v.push_back(Vertex{b, closed ? bulge : 0.0, Tag()});
                    Path out;
                    int chorded = 0;
                    double eps = 0.0;
                    const Status st = detail::normalizePath(p, 0.0, out, &chorded, &eps);
                    ++cases;
                    if (beyondOpen || (closed != 0 && beyondBack)) {
                        ++refused;
                        if (st != Status::InvalidInput || !out.v.empty())
                            ++wrongStatus;
                        continue;
                    }
                    if (st != Status::Ok) {
                        ++wrongStatus;
                        continue;
                    }
                    mostVertices = std::max(mostVertices, out.v.size());
                    for (const Vertex& v : out.v)
                        if (!isfinite(v.p.x) || !isfinite(v.p.y) || !(fabs(v.bulge) <= 1.0))
                            ++badOutput;
                }
            }
        }
    }
    // The case of the report: (0, 0) to (2^1000, 0), bulge 1e10, eps 0.
    {
        Path p;
        p.v.push_back(Vertex{pt(0.0, 0.0), 1e10, Tag()});
        p.v.push_back(Vertex{pt(ldexp(1.0, 1000), 0.0), 0.0, Tag()});
        Path out;
        CHECK(detail::normalizePath(p, 0.0, out) == Status::InvalidInput && out.v.empty());
        CHECK(normalized(p).v.empty());
    }
    std::printf("X9.7: %ld paths (%ld with the apex beyond the doubles, refused), at most %zu vertices out; "
                "%ld apexes whose plain form overflows\n",
                cases, refused, mostVertices, overflowPlaces);
    CHECK(refused > 0 && overflowPlaces > 0);
    GUARANTEE("X9.7 status not InvalidInput iff the apex is beyond the doubles", static_cast<double>(wrongStatus), 0.0);
    GUARANTEE("X9.7 vertices not finite or |bulge| > 1 after Ok", static_cast<double>(badOutput), 0.0);
    GUARANTEE("X9.7 arcApex NaN, off the reference, or not +-inf beyond", static_cast<double>(apexBad), 0.0);
}

// X9.9. Loops of two vertices whose arcs reach far beyond them: two arcs
// of one bulge (a lens about the chord) or an arc and a line, bulges 1e100 to 1e300 of either
// sign, chords 2^-1000 to 2^1000 at random places. The area of each segment is
// c^2 g(b) / 8 (arcAreaFactor) in long double: the orientation is the sign of the bulge, the
// area is within 1e-13 relative of the reference where that is below DBL_MAX (G11), +-inf
// where it is beyond, never NaN (a lens of bulge 1e160 among them).
void areaBeyond(Rng& rng)
{
    const double big = std::numeric_limits<double>::max();
    long cases = 0, wrongOrientation = 0, nan = 0, wrongInf = 0, finiteCases = 0, infCases = 0;
    double worst = 0.0;
    for (int i = 0; i < 4000; ++i) {
        const int ce = rng.range(-1000, 1000);
        const double half = ldexp(rng.uniform(0.5, 1.0), ce);
        const double ang = rng.uniform(0, 6.283185307179586);
        const double where = ldexp(1.0, rng.range(-1000, 1000));
        const Point mid = pt(rng.uniform(-1, 1) * where, rng.uniform(-1, 1) * where);
        const Point a = pt(mid.x - half * cos(ang), mid.y - half * sin(ang));
        const Point b = pt(mid.x + half * cos(ang), mid.y + half * sin(ang));
        if (!isfinite(a.x) || !isfinite(a.y) || !isfinite(b.x) || !isfinite(b.y) ||
            (a.x == b.x && a.y == b.y))
            continue;
        const double sign = rng.coin() ? 1.0 : -1.0;
        const double bulge = sign * std::pow(10.0, rng.uniform(100.0, 300.0));
        const bool lens = rng.coin();
        Path p;
        p.closed = true;
        p.v.push_back(Vertex{a, bulge, Tag()});
        p.v.push_back(Vertex{b, lens ? bulge : 0.0, Tag()});
        const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
        const Real B = fabs(static_cast<Real>(bulge));
        const Real g = ((1 + B * B) * (1 + B * B) * atan(B) - B * (1 - B * B)) / (B * B);
        const Real want = (lens ? 2 : 1) * 0.125L * (dx * dx + dy * dy) * g * sign;
        const double got = detail::pathArea(p);
        ++cases;
        if (detail::pathOrientation(p) != (sign > 0 ? 1 : -1))
            ++wrongOrientation;
        if (isnan(got)) {
            ++nan;
            continue;
        }
        if (fabs(want) > static_cast<Real>(big) * (1 + 0x1p-40L)) {
            ++infCases;
            if (got != (sign > 0 ? HUGE_VAL : -HUGE_VAL))
                ++wrongInf;
            continue;
        }
        if (fabs(want) > static_cast<Real>(big) * (1 - 0x1p-40L) ||
            fabs(want) < static_cast<Real>(std::numeric_limits<double>::min()))
            continue;                                   // a tie with DBL_MAX, or subnormal
        ++finiteCases;
        if (!isfinite(got)) {
            ++wrongInf;
            continue;
        }
        worst = std::max(worst, static_cast<double>(fabs((got - want) / want)));
    }
    std::printf("X9.9: %ld loops (%ld areas finite, %ld beyond the doubles): worst %.3g relative\n", cases,
                finiteCases, infCases, worst);
    CHECK(finiteCases > 0 && infCases > 0);
    GUARANTEE("X9.9 orientation not the sign of the bulge", static_cast<double>(wrongOrientation), 0.0);
    GUARANTEE("X9.9 area NaN", static_cast<double>(nan), 0.0);
    GUARANTEE("X9.9 area not +-inf beyond DBL_MAX, or not finite below", static_cast<double>(wrongInf), 0.0);
    GUARANTEE("X9.9 area relative error (G11)", worst, 1e-13);
}

// X9.10. distPointSeg of a line takes a short way where nothing is
// scaled; it must give closestOnSeg(...).dist bit for bit everywhere: lines and points at
// scales 2^-320 to 2^320 (across the bounds 2^+-200 of the size and 2^+-968 of the squared
// length), lines of no length, points on the line, at its ends and beyond them, and arcs.
void distLineShortWay(Rng& rng)
{
    long cases = 0, mismatches = 0;
    for (int i = 0; i < 200000; ++i) {
        const double s = ldexp(1.0, rng.range(-320, 320));
        const double t = ldexp(1.0, rng.range(-60, 2));
        const Point a = pt(rng.uniform(-1, 1) * s, rng.uniform(-1, 1) * s);
        Point b = pt(a.x + rng.uniform(-1, 1) * s * t, a.y + rng.uniform(-1, 1) * s * t);
        const int kind = rng.range(0, 5);
        if (kind == 0)
            b = a;                                                  // no length
        Point p = pt(rng.uniform(-2, 2) * s, rng.uniform(-2, 2) * s);
        if (kind == 1)
            p = detail::pointOnSeg(a, b, 0.0, rng.uniform(-0.5, 1.5));   // on the line, either side
        if (kind == 2)
            p = rng.coin() ? a : b;
        const double bulge = kind == 3 ? rng.uniform(-2, 2) : 0.0;
        ++cases;
        if (detail::distPointSeg(a, b, bulge, p) != detail::closestOnSeg(a, b, bulge, p).dist)
            ++mismatches;
    }
    std::printf("X9.10: %ld point-segment distances\n", cases);
    GUARANTEE("X9.10 distPointSeg != closestOnSeg().dist, bit for bit", static_cast<double>(mismatches), 0.0);
}

// X9.8. length() of open arcs with chords 2^990 to 2^1023 (also moved
// and turned) and bulges 2^-60 to 1e300 of either sign, against r * sweep in long double: within
// 1e-13 relative (G11) where that is below DBL_MAX (1 - 2^-40), +inf where it is above
// DBL_MAX (1 + 2^-40), and never NaN. Also a closed loop of two such arcs, whose length is the
// sum. Among them the arc of chord 2^1020 and bulge 4 (length 6.3e307).
void lengthBeyond(Rng& rng)
{
    const double big = std::numeric_limits<double>::max();
    long cases = 0, nan = 0, wrongInf = 0, finiteCases = 0, infCases = 0, publicBad = 0;
    double worst = 0.0;
    auto refLength = [](Point a, Point b, double bulge) {
        const Real dx = static_cast<Real>(b.x) - a.x, dy = static_cast<Real>(b.y) - a.y;
        const Real c = sqrt(dx * dx + dy * dy);
        if (bulge == 0.0)
            return c;
        const Real B = fabs(static_cast<Real>(bulge));
        return c * (1 + B * B) * (atan(B) / B);
    };
    auto judge = [&](double got, Real want) {
        ++cases;
        if (isnan(got)) {
            ++nan;
            return;
        }
        if (want > static_cast<Real>(big) * (1 + 0x1p-40L)) {
            ++infCases;
            if (got != HUGE_VAL)
                ++wrongInf;
            return;
        }
        if (want > static_cast<Real>(big) * (1 - 0x1p-40L))
            return;                                                  // a tie with DBL_MAX
        ++finiteCases;
        if (!isfinite(got)) {
            ++wrongInf;
            return;
        }
        worst = std::max(worst, static_cast<double>(fabs(got - want) / want));
    };
    for (int ce = 990; ce <= 1023; ++ce) {
        for (int k = 0; k < 40; ++k) {
            const double half = ldexp(rng.uniform(0.5, 1.0), ce - 1);
            const double ang = k % 4 == 0 ? 0.0 : rng.uniform(0, 6.283185307179586);
            const double room = big - ldexp(1.0, ce);
            const Point mid = k % 3 == 0 ? pt(0.0, 0.0) : pt(rng.uniform(-0.5, 0.5) * room, rng.uniform(-0.5, 0.5) * room);
            const Point a = pt(mid.x - half * cos(ang), mid.y - half * sin(ang));
            const Point b = pt(mid.x + half * cos(ang), mid.y + half * sin(ang));
            if (!isfinite(a.x) || !isfinite(a.y) || !isfinite(b.x) || !isfinite(b.y))
                continue;
            const double mag = std::pow(10.0, rng.uniform(-18.0, 300.0));
            const double bulge = (rng.coin() ? 1.0 : -1.0) * (k == 0 ? 4.0 : mag);
            Path p;
            p.v.push_back(Vertex{a, bulge, Tag()});
            p.v.push_back(Vertex{b, 0.0, Tag()});
            judge(detail::pathLength(p), refLength(a, b, bulge));
            publicBad += length(p) == 0.0 ? 0 : 1;       // outside the domain: refused
            p.closed = true;
            p.v[1].bulge = rng.uniform(0.1, 3.0);
            judge(detail::pathLength(p), refLength(a, b, bulge) + refLength(b, a, p.v[1].bulge));
            publicBad += length(p) == 0.0 ? 0 : 1;
        }
    }
    {
        Path p;
        p.v.push_back(Vertex{pt(0.0, 0.0), 4.0, Tag()});
        p.v.push_back(Vertex{pt(ldexp(1.0, 1020), 0.0), 0.0, Tag()});
        const double got = detail::pathLength(p);
        std::printf("X9.8 the case of the report: chord 2^1020, bulge 4: length %.17g\n", got);
        CHECK(isfinite(got) && length(p) == 0.0);
    }
    std::printf("X9.8: %ld lengths (%ld finite, %ld beyond the doubles): worst %.3g relative\n", cases, finiteCases,
                infCases, worst);
    CHECK(finiteCases > 0 && infCases > 0);
    GUARANTEE("X9.8 length NaN", static_cast<double>(nan), 0.0);
    GUARANTEE("X9.8 length not +inf beyond DBL_MAX, or not finite below", static_cast<double>(wrongInf), 0.0);
    GUARANTEE("X9.8 length relative error (G11)", worst, 1e-13);
    GUARANTEE("X9.8 public length of these paths (outside the domain) not refused", static_cast<double>(publicBad), 0.0);
}

// X10 (the blocker on primdist). distSegSeg of an arc near a full turn
// against a segment whose first end is lexically smaller than the arc's. The pair was moved into
// the frame of that end before the arc was split at its apex, so the chord of the arc was rounded
// to the size of the frame and the apex, two radii away, moved by about 2 r u / c: 3.56 eps at
// bulge 2^28, 60.8 eps at 2^32, 7.5e4 eps at worst. The arc A (radius R from 2^-10 to 2^11, at a
// random place within 4 R of the origin, bulge of either sign with |bulge| from 2^10 to 2^40,
// chord about 4 R / |bulge|) is met by
//   a line of length 0.02 R tangent to a circle about A's centre, outside A's circle or inside
//     it, at a gap from 2^-30 R to R, the gap being exactly the distance of the line from A's
//     circle (its nearest point lies on the arc, half a turn or so from the gap of the arc);
//   a small arc (radius 0.01 R to 0.1 R) outside A's circle facing its centre, the gap being
//     D - r - rB of the two circles;
// both made with their first end lexically smaller than A's (the case of the report), near the
// origin and moved 2^20 and 2^40 sizes in a random direction. The gap in long double from the
// stored doubles (the centres and radii of A and B formed from their ends and bulges, in the
// frame of A's first end; decided on the stored segments, which far out can lie on the other
// side of A's circle than they were made on, or across it) against distSegSeg either way,
// within eps / 16 (eps the tolerance of the box of the pair) and within the bound of the proof
// of its proof, 2^-16 eps; against the point distance distPointSeg(A, q) at the nearest point q of
// the line (rounded to the doubles), within eps / 16 beyond the rounding |q - q*| of q.
// distSegSeg(A, B) == distSegSeg(B, A). X10.4: the oracle on the case the verifier measured.
//
// The gap of a line segment (a, b), as stored, to the circle about (cx, cy) of radius r, in
// long double. It is decided on the stored line and not on the side it was made on: rounded to
// the doubles far out (an end moves by up to half a unit, 2^-13 R at 2^40 sizes, far over a gap
// of 2^-30 R) a line made inside the circle can lie wholly outside it, and one made outside can
// cross it. dNear and dFar are the distances of the nearest point and of the farther end from
// the centre: dNear > r, the gap dNear - r at the nearest point (side 1); dFar < r, the gap
// r - dFar at that end (side -1); otherwise the line crosses the circle, gap 0 (side 0). X10
// meets the circle half a turn or so from the gap of the arc, so the gap to the circle is the
// gap to the arc.
struct LineGap {
    Real gap = 0, qx = 0, qy = 0;   // q: the point of the line that has the gap
    bool crossing = false;
    int side = 0;
};

//
// The oracle works in the frame of a point o of the work (X10: the first end of the arc), with
// the coordinates o subtracted from the stored doubles: there every quantity is of the size R of
// the work and long double rounds it by 2^-64 R or so, against eps >= 2^-32 M: under 2^-28 eps.
// In the coordinates themselves it rounded by 2^-64 X, against eps >= 32 ulp(X) = 2^-47 X: up to
// 2^-17 eps a rounding, about 1.6e-5 eps in all at 2^40 sizes, the size of the bound of the
// code it judges. cx, cy are in the frame; q is given in the frame.
LineGap lineToCircle(Point a, Point b, Point o, Real cx, Real cy, Real r)
{
    LineGap out;
    const Real ax = static_cast<Real>(a.x) - o.x, ay = static_cast<Real>(a.y) - o.y;
    const Real bx = static_cast<Real>(b.x) - o.x, by = static_cast<Real>(b.y) - o.y;
    const Real sx = bx - ax, sy = by - ay;
    Real t = ((cx - ax) * sx + (cy - ay) * sy) / (sx * sx + sy * sy);
    t = std::min<Real>(1, std::max<Real>(0, t));
    const Real nx = ax + t * sx, ny = ay + t * sy;
    const Real dNear = hypot(nx - cx, ny - cy);
    const Real da = hypot(ax - cx, ay - cy), db = hypot(bx - cx, by - cy);
    const Real dFar = std::max(da, db);
    if (dNear > r) {
        out.qx = nx;
        out.qy = ny;
        out.gap = dNear - r;
        out.side = 1;
    } else if (dFar < r) {
        out.qx = da > db ? ax : bx;
        out.qy = da > db ? ay : by;
        out.gap = r - dFar;
        out.side = -1;
    } else {
        out.crossing = true;
    }
    return out;
}

// The circle of an arc from its stored doubles, in long double, in the frame of o.
void circleOfArc(const detail::Seg& A, Point o, Real& cx, Real& cy, Real& r)
{
    const Real ax = static_cast<Real>(A.a.x) - o.x, ay = static_cast<Real>(A.a.y) - o.y;
    const Real dx = static_cast<Real>(A.b.x) - A.a.x, dy = static_cast<Real>(A.b.y) - A.a.y;
    const Real B = A.bulge;
    const Real kc = (1 - B * B) / (4 * B);
    cx = ax + 0.5L * dx - dy * kc;
    cy = ay + 0.5L * dy + dx * kc;
    r = sqrt(dx * dx + dy * dy) * (1 + B * B) / (4 * fabs(B));
}

void nearFullArcs(Rng& rng)
{
    double worstRef = 0.0, worstPoint = 0.0;
    long cases = 0, asym = 0, lexSmaller = 0, lineFlipped = 0, arcCrossing = 0;
    std::vector<double> worstByBulge(41, 0.0);
    for (int be = 10; be <= 40; ++be) {
        for (int it = 0; it < 720; ++it) {
            const double R = ldexp(rng.uniform(1.0, 2.0), rng.range(-10, 10));
            const double bulge = (rng.coin() ? 1.0 : -1.0) * ldexp(rng.uniform(1.0, 2.0), be);
            const double th = rng.uniform(0.0, 2.0 * kPi);
            const int move = it % 3 == 0 ? 0 : (it % 3 == 1 ? 20 : 40);
            const double ang = rng.uniform(0.0, 2.0 * kPi);
            const Point o = move == 0 ? pt(rng.uniform(-4, 4) * R, rng.uniform(-4, 4) * R)
                                      : pt(ldexp(R, move) * cos(ang), ldexp(R, move) * sin(ang));
            const double c = 4.0 * R / fabs(bulge);
            const double dir = bulge > 0.0 ? 1.0 : -1.0;
            detail::Seg A;
            A.a = pt(o.x + R * cos(th), o.y + R * sin(th));
            A.b = pt(A.a.x - dir * c * sin(th), A.a.y + dir * c * cos(th));
            A.bulge = bulge;
            // A's circle from the stored doubles, in long double, to make the other segment
            // (in the coordinates; the oracle below works in the frame of A.a).
            Real cx = 0, cy = 0, r = 0;
            circleOfArc(A, pt(0, 0), cx, cy, r);
            const Real ax = A.a.x, ay = A.a.y;
            if (!(r > 0))
                continue;                              // the ends rounded to one point
            // The direction of the other segment, half a turn or so from the gap of the arc (at
            // the direction of A.a from the centre).
            const Real tha = atan2(ay - cy, ax - cx);
            const Real phi = tha + kPi * static_cast<Real>(rng.uniform(0.4, 1.6));
            // Sizes from the radius of the stored arc: far out, the rounding of the ends
            // changes the chord of an arc this flat, and with it the radius.
            const Real g = r * ldexp(1.0L, -rng.range(0, 30));
            const bool lineCase = rng.coin(0.6);
            detail::Seg S;
            Real want = 0;
            Real qx = 0, qy = 0;                       // the nearest point of a line, long double
            bool lineCrossing = false;
            if (lineCase) {
                const bool outside = rng.coin();
                const Real rho = outside ? r + g : r - g;
                const Real px = cx + rho * cos(phi), py = cy + rho * sin(phi);
                const Real tx = -sin(phi), ty = cos(phi);
                const Real hl = 0.01L * r;
                S.a = pt(static_cast<double>(px - hl * tx), static_cast<double>(py - hl * ty));
                S.b = pt(static_cast<double>(px + hl * tx), static_cast<double>(py + hl * ty));
                S.bulge = 0.0;
                // The gap of the stored line, decided on the stored line, in the frame of A.a
                // (lineToCircle).
                Real fx = 0, fy = 0, fr = 0;
                circleOfArc(A, A.a, fx, fy, fr);
                const LineGap lg = lineToCircle(S.a, S.b, A.a, fx, fy, fr);
                qx = static_cast<Real>(A.a.x) + lg.qx;
                qy = static_cast<Real>(A.a.y) + lg.qy;
                want = lg.gap;
                lineCrossing = lg.crossing;
                lineFlipped += (outside ? lg.side != 1 : lg.side != -1) ? 1 : 0;
            } else {
                const Real rb = r * static_cast<Real>(rng.uniform(0.01, 0.1));
                const Real D = r + g + rb;
                const Real bx = cx + D * cos(phi), by = cy + D * sin(phi);
                const Real half = static_cast<Real>(rng.uniform(0.2, 0.8));
                const Real back = phi + kPi;                 // towards A's centre
                S.a = pt(static_cast<double>(bx + rb * cos(back - half)), static_cast<double>(by + rb * sin(back - half)));
                S.b = pt(static_cast<double>(bx + rb * cos(back + half)), static_cast<double>(by + rb * sin(back + half)));
                S.bulge = tan(0.5 * static_cast<double>(half));       // counter-clockwise, sweep 2 half
                // A's and B's circles from their stored doubles, in the frame of A.a.
                Real fx = 0, fy = 0, fr = 0, ccx = 0, ccy = 0, rr = 0;
                circleOfArc(A, A.a, fx, fy, fr);
                circleOfArc(S, A.a, ccx, ccy, rr);
                // Rounded to the doubles far out, B's circle can reach into A's (a gap made at
                // 2^-30 r, a unit of 2^-13 r): the circles then cross where they are nearest,
                // within a small angle of the middle of B's arc and half a turn or so from the
                // gap of A's, so the arcs cross and the gap is 0.
                want = std::max<Real>(0, hypot(ccx - fx, ccy - fy) - fr - rr);
                arcCrossing += want == 0 ? 1 : 0;
            }
            // The first end of the other segment lexically smaller than A's (reversed if not).
            if (!detail::lexLess(S.a, A.a)) {
                std::swap(S.a, S.b);
                S.bulge = -S.bulge;
            }
            if (!detail::lexLess(S.a, A.a))
                continue;
            ++lexSmaller;
            Box box = detail::segBounds(A.a, A.b, A.bulge);
            detail::extendBox(box, detail::segBounds(S.a, S.b, S.bulge));
            const double eps = tolerance(box);
            const double got = detail::distSegSeg(A, S), back = detail::distSegSeg(S, A);
            ++cases;
            if (got != back)
                ++asym;
            const double err = static_cast<double>(fabs(static_cast<Real>(got) - want)) / eps;
            worstRef = std::max(worstRef, err);
            worstByBulge[static_cast<std::size_t>(be)] = std::max(worstByBulge[static_cast<std::size_t>(be)], err);
            GUARANTEE("X10.1 near-full arc against a segment first lexically: gap vs long double [eps]", err, 1.0 / 16.0);
            // The bound the proof gives the code, 2^-16 eps; the oracle adds under 2^-28.
            GUARANTEE("X10.1p the same against the bound of the proof [2^-16 eps]", err, 0x1p-16);
            if (lineCase && !lineCrossing && want > 0) { // q is the nearest point (no crossing)
                const Point q = pt(static_cast<double>(qx), static_cast<double>(qy));
                const double rounding = static_cast<double>(hypot(static_cast<Real>(q.x) - qx, static_cast<Real>(q.y) - qy));
                const double viaPoint = detail::distPointSeg(A.a, A.b, A.bulge, q);
                const double perr = std::max(0.0, fabs(got - viaPoint) - rounding) / eps;
                worstPoint = std::max(worstPoint, perr);
                GUARANTEE("X10.2 near-full arc: gap vs the point distance at the nearest point [eps]", perr, 1.0 / 16.0);
            }
        }
    }
    std::printf("X10: %ld pairs (%ld with the other first end lexically smaller), worst %.3g eps against long "
                "double, %.3g eps against the point distance\n",
                cases, lexSmaller, worstRef, worstPoint);
    std::printf("X10 worst by bulge exponent [eps]:");
    for (int be = 10; be <= 40; be += 2)
        std::printf(" 2^%d %.2g", be, worstByBulge[static_cast<std::size_t>(be)]);
    std::printf("\n");
    std::printf("X10: %ld arcs cross A's circle as stored; %ld lines lie, as stored, on the other side of the "
                "circle or across it\n",
                arcCrossing, lineFlipped);
    CHECK(cases > 5000);
    GUARANTEE("X10.3 distSegSeg(A, B) != distSegSeg(B, A)", static_cast<double>(asym), 0.0);

    // X10.4 the case the verifier measured at 0.0175 eps: bulge about
    // 2^10, radius 39, 2^40 sizes from the origin; the line was made 2^-19 r inside the circle,
    // but rounded to the doubles there (a unit is 2^-8 there) it lies wholly outside it. The
    // first oracle of X10.1 took the side it was made on and gave the gap 0; the gap of the
    // stored geometry (in quad precision 0.0021868206823685288) is that of the nearest point
    // of the line. The oracle against that value (within its rounding, under 2^-28 eps, see
    // lineToCircle; the oracle in the coordinates was 1.3e-6 eps off here), and distSegSeg
    // against the oracle.
    {
        detail::Seg A, S;
        A.a = pt(0x1.d46e23490f553p+44, -0x1.a105ae8f5b78fp+44);
        A.b = pt(0x1.d46e23490f552p+44, -0x1.a105ae8f5b7b1p+44);
        A.bulge = 0x1.24a2a673728ecp+10;
        S.a = pt(0x1.d46e23490b688p+44, -0x1.a105ae8f5d523p+44);
        S.b = pt(0x1.d46e23490b726p+44, -0x1.a105ae8f5d59cp+44);
        S.bulge = 0.0;
        Real cx = 0, cy = 0, r = 0;
        circleOfArc(A, A.a, cx, cy, r);
        const LineGap lg = lineToCircle(S.a, S.b, A.a, cx, cy, r);
        Box box = detail::segBounds(A.a, A.b, A.bulge);
        detail::extendBox(box, detail::segBounds(S.a, S.b, S.bulge));
        const double eps = tolerance(box);
        const Real quad = 0.0021868206823685288L;
        const double oracleErr = static_cast<double>(fabs(lg.gap - quad)) / eps;
        const double got = detail::distSegSeg(A, S);
        const double codeErr = static_cast<double>(fabs(static_cast<Real>(got) - lg.gap)) / eps;
        std::printf("X10.4 the verifier's case: side %d, oracle %.17Lg, distSegSeg %.17g, eps %g\n", lg.side,
                    static_cast<long double>(lg.gap), got, eps);
        CHECK(lg.side == 1 && !lg.crossing);
        GUARANTEE("X10.4 the oracle of X10.1 against the quad value [eps]", oracleErr, 0x1p-28);
        GUARANTEE("X10.4 distSegSeg against the oracle [eps]", codeErr, 1.0 / 16.0);
    }
}
} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 200000);
    Rng rng(args.seed);
    section("arcCrossings");
    arcCrossings(rng, args.count);
    section("farPolygons");
    farPolygons(rng);
    section("centreOnEnd");
    centreOnEnd();
    section("epsFloor");
    epsFloor(rng);
    section("hugeBulges");
    hugeBulges(rng);
    section("wholeRange");
    wholeRange();
#ifndef CAMCLIP_TEST_BEFORE_S1_FIXES
    section("gridTolerances");
    gridTolerances();
#endif
    section("finiteBounds");
    finiteBounds(rng);
    radiusCapBeyond(rng);
    section("boundsExtremes");
    boundsExtremes(rng);
    section("normalizeBeyond");
    normalizeBeyond(rng);
    section("lengthBeyond");
    lengthBeyond(rng);
    section("areaBeyond");
    areaBeyond(rng);
    section("distLineShortWay");
    distLineShortWay(rng);
    section("splitLimits");
    splitLimits();
    section("nearFullArcs");
    nearFullArcs(rng);
    return finish();
}
