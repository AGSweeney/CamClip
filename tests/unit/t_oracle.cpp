// CamClip v1. SPDX-License-Identifier: MIT
//
// The reference answers of tests/support/oracle.cpp against closed forms. Later
// stages measure the library against these functions, so they are checked first, on shapes
// whose winding number and distance are known exactly.
//
//   O0.1  winding number: disagreements with the closed form (bound 0)
//   O0.2  distance to a circle and to a rounded rectangle against the closed form
//   O0.3  area and length against the closed form, relative
//   O0.4  area of shapes made of flat arcs against quadrature of the definition, relative
//   O0.5  winding number at flat arcs (centre far beyond the coordinates): disagreements (bound 0)

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "check.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// Signed distance to a rounded rectangle about the origin (negative inside).
double roundedRectSd(Point p, double hx, double hy, double r)
{
    const double qx = std::fabs(p.x) - (hx - r);
    const double qy = std::fabs(p.y) - (hy - r);
    const double ox = qx > 0.0 ? qx : 0.0;
    const double oy = qy > 0.0 ? qy : 0.0;
    const double inner = qx > qy ? qx : qy;
    return std::hypot(ox, oy) + (inner < 0.0 ? inner : 0.0) - r;
}

// The unit of the O0.2 to O0.4 bounds: the epsilon of the coarser of the two sides, the oracle
// (in Real) and the closed form or quadrature it is checked against (in long double). On x86 both
// are the x87's, 2^-63; where long double is a double, 2^-52; where it is IEEE quad and Real is
// DD, DD's 2^-104.
const long double kOracleEps =
    std::max(std::numeric_limits<long double>::epsilon(),
             static_cast<long double>(std::numeric_limits<Real>::epsilon()));

void circles(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point c = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        const double r = std::ldexp(rng.uniform(0.5, 1.0), rng.range(-6, 6));
        const int k = rng.range(0, 7);
        const bool reverse = rng.coin();
        Path circle = orient8(genCircle(c, r), k);
        if (reverse)
            circle = reversedCopy(circle);
        // The circle that is stored: its two vertices are rounded, so its centre and radius
        // are those of the stored points, not c and r.
        const long double ccx = 0.5L * (static_cast<long double>(circle.v[0].p.x) + circle.v[1].p.x);
        const long double ccy = 0.5L * (static_cast<long double>(circle.v[0].p.y) + circle.v[1].p.y);
        const long double rr = 0.5L * std::hypot(static_cast<long double>(circle.v[1].p.x) - circle.v[0].p.x,
                                                 static_cast<long double>(circle.v[1].p.y) - circle.v[0].p.y);
        Point cc;
        cc.x = static_cast<double>(ccx);
        cc.y = static_cast<double>(ccy);
        // Mirrored or reversed once: clockwise. Both: counter-clockwise again.
        const int sign = ((k >= 4) != reverse) ? -1 : 1;
        for (int j = 0; j < 8; ++j) {
            const double rho = r * rng.uniform(0.0, 2.0);
            const double a = rng.uniform(0.0, 2.0 * kPi);
            const Point p = pt(cc.x + rho * std::cos(a), cc.y + rho * std::sin(a));
            const long double d = std::hypot(p.x - ccx, p.y - ccy);
            if (std::fabs(d - rr) < 1e-9L * rr)
                continue;                                // on the path: not defined
            const int want = d < rr ? sign : 0;
            GUARANTEE("O0.1 winding disagreements", refWinding(circle, p) == want ? 0.0 : 1.0, 0.0);
            const long double got = refDistance(circle, p);
            // Both sides are computed in long double from coordinates of the size of
            // |c| + 2 r, so they agree to a few of its units in the last place there.
            const long double unit = kOracleEps
                                     * (std::fabs(ccx) + std::fabs(ccy) + 2.0L * rr);
            GUARANTEE("O0.2 distance to a circle, in long double ulps",
                      static_cast<double>(std::fabs(got - std::fabs(d - rr)) / unit), 8.0);
        }
        // The same circle twice winds twice; with its reverse, not at all.
        Paths twice{circle, circle};
        GUARANTEE("O0.1 winding disagreements", refWinding(twice, cc) == 2 * sign ? 0.0 : 1.0, 0.0);
        Paths cancel{circle, reversedCopy(circle)};
        GUARANTEE("O0.1 winding disagreements", refWinding(cancel, cc) == 0 ? 0.0 : 1.0, 0.0);
        // An open path has no inside.
        Path open = circle;
        open.closed = false;
        GUARANTEE("O0.1 winding disagreements", refWinding(open, cc) == 0 ? 0.0 : 1.0, 0.0);

        const long double pi = 3.141592653589793238462643383279502884L;
        GUARANTEE("O0.3 area of a circle, relative",
                  static_cast<double>(std::fabs(refArea(circle) - sign * pi * rr * rr) / (pi * rr * rr)),
                  16.0 * static_cast<double>(kOracleEps));
        GUARANTEE("O0.3 length of a circle, relative",
                  static_cast<double>(std::fabs(refLength(circle) - 2.0L * pi * rr) / (2.0L * pi * rr)),
                  16.0 * static_cast<double>(kOracleEps));
    }
}

void roundedRects(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const double hx = rng.uniform(1.0, 20.0), hy = rng.uniform(1.0, 20.0);
        const double r = rng.uniform(0.05, 1.0) * (hx < hy ? hx : hy);
        const Path rr = genRoundedRect(pt(0, 0), hx, hy, r);
        const int k = rng.range(0, 7);
        const Path shape = orient8(rr, k);
        const int sign = k >= 4 ? -1 : 1;
        for (int j = 0; j < 16; ++j) {
            const Point q = pt(rng.uniform(-1.5, 1.5) * hx, rng.uniform(-1.5, 1.5) * hy);
            const double sd = roundedRectSd(q, hx, hy, r);
            if (std::fabs(sd) < 1e-9)
                continue;
            const Point p = orient8(q, k);
            GUARANTEE("O0.1 winding disagreements",
                      refWinding(shape, p) == (sd < 0.0 ? sign : 0) ? 0.0 : 1.0, 0.0);
            // Inside, the closed form is the distance only where the nearest boundary point
            // is on a side or a corner arc, which is everywhere for this shape.
            const double got = static_cast<double>(refDistance(shape, p));
            GUARANTEE("O0.2 distance to a rounded rectangle", std::fabs(got - std::fabs(sd)),
                      1e-13);
        }
        // The stored corner points are rounded to the grid of doubles at their size, so the
        // stored shape differs from the ideal one by up to one unit in the last place of a
        // coordinate along its whole boundary.
        const double area = 4.0 * hx * hy - (4.0 - kPi) * r * r;
        const double length = 4.0 * (hx + hy) - (8.0 - 2.0 * kPi) * r;
        const double ulp = 2.220446049250313e-16 * (hx > hy ? hx : hy);
        GUARANTEE("O0.3 area of a rounded rectangle, in perimeter x ulp",
                  std::fabs(static_cast<double>(refArea(shape)) - sign * area) / (length * ulp), 1.0);
        GUARANTEE("O0.3 length of a rounded rectangle, in ulp",
                  std::fabs(static_cast<double>(refLength(shape)) - length) / ulp, 16.0);
    }
}

// Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1], by Newton's iteration on
// the Legendre polynomial.
void gaussLegendre(int n, std::vector<long double>& node, std::vector<long double>& weight)
{
    const long double pi = 3.141592653589793238462643383279502884L;
    node.assign(static_cast<std::size_t>(n), 0.0L);
    weight.assign(static_cast<std::size_t>(n), 0.0L);
    for (int i = 0; i < n; ++i) {
        long double x = std::cos(pi * (static_cast<long double>(i) + 0.75L)
                                 / (static_cast<long double>(n) + 0.5L));
        long double dp = 1.0L;
        for (int it = 0; it < 100; ++it) {
            long double p0 = 1.0L, p1 = x;
            for (int k = 2; k <= n; ++k) {
                const long double pk = (static_cast<long double>(2 * k - 1) * x * p1
                                        - static_cast<long double>(k - 1) * p0)
                                       / static_cast<long double>(k);
                p0 = p1;
                p1 = pk;
            }
            dp = static_cast<long double>(n) * (x * p1 - p0) / (x * x - 1.0L);
            const long double step = p1 / dp;
            x -= step;
            if (std::fabs(step) <= 1e-21L)
                break;
        }
        // The derivative at the converged node, once more.
        long double p0 = 1.0L, p1 = x;
        for (int k = 2; k <= n; ++k) {
            const long double pk = (static_cast<long double>(2 * k - 1) * x * p1
                                    - static_cast<long double>(k - 1) * p0)
                                   / static_cast<long double>(k);
            p0 = p1;
            p1 = pk;
        }
        dp = static_cast<long double>(n) * (x * p1 - p0) / (x * x - 1.0L);
        node[static_cast<std::size_t>(i)] = x;
        weight[static_cast<std::size_t>(i)] = 2.0L / ((1.0L - x * x) * dp * dp);
    }
}

// The area between an arc and its chord from the definition, with no formula for it: the
// integral over the chord of the height of the arc above it. With h half the chord, r the
// radius and d = sqrt(r^2 - h^2) the distance of the centre from the chord, the height at x is
//
//   sqrt(r^2 - x^2) - d = (h^2 - x^2) / (sqrt(r^2 - x^2) + d)
//
// and the second form has no cancellation. The integrand is analytic up to x = +-r, which for
// |bulge| <= 1/2 is at least a quarter of h beyond the chord, so 8 panels of the 32-point
// rule are exact to the last place of a long double. 0 < bulge <= 1/2.
long double segmentAreaByQuadrature(long double chord, long double bulge)
{
    static std::vector<long double> node, weight;
    if (node.empty())
        gaussLegendre(32, node, weight);
    const long double h = 0.5L * chord;
    const long double r = h * (1.0L + bulge * bulge) / (2.0L * bulge);
    const long double d = h * (1.0L - bulge * bulge) / (2.0L * bulge);
    const int panels = 8;
    const long double half = h / static_cast<long double>(panels);     // half a panel
    long double sum = 0.0L;
    for (int p = 0; p < panels; ++p) {
        const long double mid = -h + static_cast<long double>(2 * p + 1) * half;
        long double part = 0.0L;
        for (std::size_t i = 0; i < node.size(); ++i) {
            const long double x = mid + half * node[i];
            part += weight[i] * ((h - x) * (h + x)) / (std::sqrt((r - x) * (r + x)) + d);
        }
        sum += part * half;
    }
    return sum;
}

Path twoVertexLoop(Point a, double bulgeA, Point b, double bulgeB)
{
    Path p;
    p.closed = true;
    Vertex v;
    v.p = a;
    v.bulge = bulgeA;
    p.v.push_back(v);
    v.p = b;
    v.bulge = bulgeB;
    p.v.push_back(v);
    return p;
}

// O0.4: shapes whose whole area is the area between flat arcs and their chords. The plain
// form r^2 (sweep - sin sweep) / 2 cancels there; the catalogue (arcs of radius
// 1e4 with sagitta 1e-3, radii up to Rmax) is made of such arcs.
void flatArcs(Rng& rng, long count)
{
    const double bound = 256.0 * static_cast<double>(kOracleEps);
    // The quadrature against the closed form where that is exact: a half disc is out of its
    // reach, so check it on the parabola-like limit instead, area -> chord^2 bulge / 3.
    CHECK_NEAR(static_cast<double>(segmentAreaByQuadrature(2.0L, 1e-6L) / (4.0L * 1e-6L / 3.0L)), 1.0,
               1e-11);
    // And at bulge 1/2 against the closed form, which does not cancel there:
    // r = 1.25, sweep = 4 atan(1/2), area = r^2 (sweep - sin sweep) / 2 with sin sweep = 24/25.
    {
        const long double sweep = 4.0L * std::atan(0.5L);
        const long double want = 0.5L * 1.5625L * (sweep - 0.96L);
        GUARANTEE("O0.4 quadrature against the closed form at bulge 1/2, relative",
                  static_cast<double>(std::fabs(segmentAreaByQuadrature(2.0L, 0.5L) - want) / want),
                  bound);
    }

    // The two cases in which the defect was found, against values computed in quadruple
    // precision from Green's integral over the arc.
    {
        const Path flat = genFlatArc(1e4, 1e-3);
        // The lens of two such arcs on one chord: twice the area between arc and chord.
        const Path dee = twoVertexLoop(flat.v[0].p, -flat.v[0].bulge, flat.v[1].p, -flat.v[0].bulge);
        const long double want = 0.011925695701113439494L;
        GUARANTEE("O0.4 area of a lens of catalogue arcs (R 1e4, sagitta 1e-3), relative",
                  static_cast<double>(std::fabs(refArea(dee) - want) / want), 1e-17);
        const Path lens = twoVertexLoop(pt(-38798.528527150491, -39054.528527150491),
                                        0.0008500433889911264,
                                        pt(-38670.528527150491, -37646.528527150491),
                                        3.5906350329451068e-05);
        const long double wantLens = 590.29303670201428561L;
        GUARANTEE("O0.4 area of a lens of two unequal flat arcs, relative",
                  static_cast<double>(std::fabs(refArea(lens) - wantLens) / wantLens), 1e-17);
    }

    for (long i = 0; i < count; ++i) {
        const double size = std::ldexp(1.0, rng.range(-10, 18));
        const Point a = pt(size * rng.uniform(-1, 1), size * rng.uniform(-1, 1));
        const double len = size * std::ldexp(rng.uniform(0.5, 1.0), rng.range(-12, 0));
        const double dir = rng.uniform(0.0, 2.0 * kPi);
        const Point b = pt(a.x + len * std::cos(dir), a.y + len * std::sin(dir));
        if (a.x == b.x && a.y == b.y)
            continue;
        // Bulges from 1e-9 (sagitta 5e-10 of the chord) to 1/2, both sides of the switch
        // between the series and the closed form at 1/4.
        auto bulge = [&]() {
            const double m = rng.coin(0.2) ? rng.uniform(0.2, 0.3) : std::exp(rng.uniform(std::log(1e-9), std::log(0.5)));
            return rng.coin() ? m : -m;
        };
        const double b1 = bulge(), b2 = bulge();
        const long double chord = std::hypot(static_cast<long double>(b.x) - a.x,
                                             static_cast<long double>(b.y) - a.y);
        auto signedArea = [&](double bl) {
            const long double s = segmentAreaByQuadrature(chord, std::fabs(static_cast<long double>(bl)));
            return bl > 0.0 ? s : -s;
        };
        // A D shape: the arc and its chord.
        const long double wantDee = signedArea(b1);
        GUARANTEE("O0.4 area of a flat-arc D shape, relative",
                  static_cast<double>(std::fabs(refArea(twoVertexLoop(a, b1, b, 0.0)) - wantDee)
                                      / std::fabs(wantDee)),
                  bound);
        // Two arcs on one chord: a lens when they bulge to opposite sides of it (the same
        // sign of bulge, as the second runs back), else a crescent. Measured against the
        // larger of the two parts, since a crescent of two nearly equal arcs has nearly no
        // area to be relative to.
        const long double first = signedArea(b1), second = signedArea(b2);
        const long double scale = std::fabs(first) > std::fabs(second) ? std::fabs(first) : std::fabs(second);
        GUARANTEE("O0.4 area of two flat arcs on one chord, relative to the larger",
                  static_cast<double>(std::fabs(refArea(twoVertexLoop(a, b1, b, b2)) - (first + second))
                                      / scale),
                  bound);
    }
}

// O0.5: the winding number of a D (a flat arc closed by its chord) at points above and below the
// arc, its centre far beyond the coordinates (|bulge| down to 2^-46: r up to 2^45 chords). The
// height of the arc above its chord at x from the chord's middle is (w^2 - x^2) / (sqrt(r^2 - x^2)
// + r - s) with w the half chord and s = |bulge| w the sagitta, without cancellation; the points
// are at a fraction h of it, inside for 0 < h < 1, outside for h > 1 or h < 0, each at least
// 2^-8 of the height and 2^6 units of the last place of its coordinates from the D's boundary.
// The oracle once found the crossing of a ray with such an arc from its centre, cx +- sqrt(r^2 -
// dy^2), whose rounding (r 2^-64) is far above the sagitta, and gave a point outside the loop's box
// winding 1 (the verifier's case).
void flatArcWinding(Rng& rng, long count)
{
    long cases = 0;
    for (long i = 0; i < count; ++i) {
        const double c = std::ldexp(1.0, rng.range(-6, 6)) * rng.uniform(1.0, 2.0);
        const double turn = rng.uniform(0.0, 2.0 * kPi);
        const double cxm = rng.uniform(-1.0, 1.0) * std::ldexp(1.0, rng.range(-4, 8));
        const double cym = rng.uniform(-1.0, 1.0) * std::ldexp(1.0, rng.range(-4, 8));
        const Point a = pt(cxm - 0.5 * c * std::cos(turn), cym - 0.5 * c * std::sin(turn));
        const Point b = pt(cxm + 0.5 * c * std::cos(turn), cym + 0.5 * c * std::sin(turn));
        const double bulge = (rng.coin() ? 1.0 : -1.0) * std::ldexp(rng.uniform(1.0, 2.0), rng.range(-46, -3));
        Path dee;
        dee.closed = true;
        dee.v.push_back(Vertex{a, bulge, Tag()});
        dee.v.push_back(Vertex{b, 0.0, Tag()});
        // The exact frame of the stored chord, in long double.
        const long double dx = static_cast<long double>(b.x) - a.x, dy = static_cast<long double>(b.y) - a.y;
        const long double cl = std::sqrt(dx * dx + dy * dy), w = cl / 2.0L, ab = std::fabs(static_cast<long double>(bulge));
        const long double s = ab * w, r = w * (1.0L + ab * ab) / (2.0L * ab);
        // The arc's side: the right of a -> b for a positive bulge.
        const long double nx = (bulge > 0.0 ? dy : -dy) / cl, ny = (bulge > 0.0 ? -dx : dx) / cl;
        double big = 0.0;
        for (const Point q : {a, b})
            big = std::max({big, std::fabs(q.x), std::fabs(q.y)});
        const long double ulp = std::ldexp(1.0L, std::ilogb(big) - 52);
        const int want = bulge > 0.0 ? 1 : -1;
        for (int k = 0; k < 16; ++k) {
            const long double x = static_cast<long double>(rng.uniform(-0.95, 0.95)) * w;
            const long double height = (w * w - x * x) / (std::sqrt(r * r - x * x) + r - s);
            static const double kH[] = {0.004, 0.25, 0.5, 0.75, 0.996, 1.004, 1.5, 3.0, -0.004, -0.5};
            const double h = kH[static_cast<std::size_t>(k) % 10];
            const long double margin = height * std::min(std::fabs(h), std::fabs(h - 1.0));
            if (!(margin >= 64.0L * ulp))
                continue;
            const long double mx = (static_cast<long double>(a.x) + b.x) / 2.0L + x * dx / cl;
            const long double my = (static_cast<long double>(a.y) + b.y) / 2.0L + x * dy / cl;
            const Point p = pt(static_cast<double>(mx + nx * h * height), static_cast<double>(my + ny * h * height));
            const int expect = h > 0.0 && h < 1.0 ? want : 0;
            ++cases;
            GUARANTEE("O0.5 winding disagreements at flat arcs", refWinding(dee, p) == expect ? 0.0 : 1.0, 0.0);
        }
        // A lens of two arcs on the same chord, both bulging out (bulge on a -> b, bulge2 of the same
        // sign on b -> a): its chord is not part of it, and points on the chord or within the
        // rounding of it, between its ends, are inside (winding sign(bulge)). Such a point decides
        // the chord's crossing and the arc's side by the sign of one rounded cross product; the two
        // must change together (a vertex of one output loop 13 eps from another along a chord 1e-15
        // eps from it once gave winding -1 for 0).
        Path lens;
        lens.closed = true;
        const double bulge2 = (bulge > 0.0 ? 1.0 : -1.0) * rng.uniform(0.01, 1.0);
        lens.v.push_back(Vertex{a, bulge, Tag()});
        lens.v.push_back(Vertex{b, bulge2, Tag()});
        const long double ab2 = std::fabs(static_cast<long double>(bulge2)), s2 = ab2 * w, r2 = w * (1.0L + ab2 * ab2) / (2.0L * ab2);
        for (int k = 0; k < 8; ++k) {
            const long double x = static_cast<long double>(rng.uniform(-0.9, 0.9)) * w;
            const long double h1 = (w * w - x * x) / (std::sqrt(r * r - x * x) + r - s);
            const long double h2 = (w * w - x * x) / (std::sqrt(r2 * r2 - x * x) + r2 - s2);
            const long double room = std::min(h1, h2);
            if (!(room >= 64.0L * ulp))
                continue;
            // On the chord (rounded), or off it by 2^-2 to 2^-60 of the lens's thinner half there.
            const long double off = (k % 2 == 0 ? 1.0L : -1.0L) * std::ldexp(1.0L, -rng.range(2, 60)) * room * (k < 2 ? 0.0L : 1.0L);
            const long double mx = (static_cast<long double>(a.x) + b.x) / 2.0L + x * dx / cl;
            const long double my = (static_cast<long double>(a.y) + b.y) / 2.0L + x * dy / cl;
            const Point p = pt(static_cast<double>(mx + nx * off), static_cast<double>(my + ny * off));
            ++cases;
            GUARANTEE("O0.5 winding disagreements at flat arcs", refWinding(lens, p) == want ? 0.0 : 1.0, 0.0);
        }
    }
    CHECK(cases > count);
}

// Points beside vertices and at the heights of vertices: the cases a ray cast gets wrong
// when its end-point rule is not half-open.
void rayThroughVertices()
{
    // A diamond and an octagon have vertices at the height of their centre and of other
    // vertices; a ray from an inside point at exactly that height passes through a vertex.
    const Path diamond = genPolygon({pt(2, 0), pt(0, 2), pt(-2, 0), pt(0, -2)});
    CHECK(refWinding(diamond, pt(0, 0)) == 1);
    CHECK(refWinding(diamond, pt(-1, 0)) == 1);
    CHECK(refWinding(diamond, pt(-3, 0)) == 0);         // the ray passes through two vertices
    CHECK(refWinding(diamond, pt(3, 0)) == 0);
    CHECK(refWinding(diamond, pt(-3, 2)) == 0);         // touches the top vertex
    CHECK(refWinding(diamond, pt(-3, -2)) == 0);        // touches the bottom vertex
    const Path octagon = genRegularPolygon(8, pt(0, 0), 4.0);
    for (int i = 0; i < 8; ++i) {
        const double y = octagon.v[static_cast<std::size_t>(i)].p.y;
        CHECK(refWinding(octagon, pt(-10, y)) == 0);
        if (std::fabs(y) < 2.0)
            CHECK(refWinding(octagon, pt(0.5, y)) == 1);
    }
    // A circle: rays at the height of its two stored vertices and of its top and bottom.
    const Path circle = genCircle(pt(1, 1), 2.0);
    CHECK(refWinding(circle, pt(1, 1)) == 1);
    CHECK(refWinding(circle, pt(0, 1)) == 1);
    CHECK(refWinding(circle, pt(-2, 1)) == 0);
    CHECK(refWinding(circle, pt(-5, 3)) == 0);          // the ray is tangent at the top
    CHECK(refWinding(circle, pt(-5, -1)) == 0);         // and at the bottom
    // A lens and a D: two segments sharing both end vertices.
    const Path lens = genLens(pt(0, 0), 5.0, 6.0);       // from y = -4 to 4, half width 2
    CHECK(refWinding(lens, pt(0, 0)) == 1 && refWinding(lens, pt(1.9, 0)) == 1);
    CHECK(refWinding(lens, pt(2.1, 0)) == 0 && refWinding(lens, pt(-2.1, 0)) == 0);
    CHECK(refWinding(lens, pt(-9, 4)) == 0 && refWinding(lens, pt(-9, -4)) == 0);
    CHECK_NEAR(static_cast<double>(refDistance(lens, pt(0, 0))), 2.0, 1e-15);
    const Path dee = genDShape(pt(0, 0), 5.0, 3.0);      // x >= 3 of the disc of radius 5
    CHECK(refWinding(dee, pt(4, 0)) == 1 && refWinding(dee, pt(2.9, 0)) == 0);
    CHECK(refWinding(dee, pt(4, 3.5)) == 0 && refWinding(dee, pt(3.5, 3.5)) == 1);
    CHECK_NEAR(static_cast<double>(refDistance(dee, pt(0, 0))), 3.0, 1e-15);
    CHECK_NEAR(static_cast<double>(refDistance(dee, pt(10, 0))), 5.0, 1e-15);
    // Beyond the end of the arc the nearest point is its end, not the circle.
    CHECK_NEAR(static_cast<double>(refDistance(dee, pt(0, 5))), std::hypot(3.0, 1.0), 1e-15);

    // Holes: a plate with a square hole.
    const Paths plate = genPlateWithSquareHole(10.0, 2.0);
    CHECK(refWinding(plate, pt(0, 0)) == 0 && refWinding(plate, pt(5, 0)) == 1);
    CHECK(refWinding(plate, pt(11, 0)) == 0 && refWinding(plate, pt(-5, 2)) == 1);
    CHECK_NEAR(static_cast<double>(refArea(plate)), 400.0 - 16.0, 1e-12);
    CHECK_NEAR(static_cast<double>(refDistance(plate, pt(0, 0))), 2.0, 1e-15);
    CHECK_NEAR(static_cast<double>(refDistance(plate, pt(7, 0))), 3.0, 1e-15);

    // refPointOn: ends are the stored points; the middle of a half circle is its apex.
    const Point mid = refPointOn(circle, 0, 0.5);
    CHECK_NEAR(mid.x, 1.0, 1e-15);
    CHECK_NEAR(mid.y, -1.0, 1e-15);                      // leftmost to rightmost, by the bottom
    CHECK(refPointOn(circle, 0, 0.0).x == -1.0 && refPointOn(circle, 0, 1.0).x == 3.0);
    CHECK(refPointOn(circle, 1, 1.0).x == -1.0);
    CHECK(refSegmentCount(circle) == 2 && refSegmentCount(genOpen({pt(0, 0), pt(1, 0)})) == 1);
    long double cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
    CHECK(refArc(circle, 0, cx, cy, r, a0, sweep));
    CHECK(cx == 1.0L && cy == 1.0L && r == 2.0L);
    CHECK_NEAR(static_cast<double>(sweep), kPi, 1e-15);
    CHECK(!refArc(diamond, 0, cx, cy, r, a0, sweep));
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 20000);
    Rng rng(args.seed);
    rayThroughVertices();
    circles(rng, args.count);
    roundedRects(rng, args.count);
    flatArcs(rng, args.count);
    flatArcWinding(rng, args.count);
    return finish();
}
