// CamClip v1. SPDX-License-Identifier: MIT
//
// The test input generators of tests/support/gen.cpp. Later gates rest on what the
// generators promise (a random star loop is simple, an orientation is exact, a shape has the
// closed form its name says), so each promise is checked here.
//
//   N0.1  shapes against closed forms (area, length), relative
//   N0.2  a star loop stays inside the wedges of its vertices: angle outside the wedge (0)
//   N0.3  a star loop is simple: crossings of non-adjacent segments found (0)
//   N0.4  holes lie inside the outer loop and apart from each other: violations (0)
//   N0.5  orient8 and scalePow2 are exact: bits that differ after the inverse (0)
//   N0.6  centre form round trip, and the radius mismatch after the 6-decimal encoding
//   N0.7  joints that must be one point are one point (a rounded rectangle whose corner
//         radius is a whole half extent), and a thin lens keeps its centre distance
//   N0.8  three mutually tangent circles: the gap between two of them

#include <cmath>
#include <cstring>
#include <string>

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

double area(const Path& p) { return static_cast<double>(refArea(p)); }
double length(const Path& p) { return static_cast<double>(refLength(p)); }

bool sameBits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof a) == 0;
}

double differingBits(const Path& a, const Path& b)
{
    if (a.v.size() != b.v.size() || a.closed != b.closed)
        return 1e9;
    double n = 0.0;
    for (std::size_t i = 0; i < a.v.size(); ++i) {
        if (!sameBits(a.v[i].p.x, b.v[i].p.x))
            n += 1.0;
        if (!sameBits(a.v[i].p.y, b.v[i].p.y))
            n += 1.0;
        if (!sameBits(a.v[i].bulge, b.v[i].bulge))
            n += 1.0;
    }
    return n;
}

// Do the open segments a-b and c-d cross properly?
bool segmentsCross(Point a, Point b, Point c, Point d)
{
    auto side = [](Point p, Point q, Point r) {
        const long double v = (static_cast<long double>(q.x) - p.x) * (static_cast<long double>(r.y) - p.y)
                              - (static_cast<long double>(q.y) - p.y) * (static_cast<long double>(r.x) - p.x);
        return v > 0.0L ? 1 : (v < 0.0L ? -1 : 0);
    };
    const int s1 = side(a, b, c), s2 = side(a, b, d), s3 = side(c, d, a), s4 = side(c, d, b);
    return s1 * s2 < 0 && s3 * s4 < 0;
}

// Segment seg as a polyline of pieces chords (2 points for a line).
std::vector<Point> sampled(const Path& path, std::size_t seg, int pieces)
{
    std::vector<Point> out;
    const int n = path.v[seg].bulge == 0.0 ? 1 : pieces;
    for (int i = 0; i <= n; ++i)
        out.push_back(refPointOn(path, seg, static_cast<double>(i) / n));
    return out;
}

// --------------------------------------------------------------------------------- Rng

void rng()
{
    // The sequence is part of the test suite: a seed must mean the same case everywhere.
    Rng a(1), b(1), c(2);
    bool same = true, differs = false;
    for (int i = 0; i < 1000; ++i) {
        const std::uint64_t x = a.next();
        if (x != b.next())
            same = false;
        if (x != c.next())
            differs = true;
    }
    CHECK(same && differs);
    // Pinned against an independent implementation (splitmix64 reproduces its published
    // outputs 6457827717110365317, 3203168211198807973, ... for the seed 1234567, and
    // xoshiro256** its published 11520, 0, 1509978240 for the state 1, 2, 3, 4).
    Rng pinned(20261129);
    CHECK(pinned.next() == 1573789316533009821ull);
    CHECK(pinned.next() == 10827265605520284016ull);
    CHECK(pinned.next() == 4732212417232593942ull);

    Rng u(42);
    double sum = 0.0, lo = 1.0, hi = 0.0;
    const int n = 200000;
    int counts[7] = {0, 0, 0, 0, 0, 0, 0};
    int heads = 0;
    for (int i = 0; i < n; ++i) {
        const double x = u.uniform();
        sum += x;
        lo = x < lo ? x : lo;
        hi = x > hi ? x : hi;
        const int k = u.range(-3, 3);
        CHECK(k >= -3 && k <= 3);
        ++counts[k + 3];
        if (u.coin(0.25))
            ++heads;
        const double y = u.uniform(5.0, 6.0);
        if (!(y >= 5.0 && y < 6.0))
            CHECK_MSG(false, "uniform(lo, hi) left its range");
    }
    CHECK(lo >= 0.0 && hi < 1.0);
    CHECK_NEAR(sum / n, 0.5, 0.005);
    CHECK_NEAR(static_cast<double>(heads) / n, 0.25, 0.01);
    for (int k = 0; k < 7; ++k)
        CHECK_NEAR(static_cast<double>(counts[k]) / n, 1.0 / 7.0, 0.01);
    CHECK(u.range(5, 5) == 5 && u.range(9, 2) == 9);
    // Forks are reproducible and distinct per stream.
    Rng base(7);
    Rng f1 = base.fork(1), f1b = base.fork(1), f2 = base.fork(2);
    const std::uint64_t v1 = f1.next();
    CHECK(v1 == f1b.next() && v1 != f2.next());
}

// ------------------------------------------------------------------------------ shapes

void shapes()
{
    auto rel = [](double got, double want) { return std::fabs(got - want) / std::fabs(want); };

    const Path circle = genCircle(pt(3, -2), 2.5);
    CHECK(circle.closed && circle.v.size() == 2);
    CHECK(circle.v[0].p.x == 0.5 && circle.v[0].p.y == -2.0);           // starts leftmost
    CHECK(circle.v[1].p.x == 5.5 && circle.v[0].bulge == 1.0 && circle.v[1].bulge == 1.0);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(circle), kPi * 6.25), 1e-15);
    GUARANTEE("N0.1 shape closed forms, relative", rel(length(circle), 5.0 * kPi), 1e-15);

    const Path rect = genRect(-1, 2, 4, 5);
    CHECK(rect.closed && rect.v.size() == 4 && rect.v[0].p.x == -1.0 && rect.v[0].p.y == 2.0);
    CHECK(area(rect) == 15.0 && length(rect) == 16.0);

    const Path poly = genRegularPolygon(6, pt(0, 0), 2.0);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(poly), 6.0 * std::sqrt(3.0)), 1e-15);
    GUARANTEE("N0.1 shape closed forms, relative", rel(length(poly), 12.0), 1e-15);

    const Path rr = genRoundedRect(pt(10, 20), 4.0, 3.0, 1.0);
    CHECK(rr.v.size() == 8);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(rr), 48.0 - (4.0 - kPi)), 1e-15);
    GUARANTEE("N0.1 shape closed forms, relative", rel(length(rr), 28.0 - 8.0 + 2.0 * kPi), 1e-15);
    // Corner radius equal to a half extent: the two lines of that length vanish.
    const Path stadium = genRoundedRect(pt(0, 0), 4.0, 1.0, 1.0);
    CHECK(stadium.v.size() == 6);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(stadium), 12.0 + kPi), 1e-15);
    const Path sharp = genRoundedRect(pt(0, 0), 4.0, 1.0, 0.0);
    CHECK(sharp.v.size() == 4 && area(sharp) == 16.0);

    const Path slot = genSlot(pt(0, 0), 6.0, 2.0);
    CHECK(slot.v.size() == 4);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(slot), 12.0 + kPi), 1e-15);
    GUARANTEE("N0.1 shape closed forms, relative", rel(length(slot), 12.0 + 2.0 * kPi), 1e-15);

    // D shape: the circular segment beyond the chord at distance 3 of a disc of radius 5.
    const Path dee = genDShape(pt(0, 0), 5.0, 3.0);
    const double half = std::acos(3.0 / 5.0);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(dee), 25.0 * half - 12.0), 1e-15);
    GUARANTEE("N0.1 shape closed forms, relative", rel(length(dee), 8.0 + 10.0 * half), 1e-15);
    // Cut on the other side of the centre: the larger part, an arc over half a turn.
    const Path bigDee = genDShape(pt(0, 0), 5.0, -3.0);
    CHECK(bigDee.v[1].bulge > 1.0);
    GUARANTEE("N0.1 shape closed forms, relative",
              rel(area(bigDee), 25.0 * kPi - (25.0 * half - 12.0)), 1e-15);

    // Lens of two circles of radius 5, centres 6 apart: twice the segment above.
    const Path lens = genLens(pt(1, 1), 5.0, 6.0);
    CHECK(lens.v.size() == 2 && lens.v[0].p.x == 1.0 && lens.v[1].p.x == 1.0);
    GUARANTEE("N0.1 shape closed forms, relative", rel(area(lens), 2.0 * (25.0 * half - 12.0)),
              1e-15);

    // The flat arc of the catalogue: radius 1e4, sagitta 1e-3.
    const Path flat = genFlatArc(1e4, 1e-3);
    CHECK(!flat.closed && flat.v.size() == 2 && flat.v[0].bulge < 0.0);
    long double cx = 0, cy = 0, r = 0, a0 = 0, sweep = 0;
    CHECK(refArc(flat, 0, cx, cy, r, a0, sweep));
    GUARANTEE("N0.1 shape closed forms, relative", rel(static_cast<double>(r), 1e4), 1e-12);
    const Point apex = refPointOn(flat, 0, 0.5);
    GUARANTEE("N0.1 shape closed forms, relative", rel(apex.y, 1e-3), 1e-9);
    CHECK(static_cast<double>(cy) < 0.0);                     // bulges to +y

    const Paths plate = genPlateWithSquareHole(10.0, 2.0);
    CHECK(plate.size() == 2 && area(plate[0]) == 400.0 && area(plate[1]) == -16.0);

    const Path quad = genIssue873Like();
    CHECK(quad.v.size() == 4 && area(quad) > 0.0);
    CHECK(quad.v[2].p.x - quad.v[0].p.x == 5.2);
    {
        // The turn at the second vertex.
        const Point a = quad.v[0].p, b = quad.v[1].p, c = quad.v[2].p;
        const double ux = b.x - a.x, uy = b.y - a.y, wx = c.x - b.x, wy = c.y - b.y;
        const double cosTurn = (ux * wx + uy * wy) / (std::hypot(ux, uy) * std::hypot(wx, wy));
        CHECK_NEAR(cosTurn, 0.996268, 1e-12);
    }
}

// N0.7. A rounded rectangle whose corner radius is a whole half extent, anywhere in the plane:
// the side between two corner arcs has no line, not a line of rounding size. And the lens of
// two circles whose centres are much closer than a coordinate can show.
void exactJoints(std::uint64_t seed, long count)
{
    // The case in which the defect was found: 6 vertices, one segment 8.9e-16 long.
    const Path reported = genRoundedRect(pt(-7.4420240985218058, -9.1542901598644164), 4.8226494364066079,
                                         4.8226494364066079, 4.8226494364066079);
    CHECK(reported.v.size() == 4);

    Rng rng(seed ^ 0x707);
    for (long i = 0; i < count; ++i) {
        const Point c = pt(rng.uniform(-100, 100), rng.uniform(-100, 100));
        const double r = std::ldexp(rng.uniform(0.5, 1.0), rng.range(-8, 6));
        const int kind = rng.range(0, 3);
        // 0: a circle of four arcs. 1, 2: a stadium along x or along y. 3: half extents one
        // unit in the last place above the radius, where a line may or may not be seen.
        double hx = r, hy = r;
        if (kind == 1)
            hx = r * rng.uniform(1.01, 4.0);
        if (kind == 2)
            hy = r * rng.uniform(1.01, 4.0);
        if (kind == 3) {
            hx = std::nextafter(r, 1e300);
            hy = rng.coin() ? r : std::nextafter(r, 1e300);
        }
        const Path p = genRoundedRect(c, hx, hy, r);
        if (kind == 0)
            GUARANTEE("N0.7 rounded rectangle: vertices beyond 4 arcs and the lines it has",
                      static_cast<double>(p.v.size()) - 4.0, 0.0);
        if (kind == 1 || kind == 2)
            GUARANTEE("N0.7 rounded rectangle: vertices beyond 4 arcs and the lines it has",
                      static_cast<double>(p.v.size()) - 6.0, 0.0);
        // No segment of rounding size, and every arc a quarter turn of the radius asked for.
        const double ulp = 2.220446049250313e-16 * (std::fabs(c.x) + std::fabs(c.y) + hx + hy);
        double shortest = 1e300, arcs = 0.0, radiusError = 0.0;
        for (std::size_t s = 0; s < p.v.size(); ++s) {
            const Point a = p.v[s].p, b = p.v[(s + 1) % p.v.size()].p;
            shortest = std::fmin(shortest, std::hypot(b.x - a.x, b.y - a.y));
            long double cx = 0, cy = 0, rr = 0, a0 = 0, sweep = 0;
            if (refArc(p, s, cx, cy, rr, a0, sweep)) {
                arcs += 1.0;
                radiusError = std::fmax(radiusError, std::fabs(static_cast<double>(rr) - r));
            }
        }
        GUARANTEE("N0.7 rounded rectangle: arcs other than 4", std::fabs(arcs - 4.0), 0.0);
        GUARANTEE("N0.7 rounded rectangle: radius error of a corner, in ulp of a coordinate",
                  radiusError / ulp, 4.0);
        // A line that is there is at least 2 (half extent - radius) long up to rounding; one
        // of rounding size is there only when the half extent exceeds the radius by as little.
        if (kind != 3)
            GUARANTEE_AT_LEAST("N0.7 rounded rectangle: shortest segment / radius", shortest / r, 0.02);
        else
            GUARANTEE("N0.7 rounded rectangle: segments of length 0", shortest == 0.0 ? 1.0 : 0.0, 0.0);
        const double want = 4.0 * hx * hy - (4.0 - kPi) * r * r;
        const double perimeter = 4.0 * (hx + hy) - (8.0 - 2.0 * kPi) * r;
        GUARANTEE("N0.7 rounded rectangle: area error, in perimeter x ulp",
                  std::fabs(area(p) - want) / (perimeter * ulp), 2.0);
    }

    // The lens: centres from far apart down to 1e-15 of the radius. The centre distance read
    // back from the stored path is the one asked for, to the last place of the bulge.
    for (int e = 0; e >= -15; --e) {
        const double radius = 5.0;
        const double distance = radius * std::pow(10.0, e) * 1.25;
        const Path lens = genLens(pt(3, 4), radius, distance);
        CHECK(lens.closed && lens.v.size() == 2);
        long double c0x = 0, c0y = 0, r0 = 0, c1x = 0, c1y = 0, r1 = 0, a0 = 0, sweep = 0;
        CHECK(refArc(lens, 0, c0x, c0y, r0, a0, sweep));
        CHECK(refArc(lens, 1, c1x, c1y, r1, a0, sweep));
        // Arc 0 is the right side and belongs to the left circle.
        GUARANTEE("N0.7 lens: error of the centre distance, in ulp of the radius",
                  std::fabs(static_cast<double>(c1x - c0x) - distance) / (2.220446049250313e-16 * radius),
                  4.0);
        GUARANTEE("N0.7 lens: error of the centre distance, in ulp of the radius",
                  static_cast<double>(std::fabs(c0y - 4.0L) + std::fabs(c1y - 4.0L)
                                      + std::fabs(0.5L * (c0x + c1x) - 3.0L))
                      / (2.220446049250313e-16 * radius),
                  4.0);
        GUARANTEE("N0.7 lens: error of the radii, in ulp of the radius",
                  static_cast<double>(std::fabs(r0 - radius) + std::fabs(r1 - radius))
                      / (2.220446049250313e-16 * radius),
                  4.0);
    }
    // The case reported: both bulges were exactly 1 and both centres at x = 3.
    const Path thin = genLens(pt(3, 4), 5.0, 1e-9);
    CHECK(thin.v[0].bulge < 1.0 && thin.v[1].bulge < 1.0);
    CHECK_NEAR(1.0 - thin.v[0].bulge, 1e-10, 1e-15);
}

// --------------------------------------------------------------------------- star loops

void starLoops(std::uint64_t seed, long count)
{
    Rng master(seed);
    for (long i = 0; i < count; ++i) {
        Rng rng = master.fork(static_cast<std::uint64_t>(i));
        const int n = rng.range(3, 40);
        const Point c = pt(rng.uniform(-100, 100), rng.uniform(-100, 100));
        const double rMin = rng.uniform(1.0, 10.0);
        const double rMax = rMin * rng.uniform(1.0, 4.0);
        const double arcs = rng.uniform(0.0, 1.0);
        const Path loop = randomStarLoop(rng, n, c, rMin, rMax, arcs);

        CHECK(loop.closed && loop.v.size() == static_cast<std::size_t>(n));
        bool strict = true;
        for (const Vertex& v : loop.v)
            if (!(std::fabs(v.bulge) <= 1.0))
                strict = false;
        CHECK(strict);
        CHECK(area(loop) > 0.0);                             // counter-clockwise
        CHECK(refWinding(loop, c) == 1);

        // N0.2: every sampled point of segment i has its direction from the centre between
        // the directions of vertex i and vertex i + 1.
        std::vector<std::vector<Point>> pts(static_cast<std::size_t>(n));
        for (std::size_t s = 0; s < loop.v.size(); ++s) {
            pts[s] = sampled(loop, s, 48);
            const Point a = loop.v[s].p, b = loop.v[(s + 1) % loop.v.size()].p;
            const double ax = a.x - c.x, ay = a.y - c.y, bx = b.x - c.x, by = b.y - c.y;
            double worst = 0.0;
            for (const Point& q : pts[s]) {
                const double qx = q.x - c.x, qy = q.y - c.y;
                // Left of the ray through a and right of the ray through b, as sines.
                const double fromA = (ax * qy - ay * qx) / (std::hypot(ax, ay) * std::hypot(qx, qy));
                const double toB = (qx * by - qy * bx) / (std::hypot(bx, by) * std::hypot(qx, qy));
                worst = std::fmax(worst, std::fmax(-fromA, -toB));
            }
            // The end points lie on the rays, to rounding.
            GUARANTEE("N0.2 star loop: sine of the angle outside the wedge", worst, 1e-13);
        }
        // N0.3: no two non-adjacent segments cross (chords of a fine sampling).
        double crossings = 0.0;
        if (n <= 24) {
            for (std::size_t s = 0; s < pts.size(); ++s) {
                for (std::size_t t = s + 2; t < pts.size(); ++t) {
                    if (s == 0 && t + 1 == pts.size())
                        continue;                             // adjacent across the start
                    for (std::size_t u = 0; u + 1 < pts[s].size(); ++u)
                        for (std::size_t w = 0; w + 1 < pts[t].size(); ++w)
                            if (segmentsCross(pts[s][u], pts[s][u + 1], pts[t][w], pts[t][w + 1]))
                                crossings += 1.0;
                }
            }
            GUARANTEE("N0.3 star loop: crossings of non-adjacent segments", crossings, 0.0);
        }
    }
}

void loopsWithHoles(std::uint64_t seed, long count)
{
    Rng master(seed ^ 0x5555);
    long withHoles = 0;
    for (long i = 0; i < count; ++i) {
        Rng rng = master.fork(static_cast<std::uint64_t>(i));
        const int n = rng.range(4, 30);
        const Point c = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        const Paths paths = randomLoopWithHoles(rng, n, c, 20.0, 35.0, rng.uniform(0.0, 1.0), 4);
        CHECK(!paths.empty() && paths.size() <= 5);
        CHECK(area(paths[0]) > 0.0);
        if (paths.size() > 1)
            ++withHoles;
        double violations = 0.0;
        for (std::size_t h = 1; h < paths.size(); ++h) {
            if (!(area(paths[h]) < 0.0))
                violations += 1.0;                            // a hole is clockwise
            for (std::size_t s = 0; s < paths[h].v.size(); ++s) {
                for (const Point& q : sampled(paths[h], s, 12)) {
                    if (refWinding(paths[0], q) != 1)
                        violations += 1.0;                    // inside the outer loop
                    for (std::size_t o = 1; o < paths.size(); ++o)
                        if (o != h && refWinding(paths[o], q) != 0)
                            violations += 1.0;                // outside every other hole
                }
            }
        }
        GUARANTEE("N0.4 holes: outside the outer loop or inside another hole", violations, 0.0);
    }
    CHECK(withHoles > count / 2);
}

void otherRandom(std::uint64_t seed)
{
    Rng rng(seed);
    Box box;
    box.xmin = -5;
    box.ymin = 10;
    box.xmax = 5;
    box.ymax = 30;
    const Path loop = randomCrossingLoop(rng, 50, box, 0.5, 0.7);
    CHECK(loop.closed && loop.v.size() == 50);
    int arcs = 0;
    for (const Vertex& v : loop.v) {
        CHECK(v.p.x >= -5 && v.p.x < 5 && v.p.y >= 10 && v.p.y < 30 && std::fabs(v.bulge) <= 0.7);
        if (v.bulge != 0.0)
            ++arcs;
    }
    CHECK(arcs > 10 && arcs < 40);
    const Path open = randomOpenPath(rng, 20, box, 1.0);
    CHECK(!open.closed && open.v.size() == 20 && open.v.back().bulge == 0.0);
}

// ------------------------------------------------------------------- exact transformations

void transformations(std::uint64_t seed, long count)
{
    // The inverse of orientation k.
    const int inverse[8] = {0, 3, 2, 1, 4, 5, 6, 7};
    Rng master(seed ^ 0xABCD);
    for (long i = 0; i < count; ++i) {
        Rng rng = master.fork(static_cast<std::uint64_t>(i));
        const Path loop = randomStarLoop(rng, rng.range(3, 12), pt(rng.uniform(-9, 9), rng.uniform(-9, 9)),
                                         1.0, 3.0, 0.5);
        const long double a0 = refArea(loop);
        for (int k = 0; k < 8; ++k) {
            const Path image = orient8(loop, k);
            GUARANTEE("N0.5 orient8 then its inverse: differing bits",
                      differingBits(orient8(image, inverse[k]), loop), 0.0);
            // A rigid motion: the area keeps its size and a mirror flips its sign.
            const long double a = refArea(image);
            GUARANTEE("N0.5 orient8: area change, relative",
                      static_cast<double>(std::fabs(a - (k >= 4 ? -a0 : a0)) / std::fabs(a0)), 1e-15);
        }
        // The eight images of one point are the eight symmetric positions.
        const Point p = pt(3, 1);
        const double want[8][2] = {{3, 1}, {-1, 3}, {-3, -1}, {1, -3}, {3, -1}, {1, 3}, {-3, 1}, {-1, -3}};
        for (int k = 0; k < 8; ++k) {
            const Point q = orient8(p, k);
            CHECK(q.x == want[k][0] && q.y == want[k][1]);
        }
        for (int e = -10; e <= 10; e += 5) {
            const Path image = scalePow2(loop, e);
            GUARANTEE("N0.5 scalePow2 then its inverse: differing bits",
                      differingBits(scalePow2(image, -e), loop), 0.0);
            // Every operation of the reference commutes with a power of two.
            GUARANTEE("N0.5 scalePow2: area is not exactly 4^e times",
                      refArea(image) == std::ldexp(a0, 2 * e) ? 0.0 : 1.0, 0.0);
        }
        GUARANTEE("N0.5 reversed twice: differing bits",
                  differingBits(reversedCopy(reversedCopy(loop)), loop), 0.0);
        GUARANTEE("N0.5 reversed: area change, relative",
                  static_cast<double>(std::fabs(refArea(reversedCopy(loop)) + a0) / std::fabs(a0)), 1e-15);
        const std::size_t first = static_cast<std::size_t>(rng.range(0, 11)) % loop.v.size();
        const Path rotated = rotatedStart(loop, first);
        CHECK(sameBits(rotated.v[0].p.x, loop.v[first].p.x) && rotated.v.size() == loop.v.size());
        GUARANTEE("N0.5 rotated start: area change, relative",
                  static_cast<double>(std::fabs(refArea(rotated) - a0) / std::fabs(a0)), 1e-15);
        const Path moved = shifted(loop, 1000.0, -700.0);
        GUARANTEE("N0.5 shifted: area change, relative",
                  static_cast<double>(std::fabs(refArea(moved) - a0) / std::fabs(a0)), 1e-11);
    }
    // Tags travel with their segments when a path is reversed.
    Path tagged = genOpen({pt(0, 0), pt(1, 0), pt(1, 1)});
    tagged.v[0].tag.seg = 10;
    tagged.v[0].bulge = 0.5;
    tagged.v[1].tag.seg = 11;
    const Path back = reversedCopy(tagged);
    CHECK(back.v[0].p.x == 1.0 && back.v[0].p.y == 1.0 && back.v[0].tag.seg == 11);
    CHECK(back.v[1].tag.seg == 10 && back.v[1].bulge == -0.5 && back.v[2].bulge == 0.0);
    Path ring = genRect(0, 0, 1, 1);
    for (std::size_t i = 0; i < 4; ++i)
        ring.v[i].tag.seg = static_cast<std::int32_t>(i);
    const Path ringBack = reversedCopy(ring);
    // New segment k runs from old vertex 3 - k to old vertex 2 - k: old segment 2 - k, and
    // the last one is the old closing segment 3.
    CHECK(ringBack.v[0].tag.seg == 2 && ringBack.v[1].tag.seg == 1 && ringBack.v[2].tag.seg == 0
          && ringBack.v[3].tag.seg == 3);
    CHECK(area(ringBack) == -1.0);
}

// ---------------------------------------------------------------------------- families

void families()
{
    const Paths pencil = genPencil(1000, pt(2, 3), 50.0, 0.0);
    CHECK(pencil.size() == 1000);
    double worst = 0.0;
    for (const Path& line : pencil) {
        CHECK(!line.closed && line.v.size() == 2);
        worst = std::fmax(worst, static_cast<double>(refDistance(line, pt(2, 3))));
    }
    GUARANTEE("N0.1 pencil: distance of the lines from their common point", worst, 1e-14);
    const double gap = 1e-9;
    const Paths apart = genPencil(8, pt(0, 0), 10.0, gap);
    for (std::size_t i = 0; i < apart.size(); ++i)
        CHECK_NEAR(static_cast<double>(refDistance(apart[i], pt(static_cast<double>(i % 4) * gap, 0))),
                   0.0, 1e-15);

    const Paths rings = genConcentricCircles(5, pt(1, 1), 2.0, 0.5);
    CHECK(rings.size() == 5);
    for (std::size_t i = 0; i < 5; ++i)
        CHECK_NEAR(length(rings[i]), 2.0 * kPi * (2.0 + 0.5 * static_cast<double>(i)), 1e-13);

    const Paths tangent = genTangentCircles(6, pt(-1, 4), 1.0, 10.0);     // radii 1 .. 1e5
    CHECK(tangent.size() == 6);
    for (std::size_t i = 0; i < 6; ++i) {
        CHECK(tangent[i].v[0].p.x == -1.0 && tangent[i].v[0].p.y == 4.0);   // the common vertex
        CHECK_NEAR(length(tangent[i]) / (2.0 * kPi * std::pow(10.0, static_cast<double>(i))), 1.0,
                   1e-14);
    }

    // Tangent from outside, radius ratios up to 1e6: the common point is a stored vertex of
    // both, the centres are the sum of the radii apart, and neither centre is inside the other.
    for (double ratio : {1.0, 3.0, 1e3, 1e6}) {
        const Paths kiss = genKissingCircles(pt(-1, 4), 2.0, 2.0 * ratio);
        CHECK(kiss.size() == 2 && kiss[0].closed && kiss[1].closed);
        CHECK(kiss[0].v[0].p.x == -1.0 && kiss[0].v[0].p.y == 4.0);
        CHECK(kiss[1].v[0].p.x == -1.0 && kiss[1].v[0].p.y == 4.0);
        long double ax = 0, ay = 0, ar = 0, bx = 0, by = 0, br = 0, a0 = 0, sweep = 0;
        CHECK(refArc(kiss[0], 0, ax, ay, ar, a0, sweep) && refArc(kiss[1], 0, bx, by, br, a0, sweep));
        CHECK(ar == 2.0L && br == 2.0L * ratio && ay == 4.0L && by == 4.0L);
        CHECK(bx - ax == ar + br);                                // exactly tangent
        CHECK(area(kiss[0]) > 0.0 && area(kiss[1]) > 0.0);
        CHECK(refWinding(kiss[1], pt(-3, 4)) == 0 && refWinding(kiss[0], pt(-1 + 2.0 * ratio, 4)) == 0);
        CHECK(refWinding(kiss[0], pt(-3, 4)) == 1);
    }

    // Three circles tangent in pairs. 1, 2, 3 gives the 3-4-5 triangle of centres.
    const double radii[][3] = {{1, 2, 3}, {5, 5, 5}, {1, 1, 1e3}, {0.3, 7.1, 2.9}, {1e-3, 1, 1e3}};
    for (const auto& r : radii) {
        const Paths three = genThreeKissingCircles(r[0], r[1], r[2]);
        CHECK(three.size() == 3);
        long double cx[3], cy[3], cr[3], a0 = 0, sweep = 0;
        for (int i = 0; i < 3; ++i) {
            CHECK(three[static_cast<std::size_t>(i)].closed && area(three[static_cast<std::size_t>(i)]) > 0.0);
            CHECK(refArc(three[static_cast<std::size_t>(i)], 0, cx[i], cy[i], cr[i], a0, sweep));
        }
        CHECK(three[0].v[0].p.x == r[0] && three[1].v[0].p.x == r[0]);   // the common vertex
        CHECK(cy[2] > 0.0L);
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3;
            const long double d = std::hypot(cx[j] - cx[i], cy[j] - cy[i]);
            // Gap between the two circles, against the size of the larger. The third centre
            // is computed (a product, a quotient, a root) and stored: a few units in the last
            // place of a coordinate that is at most twice the larger radius.
            const long double big = cr[i] > cr[j] ? cr[i] : cr[j];
            GUARANTEE("N0.8 three tangent circles: gap between two of them / larger radius",
                      static_cast<double>(std::fabs(d - (cr[i] + cr[j])) / big), 2e-15);
        }
    }
    {
        const Paths three = genThreeKissingCircles(1, 2, 3);
        long double cx = 0, cy = 0, cr = 0, a0 = 0, sweep = 0;
        CHECK(refArc(three[2], 0, cx, cy, cr, a0, sweep));
        CHECK(cx == 0.0L && cy == 4.0L && cr == 3.0L);
    }

    // A hole that touches its outer loop from inside in one stored vertex.
    const Paths touching = genPlateWithTouchingHole(10.0, 3.0);
    CHECK(touching.size() == 2 && touching[0].closed && touching[1].closed);
    CHECK(touching[0].v[0].p.x == 10.0 && touching[1].v[0].p.x == 10.0);
    CHECK(touching[0].v[0].p.y == 0.0 && touching[1].v[0].p.y == 0.0);
    CHECK_NEAR(area(touching[0]), 100.0 * kPi, 1e-12);
    CHECK_NEAR(area(touching[1]), -9.0 * kPi, 1e-13);                    // clockwise
    CHECK(refWinding(touching, pt(7, 0)) == 0 && refWinding(touching, pt(0, 0)) == 1);
    CHECK(refWinding(touching, pt(3.9, 0)) == 1 && refWinding(touching, pt(7, 2.9)) == 0);
    CHECK(static_cast<double>(refDistance(touching[1], pt(10, 0))) == 0.0);
    CHECK_NEAR(static_cast<double>(refDistance(touching[0], pt(7, 0))), 3.0, 1e-15);

    // Operands that meet without overlapping: one edge, part of an edge, one vertex.
    auto commonVertices = [](const Paths& two) {
        int n = 0;
        for (const Vertex& a : two[0].v)
            for (const Vertex& b : two[1].v)
                if (a.p.x == b.p.x && a.p.y == b.p.y)
                    ++n;
        return n;
    };
    // Length of the part of the line x = size that belongs to both squares.
    auto commonLength = [](const Paths& two, double size) {
        double lo = -1e300, hi = 1e300;
        for (const Path& p : two) {
            double a = 1e300, b = -1e300;
            for (const Vertex& v : p.v) {
                if (v.p.x != size)
                    continue;
                a = std::fmin(a, v.p.y);
                b = std::fmax(b, v.p.y);
            }
            lo = std::fmax(lo, a);
            hi = std::fmin(hi, b);
        }
        return hi - lo;
    };
    const Paths edge = genTouchingSquares(4.0, 0.0);
    const Paths part = genTouchingSquares(4.0, 1.5);
    const Paths corner = genTouchingSquares(4.0, 4.0);
    for (const Paths* two : {&edge, &part, &corner}) {
        CHECK(two->size() == 2 && area((*two)[0]) == 16.0 && area((*two)[1]) == 16.0);
        CHECK(refWinding((*two)[1], pt(2, 2)) == 0 && refWinding((*two)[0], pt(2, 2)) == 1);
        CHECK(refWinding((*two)[0], pt(6, (*two)[1].v[0].p.y + 2.0)) == 0);
    }
    CHECK(commonVertices(edge) == 2 && commonLength(edge, 4.0) == 4.0);
    CHECK(commonVertices(part) == 0 && commonLength(part, 4.0) == 2.5);
    CHECK(commonVertices(corner) == 1 && commonLength(corner, 4.0) == 0.0);

    const Paths diag = genDiagonalLines(1000, 1000.0, 0.001);
    CHECK(diag.size() == 1000);
    bool parallel = true;
    for (std::size_t i = 0; i < diag.size(); ++i) {
        const Point a = diag[i].v[0].p, b = diag[i].v[1].p;
        // Slope 1 to rounding, and raised by i * pitch: no two lines meet.
        if (std::fabs((b.y - a.y) - (b.x - a.x)) > 1e-12 || a.x != 0.0 || b.x != 1000.0
            || a.y != static_cast<double>(i) * 0.001)
            parallel = false;
    }
    CHECK(parallel);

    // The kinked fillet. Without a kink it is the L shape with a tangent fillet.
    const double outer = 20.0, inner = 6.0, r = 2.0;
    const Path el = genKinkedFillet(outer, inner, r, 0.0);
    CHECK(el.closed && el.v.size() == 7);
    CHECK_NEAR(area(el), outer * outer - (outer - inner) * (outer - inner) + r * r * (1.0 - kPi / 4.0),
               1e-12);
    for (double kink : {0.0, 1e-9, 1e-6, 1e-3, 0.05}) {
        const Path k = genKinkedFillet(outer, inner, r, kink);
        long double cx = 0, cy = 0, rad = 0, a0 = 0, sweep = 0;
        CHECK(refArc(k, 3, cx, cy, rad, a0, sweep));
        CHECK(sweep < 0);                                     // clockwise: concave for the region
        CHECK_NEAR(static_cast<double>(rad), r, 1e-13);
        // Direction of travel at the start of a clockwise arc: the radius turned by -90 deg.
        const double startDir = static_cast<double>(a0) - kPi / 2.0;
        const double endDir = static_cast<double>(a0 + sweep) - kPi / 2.0;
        // The wall before runs along -x (direction pi), the wall after along +y (pi / 2).
        CHECK_NEAR(std::remainder(startDir - kPi, 2.0 * kPi), kink, 1e-12);
        CHECK_NEAR(std::remainder(endDir - kPi / 2.0, 2.0 * kPi), kink, 1e-12);
    }

    // The stand-in for the digitised outline.
    const Path outline = genDigitisedOutline(5);
    CHECK(outline.closed && outline.v.size() == 18688);
    CHECK(differingBits(outline, genDigitisedOutline(5)) == 0.0);
    CHECK(differingBits(outline, genDigitisedOutline(6)) > 1000.0);
    double noise = 0.0;
    bool lines = true;
    for (std::size_t i = 0; i < outline.v.size(); ++i) {
        const double a = 2.0 * kPi * static_cast<double>(i) / 18688.0;
        const double ideal = 100.0 + 8.0 * std::sin(7.0 * a) + 3.0 * std::sin(23.0 * a);
        noise = std::fmax(noise, std::fabs(std::hypot(outline.v[i].p.x, outline.v[i].p.y) - ideal));
        if (outline.v[i].bulge != 0.0)
            lines = false;
    }
    CHECK(lines);
    GUARANTEE("N0.1 outline: radial noise", noise, 0.02 + 1e-12);
    CHECK(noise > 0.019);                                     // the noise is really there
    CHECK(refWinding(outline, pt(0, 0)) == 1);
    // Area of r(theta): pi (100^2 + 8^2 / 2 + 3^2 / 2), within the noise.
    CHECK_NEAR(area(outline) / (kPi * (10000.0 + 32.0 + 4.5)), 1.0, 1e-4);
    CHECK(genDigitisedOutline(1, 100).v.size() == 100);
}

// ------------------------------------------------------------------------- centre form

void centreForm(std::uint64_t seed, long count)
{
    Rng master(seed ^ 0x77);
    for (long i = 0; i < count; ++i) {
        Rng rng = master.fork(static_cast<std::uint64_t>(i));
        const Path loop = randomStarLoop(rng, rng.range(3, 16), pt(rng.uniform(-200, 200), rng.uniform(-200, 200)),
                                         5.0, 40.0, 0.7);
        const CentrePath cf = toCentreForm(loop);
        CHECK(cf.closed && cf.seg.size() == loop.v.size());
        const Path back = fromCentreForm(cf);
        CHECK(back.v.size() == loop.v.size() && back.closed);
        double worstBulge = 0.0, worstMismatch = 0.0, worstAfter = 0.0;
        bool pointsKept = true;
        for (std::size_t s = 0; s < loop.v.size(); ++s) {
            if (!sameBits(back.v[s].p.x, loop.v[s].p.x) || !sameBits(back.v[s].p.y, loop.v[s].p.y))
                pointsKept = false;
            worstBulge = std::fmax(worstBulge, std::fabs(back.v[s].bulge - loop.v[s].bulge));
        }
        CHECK(pointsKept);
        // The centre of a shallow arc is far away; its rounding moves the bulge a little.
        GUARANTEE("N0.6 centre form and back: bulge change", worstBulge, 1e-9);

        // The 6-decimal encoding: the two radii of an arc now differ.
        const CentrePath enc = roundedDecimals(cf, 6);
        const Path dec = fromCentreForm(enc);
        CHECK(dec.v.size() == loop.v.size());
        Point cur = enc.start;
        for (std::size_t s = 0; s < enc.seg.size(); ++s) {
            const CentreSeg& g = enc.seg[s];
            // What comes back has exactly the encoded points.
            CHECK(sameBits(dec.v[s].p.x, cur.x) && sameBits(dec.v[s].p.y, cur.y));
            CHECK_NEAR(cur.x * 1e6, std::round(cur.x * 1e6), 1e-6);
            if (g.arc) {
                const double r0 = std::hypot(cur.x - g.centre.x, cur.y - g.centre.y);
                const double r1 = std::hypot(g.end.x - g.centre.x, g.end.y - g.centre.y);
                worstMismatch = std::fmax(worstMismatch, std::fabs(r0 - r1));
                // The decoded arc: both ends at the same distance from its own centre, and
                // that radius is the mean of the two encoded ones.
                long double cx = 0, cy = 0, rad = 0, a0 = 0, sweep = 0;
                CHECK(refArc(dec, s, cx, cy, rad, a0, sweep));
                CHECK((sweep < 0) == g.clockwise);
                if (2.0 * 0.5 * (r0 + r1) > std::hypot(g.end.x - cur.x, g.end.y - cur.y))
                    worstAfter = std::fmax(worstAfter,
                                           std::fabs(static_cast<double>(rad) - 0.5 * (r0 + r1)));
            } else {
                CHECK(dec.v[s].bulge == 0.0);
            }
            cur = g.end;
        }
        // Each coordinate moves by at most 0.5e-6, a point by at most 0.5e-6 sqrt 2, each
        // radius by at most twice that, the difference of two by at most 2e-6 sqrt 2.
        GUARANTEE("N0.6 6-decimal encoding: radius mismatch", worstMismatch, 2.0e-6 * std::sqrt(2.0) + 1e-12);
        GUARANTEE("N0.6 decoded radius against the mean of the two", worstAfter, 1e-9);
    }

    // A full circle in centre form: the end equals the start.
    CentrePath full;
    full.start = pt(5, 0);
    full.closed = true;
    CentreSeg whole;
    whole.arc = true;
    whole.end = pt(5, 0);
    whole.centre = pt(3, 0);
    whole.clockwise = true;
    full.seg.push_back(whole);
    const Path circle = fromCentreForm(full);
    CHECK(circle.closed && circle.v.size() == 2);
    CHECK(circle.v[0].bulge == -1.0 && circle.v[1].bulge == -1.0 && circle.v[1].p.x == 1.0);
    CHECK_NEAR(area(circle), -4.0 * kPi, 1e-14);
    // An arc over half a turn: the centre is on the other side of the chord.
    CHECK_NEAR(bulgeOfCentre(pt(1, 0), pt(0, 1), pt(0, 0), false), std::tan(kPi / 8.0), 1e-15);
    CHECK_NEAR(bulgeOfCentre(pt(1, 0), pt(0, 1), pt(0, 0), true), -std::tan(3.0 * kPi / 8.0), 1e-15);
    CHECK_NEAR(bulgeOfCentre(pt(1, 0), pt(-1, 0), pt(0, 0), false), 1.0, 1e-15);
    CHECK_NEAR(bulgeOfSweep(kPi), 1.0, 1e-15);
    CHECK_NEAR(sweepOfBulge(-1.0), -kPi, 1e-15);
    Point c;
    double r = 0.0;
    arcCentre(pt(1, 0), pt(0, 1), std::tan(kPi / 8.0), c, r);
    CHECK_NEAR(c.x, 0.0, 1e-15);
    CHECK_NEAR(c.y, 0.0, 1e-15);
    CHECK_NEAR(r, 1.0, 1e-15);
    // An open path keeps its last point.
    const Path open = genFlatArc(10.0, 1.0);
    const Path openBack = fromCentreForm(toCentreForm(open));
    CHECK(!openBack.closed && openBack.v.size() == 2 && sameBits(openBack.v[1].p.x, open.v[1].p.x));
    CHECK_NEAR(openBack.v[0].bulge, open.v[0].bulge, 1e-14);
}

void configuration()
{
    CHECK(std::strlen(sourceDir()) > 0);
    CHECK(fileExists((std::string(sourceDir()) + "/CMakeLists.txt").c_str()));
    CHECK(fileExists((std::string(sourceDir()) + "/include/camclip/camclip.h").c_str()));
    CHECK(!fileExists((std::string(sourceDir()) + "/no/such/file").c_str()));
    CHECK(dxfDir() != nullptr && sampleDir() != nullptr);
    std::printf("dxf %s\nsamples %s\nparanoid %d\n", dxfDir(), sampleDir(),
                paranoid() ? 1 : 0);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 2000);
    rng();
    shapes();
    exactJoints(args.seed, args.count * 10);
    starLoops(args.seed, args.count);
    loopsWithHoles(args.seed, args.count / 4);
    otherRandom(args.seed);
    transformations(args.seed, args.count / 4);
    families();
    centreForm(args.seed, args.count / 2);
    configuration();
    return finish();
}
