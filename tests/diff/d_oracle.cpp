// CamClip v1. SPDX-License-Identifier: MIT
//
// The Clipper2 oracle is wired and answers as the differential tests of design
// will assume.
//
// Gate: the oracle round-trips a square through Clipper2.
//
//   X0.1  a square through the boolean engine: largest coordinate change (0: the engine
//         scales by a power of two, so grid points come back bit for bit) and area change
//   X0.2  areas of booleans and offsets of squares against their closed forms
//
// The other calls the later differential tests use (tree, open subjects, inflate, Minkowski
// sum, point in polygon) are each checked on one case with a known answer, including the
// behaviour of the vendored copy that the tests rely on: the arc tolerance is in user units,
// and a point less than one unit from an edge is not reported as on it.

#include <algorithm>
#include <cmath>
#include <cstring>

#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"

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

Ring ringOf(const Path& polygon)
{
    Ring r;
    for (const Vertex& v : polygon.v)
        r.push_back(v.p);
    return r;
}

Ring square(double x0, double y0, double side)
{
    return ringOf(genRect(x0, y0, x0 + side, y0 + side));
}

// Largest coordinate difference between two rings as point sets; 1e300 if a point of one
// has no partner in the other.
double setDistance(const Ring& a, const Ring& b)
{
    if (a.size() != b.size())
        return 1e300;
    double worst = 0.0;
    for (const Point& p : a) {
        double best = 1e300;
        for (const Point& q : b)
            best = std::min(best, std::max(std::fabs(p.x - q.x), std::fabs(p.y - q.y)));
        worst = std::max(worst, best);
    }
    return worst;
}

void roundTrip(std::uint64_t seed, long count)
{
    // The square of the gate, as given.
    const Ring unit = square(0.0, 0.0, 10.0);
    const Rings out = c2Union({unit}, C2Fill::NonZero, 6);
    CHECK(out.size() == 1);
    if (out.size() == 1) {
        CHECK(out[0].size() == 4);
        GUARANTEE("X0.1 square round trip: coordinate change", setDistance(unit, out[0]), 0.0);
        GUARANTEE("X0.1 square round trip: area change", std::fabs(c2Area(out[0]) - 100.0), 0.0);
        CHECK(c2Area(out) == 100.0 && c2Perimeter(out) == 40.0);
    }

    Rng rng(seed);
    for (long i = 0; i < count; ++i) {
        // Squares on a binary grid finer than the decimal one asked for, anywhere within
        // +/- 1000, in the 8 orientations and both directions.
        const int precision = rng.range(2, 8);
        const double step = std::ldexp(1.0, -rng.range(0, 6));          // 1 .. 1/64
        const double x0 = step * rng.range(-64000, 64000);
        const double y0 = step * rng.range(-64000, 64000);
        const double side = step * rng.range(1, 64000);
        const int k = rng.range(0, 7);
        Path p = orient8(genRect(x0, y0, x0 + side, y0 + side), k);
        if (rng.coin())
            p = reversedCopy(p);
        const Ring in = ringOf(rotatedStart(p, static_cast<std::size_t>(rng.range(0, 3))));
        const Rings got = c2Union({in}, C2Fill::NonZero, precision);
        if (got.size() != 1) {
            CHECK_MSG(false, "a square did not come back as one ring");
            continue;
        }
        // Clipper2 keeps 10^-precision; its engine scales by the next power of two, which
        // is finer than 1/64 for every precision of 2 or more.
        GUARANTEE("X0.1 square round trip: coordinate change", setDistance(in, got[0]), 0.0);
        // Whatever the direction given, the union comes back counter-clockwise.
        GUARANTEE("X0.1 square round trip: area change", std::fabs(c2Area(got[0]) - side * side), 0.0);
    }
}

void booleans()
{
    const Rings a{square(0, 0, 10)};
    const Rings b{square(5, 5, 10)};
    struct Case {
        C2Op   op;
        double area;
        std::size_t rings;
    };
    const Case cases[] = {{C2Op::Union, 175.0, 1},
                          {C2Op::Intersection, 25.0, 1},
                          {C2Op::Difference, 75.0, 1},
                          {C2Op::Xor, 150.0, 2}};
    for (const Case& c : cases) {
        const Rings r = c2Boolean(c.op, a, b, C2Fill::NonZero, 6);
        GUARANTEE("X0.2 area against the closed form", std::fabs(c2Area(r) - c.area), 0.0);
        CHECK(r.size() == c.rings);
    }
    // Disjoint operands: an empty intersection.
    CHECK(c2Boolean(C2Op::Intersection, a, {square(20, 20, 1)}, C2Fill::NonZero, 6).empty());
    // Identical operands: nothing is left of the difference.
    CHECK(c2Boolean(C2Op::Difference, a, a, C2Fill::NonZero, 6).empty());

    // Fill rules on a square given twice: the winding number inside is 2.
    const Rings twice{square(0, 0, 10), square(0, 0, 10)};
    CHECK(c2Area(c2Union(twice, C2Fill::NonZero, 6)) == 100.0);
    CHECK(c2Union(twice, C2Fill::EvenOdd, 6).empty());
    CHECK(c2Area(c2Union(twice, C2Fill::Positive, 6)) == 100.0);
    CHECK(c2Union(twice, C2Fill::Negative, 6).empty());
    Rings clockwise = twice;
    for (Ring& r : clockwise)
        std::reverse(r.begin(), r.end());
    CHECK(c2Union(clockwise, C2Fill::Positive, 6).empty());
    CHECK(c2Area(c2Union(clockwise, C2Fill::Negative, 6)) == 100.0);

    // The tree: a plate, a hole in it, an island in the hole.
    const Paths plate = genPlateWithSquareHole(10.0, 4.0);
    Rings rings{ringOf(plate[0]), ringOf(plate[1]), square(-1, -1, 2)};
    const std::vector<C2Node> tree = c2Tree(C2Op::Union, rings, {}, C2Fill::EvenOdd, 6);
    CHECK(tree.size() == 3);
    if (tree.size() == 3) {
        CHECK(tree[0].parent == -1 && tree[0].depth == 0 && c2Area(tree[0].ring) == 400.0);
        CHECK(tree[1].parent == 0 && tree[1].depth == 1 && c2Area(tree[1].ring) == -64.0);
        CHECK(tree[2].parent == 1 && tree[2].depth == 2 && c2Area(tree[2].ring) == 4.0);
    }
    const Rings flat = c2Boolean(C2Op::Union, rings, {}, C2Fill::EvenOdd, 6);
    CHECK(flat.size() == 3 && c2Area(flat) == 400.0 - 64.0 + 4.0);

    // Open subjects: a line through the plate with the hole.
    const Rings region{ringOf(plate[0]), ringOf(plate[1])};
    const Rings line{{pt(-20, 1), pt(20, 1)}};
    auto total = [](const Rings& pieces) {
        double sum = 0.0;
        for (const Ring& r : pieces)
            for (std::size_t i = 0; i + 1 < r.size(); ++i)
                sum += std::hypot(r[i + 1].x - r[i].x, r[i + 1].y - r[i].y);
        return sum;
    };
    const Rings inside = c2ClipOpen(C2Op::Intersection, line, region, C2Fill::NonZero, 6);
    const Rings outside = c2ClipOpen(C2Op::Difference, line, region, C2Fill::NonZero, 6);
    CHECK(inside.size() == 2 && outside.size() == 3);
    // Every cut is a computed intersection, rounded to the grid of the engine.
    const double g = c2Grid(6);
    GUARANTEE("X0.2 clipped length against the closed form, in grid units",
              std::fabs(total(inside) - 12.0) / g, 4.0);
    GUARANTEE("X0.2 clipped length against the closed form, in grid units",
              std::fabs(total(outside) - 28.0) / g, 6.0);
}

void offsets()
{
    const Rings a{square(0, 0, 10)};
    const int precision = 6;
    const double g = c2Grid(precision);
    CHECK(g == 1e-6 && c2Grid(2) == 0.01);

    // Miter: the square grown by 1 is the square of side 12, to the grid.
    const Rings miter = c2Inflate(a, 1.0, C2Join::Miter, C2End::Polygon, 2.0, precision, 0.0);
    CHECK(miter.size() == 1);
    GUARANTEE("X0.2 offset area against the closed form, in perimeter x grid",
              std::fabs(c2Area(miter) - 144.0) / (48.0 * g), 1.0);
    // Shrunk by 1: side 8. Shrunk by 5 or more: nothing.
    const Rings in = c2Inflate(a, -1.0, C2Join::Miter, C2End::Polygon, 2.0, precision, 0.0);
    GUARANTEE("X0.2 offset area against the closed form, in perimeter x grid",
              std::fabs(c2Area(in) - 64.0) / (32.0 * g), 1.0);
    CHECK(c2Inflate(a, -5.0, C2Join::Miter, C2End::Polygon, 2.0, precision, 0.0).empty());
    CHECK(c2Inflate(a, -6.0, C2Join::Round, C2End::Polygon, 2.0, precision, 0.0).empty());

    // Round joins are chords with their ends on the join circle (the slack a):
    // the area lies below the exact 140 + pi by at most perimeter x arc tolerance, and the
    // arc tolerance is in user units: a tolerance 100 times larger must show.
    const double exact = 140.0 + kPi;
    for (double arcTol : {1e-4, 1e-2}) {
        const Rings round = c2Inflate(a, 1.0, C2Join::Round, C2End::Polygon, 2.0, precision, arcTol);
        CHECK(round.size() == 1);
        const double deficit = exact - c2Area(round);
        const double joinLength = 2.0 * kPi;                 // the four quarter circles
        GUARANTEE("X0.2 round join deficit, in join length x arc tolerance",
                  deficit / (joinLength * (arcTol + 2.0 * g)), 1.0);
        GUARANTEE_AT_LEAST("X0.2 round join deficit is not negative, in grid units",
                           deficit / (48.0 * g), -1.0);
        // The chords really are that coarse: with the tolerance in user units the join of
        // a quarter turn at radius 1 needs about (pi / 2) / (2 acos(1 - arcTol)) chords.
        const double chords = std::ceil((kPi / 2.0) / (2.0 * std::acos(1.0 - arcTol)));
        const double points = static_cast<double>(round.empty() ? 0 : round[0].size());
        CHECK_MSG(points >= 4.0 * chords && points <= 4.0 * (chords + 3.0),
                  "points " + std::to_string(points) + ", chords per join " + std::to_string(chords));
    }

    // Open path: a segment of length 10 with round ends and half width 1 is a stadium.
    const Rings stadium = c2Inflate({{pt(0, 0), pt(10, 0)}}, 1.0, C2Join::Round, C2End::Round, 2.0,
                                    precision, 1e-4);
    CHECK(stadium.size() == 1);
    CHECK_NEAR(c2Area(stadium), 20.0 + kPi, 2.0 * kPi * 1.1e-4);
    // A closed line as a band (Joined): the square outline with half width 1, miter.
    const Rings band = c2Inflate(a, 1.0, C2Join::Miter, C2End::Joined, 2.0, precision, 0.0);
    CHECK(band.size() == 2);
    CHECK_NEAR(c2Area(band), 144.0 - 64.0, 100.0 * g);

    // Minkowski sum of a 2 x 2 square with a segment of length 10: 4 + 2 * 10.
    const Rings sum = c2MinkowskiSum(square(-1, -1, 2), {pt(0, 0), pt(10, 0)}, false, precision);
    CHECK(sum.size() == 1);
    CHECK_NEAR(c2Area(sum), 24.0, 100.0 * g);
}

void pointInRing()
{
    const Ring sq = square(0, 0, 10);
    CHECK(c2PointInRing(pt(5, 5), sq) == 1);
    CHECK(c2PointInRing(pt(15, 5), sq) == -1);
    CHECK(c2PointInRing(pt(10, 5), sq) == 0);
    CHECK(c2PointInRing(pt(0, 0), sq) == 0);
    // The vendored copy takes the sign of the cross product in doubles. Upstream truncates
    // the differences to integers, which reports "on" up to a unit away from an edge.
    CHECK(c2PointInRing(pt(0.3, 5), sq) == 1);
    CHECK(c2PointInRing(pt(-0.3, 5), sq) == -1);
    CHECK(c2PointInRing(pt(9.7, 9.7), sq) == 1);
    CHECK(c2PointInRing(pt(5, 10.0000001), sq) == -1);
    // A triangle with slanted edges, points 0.3 either side of them.
    const Ring tri{pt(0, 0), pt(10, 0), pt(0, 10)};
    const double h = 0.3 / std::sqrt(2.0);
    CHECK(c2PointInRing(pt(5 - h, 5 - h), tri) == 1);
    CHECK(c2PointInRing(pt(5 + h, 5 + h), tri) == -1);
    CHECK(c2PointInRing(pt(5, 5), tri) == 0);

    const Paths plate = genPlateWithSquareHole(10.0, 4.0);
    const Rings region{ringOf(plate[0]), ringOf(plate[1])};
    CHECK(c2PointInRings(pt(0, 0), region) == -1);            // in the hole
    CHECK(c2PointInRings(pt(7, 0), region) == 1);
    CHECK(c2PointInRings(pt(4, 0), region) == 0);             // on the hole
    CHECK(c2PointInRings(pt(11, 0), region) == -1);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 5000);
    CHECK_MSG(std::strcmp(c2Version(), "2.0.1") == 0, std::string("oracle version ") + c2Version());
    roundTrip(args.seed, args.count);
    booleans();
    offsets();
    pointInRing();
    return finish();
}
