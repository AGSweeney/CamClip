// CamClip v1. SPDX-License-Identifier: MIT
//
// Module core: Region as far as it exists before makeRegion:
// regions assembled from known simple loops through RegionAccess, their accessors, and the
// operations that keep the invariants without an arrangement (transforms, dropSmall).
//
//   I2   outer loops counter-clockwise with positive area, holes clockwise with negative
//   I5   parent, depth, exact bounds and exact signed area stored with every contour
//   I5.1 the exact bounds: every side the exact extreme rounded outward, against Real; nested
//        loops of tangent circles have nested boxes
//   I5.2 the exact bounds of arcs whose radius is beyond the doubles (|bulge| down to 2^-1074):
//        finite, and each side the exact extreme rounded outward
//   order  pre-order; siblings by start vertex; a loop starts at its smallest vertex and a
//          full circle at its leftmost point
//   T3   a rotation keeps a tolerance that is a power of two
//   F1   G14 for regions over the whole input domain (options.h):
//        assembled, transformed and located at 2^k exactly as at scale 1 wherever the
//        scaled region is inside the domain, to its edges; refused (InvalidInput, empty,
//        Outside) just beyond them (F1.7)
//   F1.5 contours whose area is below the doubles (to 2^-1060) in a region inside the domain:
//        oriented right, located right, stored area of the right sign or 0, and 0 only for an
//        exact area under 2^-1074
//   F1.6 a region moved far and back (also turned and scaled on the way) has its tolerance
//        again, bit for bit, and never one under the floor far away, for every move
//        that keeps it inside the domain; a move beyond its edge is refused

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "camclip/options.h"
#include "camclip/query.h"
#include "camclip/region.h"
#include "check.h"
#include "core/region_access.h"
#include "geom/arcmath.h"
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

bool samePoint(Point a, Point b)
{
    return a.x == b.x && a.y == b.y;
}

bool lexLess(Point a, Point b)
{
    return a.x < b.x || (a.x == b.x && a.y < b.y);
}

bool sameBox(const Box& a, const Box& b)
{
    return a.xmin == b.xmin && a.xmax == b.xmax && a.ymin == b.ymin && a.ymax == b.ymax;
}

// The invariants that do not need an arrangement to check.
void checkInvariants(const Region& region, const char* what)
{
    bool ok = true;
    const std::vector<Contour>& c = region.contours();
    for (std::size_t i = 0; i < c.size() && ok; ++i) {
        const Contour& k = c[i];
        ok = ok && k.path.closed && k.path.v.size() >= 2;
        // Parent before child, depth one more than the parent's.
        ok = ok && k.parent < static_cast<int>(i) && k.parent >= -1;
        ok = ok && k.depth == (k.parent < 0 ? 0 : c[static_cast<std::size_t>(k.parent)].depth + 1);
        ok = ok && k.isHole() == ((k.depth & 1) != 0);
        // I2 and I5.
        ok = ok && (k.isHole() ? k.area < 0.0 : k.area > 0.0);
        ok = ok && k.area == area(k.path) && sameBox(k.bounds, bounds(k.path));
        // The start is the smallest vertex; a circle of two half arcs starts leftmost.
        for (std::size_t j = 1; j < k.path.v.size(); ++j)
            ok = ok && !lexLess(k.path.v[j].p, k.path.v[0].p);
        if (k.path.v.size() == 2 && fabs(k.path.v[0].bulge) == 1.0 && k.path.v[1].bulge == k.path.v[0].bulge)
            ok = ok && k.path.v[0].p.y == k.path.v[1].p.y && k.path.v[0].p.x < k.path.v[1].p.x;
        // Pre-order: the contour before this one is its parent or lies in the subtree of an
        // earlier sibling; siblings come by start vertex.
        if (i > 0) {
            int up = static_cast<int>(i) - 1;
            while (up >= 0 && c[static_cast<std::size_t>(up)].depth > k.depth)
                up = c[static_cast<std::size_t>(up)].parent;
            // up is now the parent or the previous sibling.
            ok = ok && up >= -1;
            if (up >= 0 && up != k.parent) {
                const Contour& sib = c[static_cast<std::size_t>(up)];
                ok = ok && sib.parent == k.parent && !lexLess(k.path.v[0].p, sib.path.v[0].p);
            }
        } else {
            ok = ok && k.parent == -1;
        }
    }
    CHECK_MSG(ok, what);
}

Path circleAt(double x, double y, double r)
{
    return genCircle(pt(x, y), r);
}

void fixedRegion()
{
    // A plate with two holes; the left hole holds an island with a hole of its own. The
    // loops are given in a mixed order, some the wrong way round, started anywhere.
    //   0 island (in the left hole)   1 plate   2 right hole   3 left hole   4 hole in the island
    Paths loops;
    loops.push_back(reversedCopy(genRect(-6, -2, -2, 2)));                 // island, clockwise
    loops.push_back(rotatedStart(genRect(-10, -5, 10, 5), 2));             // plate
    loops.push_back(circleAt(5, 0, 2));                                    // hole given ccw
    loops.push_back(rotatedStart(genRect(-8, -4, -1, 4), 1));              // hole given ccw
    loops.push_back(orient8(circleAt(0, 4, 1), 1));                        // circle (-4, 0) r 1, turned
    const std::vector<int> parent = {3, -1, 1, 1, 0};
    const Region r = RegionAccess::assemble(loops, parent, 1e-9, Status::Repaired);
    CHECK(r.size() == 5 && !r.empty() && r.status() == Status::Repaired && r.tolerance() == 1e-9);
    checkInvariants(r, "fixed region");
    // Order: plate, left hole (start (-8, -4)), island, its hole, right hole (start (3, 0)).
    CHECK(r[0].depth == 0 && r[0].parent == -1 && samePoint(r[0].path.v[0].p, pt(-10, -5)));
    CHECK(r[1].depth == 1 && r[1].parent == 0 && samePoint(r[1].path.v[0].p, pt(-8, -4)));
    CHECK(r[2].depth == 2 && r[2].parent == 1 && samePoint(r[2].path.v[0].p, pt(-6, -2)));
    CHECK(r[3].depth == 3 && r[3].parent == 2 && samePoint(r[3].path.v[0].p, pt(-5, 0)));
    CHECK(r[4].depth == 1 && r[4].parent == 0 && samePoint(r[4].path.v[0].p, pt(3, 0)));
    CHECK(r[0].area == 200.0 && r[1].area == -56.0 && r[2].area == 16.0);
    CHECK_NEAR(r[3].area, -kPi, 1e-15);
    CHECK_NEAR(r[4].area, -4.0 * kPi, 4e-15);
    CHECK(r[3].path.v[0].bulge == -1.0 && r[4].path.v[0].bulge == -1.0);   // holes run clockwise
    CHECK_NEAR(r.area(), 200.0 - 56.0 + 16.0 - kPi - 4.0 * kPi, 1e-13);
    CHECK(sameBox(r.bounds(), Box{-10, -5, 10, 5}));
    CHECK(sameBox(r[4].bounds, Box{3, -2, 7, 2}));
    CHECK(r.segmentCount() == 4 + 4 + 4 + 2 + 2);
    const Paths all = r.paths();
    CHECK(all.size() == 5 && samePoint(all[2].v[0].p, pt(-6, -2)) && all[2].closed);

    CHECK(r.children(0) == std::vector<int>({1, 4}) && r.children(1) == std::vector<int>({2}));
    CHECK(r.children(4).empty() && r.children(-1) == std::vector<int>({0}));
    CHECK(r.outerContours() == std::vector<int>({0, 2}));

    // component: an outer loop with its holes, not the islands.
    const Region plate = r.component(0);
    CHECK(plate.size() == 3 && plate.status() == Status::Repaired && plate.tolerance() == 1e-9);
    checkInvariants(plate, "component 0");
    CHECK_NEAR(plate.area(), 200.0 - 56.0 - 4.0 * kPi, 1e-13);
    const Region island = r.component(2);
    CHECK(island.size() == 2 && island[0].depth == 0 && island[1].parent == 0);
    checkInvariants(island, "component 2");
    CHECK_NEAR(island.area(), 16.0 - kPi, 1e-14);
    CHECK(r.component(1).empty() && r.component(-1).empty() && r.component(9).empty());

    // subtree: a contour with everything in it. Of a hole: the space of the hole.
    const Region whole = r.subtree(0);
    CHECK(whole.size() == 5 && whole.area() == r.area());
    const Region inIsland = r.subtree(2);
    CHECK(inIsland.size() == 2 && inIsland[0].area == 16.0);
    checkInvariants(inIsland, "subtree 2");
    const Region space = r.subtree(1);
    CHECK(space.size() == 3);
    checkInvariants(space, "subtree of a hole");
    CHECK(space[0].area == 56.0 && space[1].area == -16.0 && space[1].depth == 1 && space[2].depth == 2);
    CHECK_NEAR(space.area(), 56.0 - 16.0 + kPi, 1e-13);
    CHECK(r.subtree(4).size() == 1 && r.subtree(4)[0].area > 0.0 && r.subtree(7).empty());

    // dropSmall: an outer loop under the limit goes with all inside it; so does a hole.
    CHECK(dropSmall(r, 1.0).size() == 5);
    const Region noPin = dropSmall(r, 4.0);                 // the hole of area pi
    CHECK(noPin.size() == 4 && noPin.status() == Status::Repaired);
    checkInvariants(noPin, "dropSmall 4");
    CHECK_NEAR(noPin.area(), 200.0 - 56.0 + 16.0 - 4.0 * kPi, 1e-13);
    const Region noIsland = dropSmall(r, 20.0);             // pi, 4 pi and the island of 16
    CHECK(noIsland.size() == 2 && noIsland[1].area == -56.0);
    checkInvariants(noIsland, "dropSmall 20");
    const Region plain = dropSmall(r, 100.0);               // the left hole with all in it
    CHECK(plain.size() == 1 && plain.area() == 200.0);
    CHECK(dropSmall(r, 1000.0).empty());

    // Transforms.
    const Region moved = translated(r, 100.0, -50.0);
    checkInvariants(moved, "translated");
    CHECK(moved.size() == 5 && moved.area() == r.area() && samePoint(moved[0].path.v[0].p, pt(90, -55)));
    CHECK(moved.tolerance() == 1e-9 && moved.status() == Status::Repaired);
    const Region twice = transformed(r, Transform::scale(2.0));
    checkInvariants(twice, "scaled");
    CHECK(twice.area() == 4.0 * r.area() && twice.tolerance() == 2e-9);
    CHECK(sameBox(twice.bounds(), Box{-20, -10, 20, 10}));
    // A quarter turn: the order of siblings and every start vertex change.
    const Region turned = transformed(r, Transform::rotate(kPi / 2));
    checkInvariants(turned, "quarter turn");
    CHECK(turned.area() == r.area() && sameBox(turned.bounds(), Box{-5, -10, 5, 10}));
    CHECK(samePoint(turned[0].path.v[0].p, pt(-5, -10)));
    CHECK(samePoint(turned[1].path.v[0].p, pt(-4, -8)) && turned[1].area == -56.0);     // left hole, now below
    CHECK(turned[4].depth == 1 && samePoint(turned[4].path.v[0].p, pt(-2, 5)));         // right hole: leftmost
    CHECK(samePoint(turned[3].path.v[0].p, pt(-1, -4)) && samePoint(turned[3].path.v[1].p, pt(1, -4)));
    // A mirror reverses every loop, so that outer loops stay counter-clockwise.
    const Region mirrored = transformed(r, Transform::mirrorY());
    checkInvariants(mirrored, "mirror");
    CHECK_NEAR(mirrored.area(), r.area(), 1e-13);          // the siblings are summed in another order
    CHECK(mirrored[0].area == 200.0);
    CHECK(mirrored[1].depth == 1 && samePoint(mirrored[1].path.v[0].p, pt(-7, 0)));     // the round hole
    const Region any = transformed(r, Transform::rotate(0.3, pt(2, 1)));
    checkInvariants(any, "rotation");
    CHECK_NEAR(any.area(), r.area(), 1e-12);
    CHECK(transformed(r, Transform::scale(0.0)).empty() &&
          transformed(r, Transform::scale(0.0)).status() == Status::InvalidInput);

    // What is not a forest of closed loops is refused.
    CHECK(RegionAccess::assemble(loops, {3, -1, 1, 1}, 0.0).status() == Status::InvalidInput);
    CHECK(RegionAccess::assemble(loops, {3, -1, 1, 0, 0}, 0.0).empty());             // a cycle
    CHECK(RegionAccess::assemble(loops, {3, -1, 1, 1, 9}, 0.0).empty());
    Paths open = loops;
    open[1].closed = false;
    CHECK(RegionAccess::assemble(open, parent, 0.0).status() == Status::InvalidInput);

    // adopt takes contours as they are.
    const Region copy = RegionAccess::adopt(r.contours(), 5e-7, Status::Fallback);
    CHECK(copy.size() == 5 && copy.status() == Status::Fallback && copy.tolerance() == 5e-7);
    checkInvariants(copy, "adopt");

    const Region nothing;
    CHECK(nothing.empty() && nothing.area() == 0.0 && nothing.bounds().empty() && nothing.paths().empty());
    CHECK(nothing.status() == Status::Ok && nothing.tolerance() == 0.0 && nothing.segmentCount() == 0);
    CHECK(translated(nothing, 1, 1).empty() && dropSmall(nothing, 1).empty());
}

void randomRegions(Rng& rng, long count)
{
    for (long i = 0; i < count; ++i) {
        const Point centre = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        Paths loops = randomLoopWithHoles(rng, rng.range(3, 30), centre, 5.0, 30.0, 0.6, 4);
        std::vector<int> parent(loops.size(), 0);
        parent[0] = -1;
        // Any direction, any start.
        Real net = 0;
        for (std::size_t k = 0; k < loops.size(); ++k) {
            net += refAreaR(loops[k]);                       // outer positive, holes negative
            if (rng.coin())
                loops[k] = reversedCopy(loops[k]);
            loops[k] = rotatedStart(loops[k], static_cast<std::size_t>(rng.range(0, static_cast<int>(loops[k].v.size()) - 1)));
        }
        const Region r = RegionAccess::assemble(loops, parent, 0.0);
        CHECK(r.size() == loops.size() && r.status() == Status::Ok);
        checkInvariants(r, "random region");
        GUARANTEE("G11 area of a region, relative",
                  static_cast<double>(fabs(r.area() - net) / net), 1e-13);
        CHECK(sameBox(r.bounds(), r[0].bounds));
        CHECK(r.outerContours().size() == 1 && r.children(0).size() == loops.size() - 1);
        CHECK(r.component(0).size() == r.size());

        // A similarity keeps the invariants and scales the measures.
        Transform t = Transform::rotate(rng.uniform(-4.0, 4.0), pt(rng.uniform(-9, 9), rng.uniform(-9, 9)));
        const double f = std::exp(rng.uniform(-2.0, 2.0));
        t.a *= f; t.b *= f; t.tx *= f; t.ty *= f;
        t.mirror = rng.coin();
        const Region q = transformed(r, t);
        CHECK(q.size() == r.size());
        checkInvariants(q, "transformed random region");
        GUARANTEE("T2.1 area of a transformed region, relative",
                  fabs(q.area() - f * f * r.area()) / (f * f * r.area()), 1e-12);
        // A power of two is exact; so are the stored areas.
        const int e = rng.range(-10, 10);
        const Region s = transformed(r, Transform::scale(ldexp(1.0, e)));
        checkInvariants(s, "scaled random region");
        bool exact = s.size() == r.size();
        for (std::size_t k = 0; exact && k < r.size(); ++k) {
            exact = s[k].area == ldexp(r[k].area, 2 * e) && s[k].path.v.size() == r[k].path.v.size();
            for (std::size_t j = 0; exact && j < r[k].path.v.size(); ++j)
                exact = s[k].path.v[j].p.x == ldexp(r[k].path.v[j].p.x, e) &&
                        s[k].path.v[j].bulge == r[k].path.v[j].bulge;
        }
        CHECK(exact);
        // dropSmall with a limit between the areas of the holes.
        if (r.size() > 2) {
            const double limit = 0.5 * (fabs(r[1].area) + fabs(r[2].area));
            const Region d = dropSmall(r, limit);
            checkInvariants(d, "dropSmall random region");
            bool ok = d.size() >= 2 && d.size() < r.size();
            for (std::size_t k = 0; k < d.size(); ++k)
                ok = ok && fabs(d[k].area) >= limit;
            CHECK(ok);
        }
    }
}

} // namespace

// T3 the tolerance of a rotated region. The scale of a rotation is sqrt(a^2 + b^2) of the
// rounded cosine and sine, 1 - 2^-53 for many angles, and a tolerance that is a power of two
// came out as one less a unit: 169 of 1000 rotations. It is now the power of two, also
// after a power-of-two scale on top; any other scale still multiplies it.
void rotatedTolerance()
{
    const double tol = ldexp(1.0, -30);
    const Region r = RegionAccess::assemble({circle(pt(0, 0), 1.0), rect(-3, -3, 3, 3)}, {1, -1}, tol);
    CHECK(r.size() == 2 && r.tolerance() == tol);
    long wrong = 0;
    for (int i = 0; i < 1000; ++i) {
        const int e = (i % 21) - 10;
        Transform t = Transform::rotate(0.001 * i, pt(0.25 * (i % 7), -0.5 * (i % 5)));
        const double f = ldexp(1.0, e);
        t.a *= f; t.b *= f; t.tx *= f; t.ty *= f;
        t.mirror = (i % 3) == 0;
        if (transformed(r, t).tolerance() != ldexp(tol, e))
            ++wrong;
    }
    CHECK_MSG(wrong == 0, "T3.1 a rotation keeps a power-of-two tolerance");
    CHECK(transformed(r, Transform::rotate(0.009)).tolerance() == tol);           // the reported case
    CHECK(transformed(r, Transform::scale(3.0)).tolerance() == 3.0 * tol);
    Transform t = Transform::rotate(0.3);
    t.a *= 1.5; t.b *= 1.5;
    const double scale = sqrt(t.a * t.a + t.b * t.b);
    CHECK(transformed(r, t).tolerance() == tol * scale);
}

// F1. G14 for regions over the whole input domain (options.h): for
// every 2^k that keeps the region inside it (largest coordinate at most 2^250, half diagonal
// of the box in [2^-250, 2^250], decided here in Real), a region assembled from loops
// scaled by 2^k, and
// the region at scale 1 transformed by 2^k, are the region at scale 1 scaled, bit for bit:
// every vertex and bulge, parent, depth, bounds and stored area (the area scaled once, so
// that it rounds as the area of the scaled loop does: 0 or infinite where it is beyond the
// doubles), outer loops counter-clockwise and holes clockwise, and locate of scaled points at
// a scaled tol gives the same answer. Before, finishContours took the orientation from the
// sign of the area, which is 0 below about 2^-545: every outer loop was turned clockwise.
namespace {

Paths scaledLoops(const Paths& loops, int k)
{
    Paths out = loops;
    for (Path& p : out)
        for (Vertex& v : p.v) {
            v.p.x = ldexp(v.p.x, k);
            v.p.y = ldexp(v.p.y, k);
        }
    return out;
}

// The number of ways in which s differs from base scaled by 2^k.
long scaledDifferences(const Region& base, const Region& s, int k)
{
    if (s.size() != base.size())
        return 1000000;
    long bad = 0;
    for (std::size_t i = 0; i < base.size(); ++i) {
        const Contour& a = base[i];
        const Contour& b = s[i];
        if (a.parent != b.parent || a.depth != b.depth || a.path.v.size() != b.path.v.size()) {
                        ++bad;
            continue;
        }
        for (std::size_t j = 0; j < a.path.v.size(); ++j)
            if (b.path.v[j].p.x != ldexp(a.path.v[j].p.x, k) || b.path.v[j].p.y != ldexp(a.path.v[j].p.y, k) ||
                b.path.v[j].bulge != a.path.v[j].bulge)
                                ++bad;
        if (b.bounds.xmin != ldexp(a.bounds.xmin, k) || b.bounds.xmax != ldexp(a.bounds.xmax, k) ||
            b.bounds.ymin != ldexp(a.bounds.ymin, k) || b.bounds.ymax != ldexp(a.bounds.ymax, k))
                        ++bad;
        if (!(b.area == ldexp(a.area, 2 * k)))
                        ++bad;
        // The orientation, decided at every scale, of the loop on its own: a loop of
        // a region inside the domain may be smaller than its floor, so not by the
        // public isCounterClockwise, which refuses such a loop.
        if ((detail::pathOrientation(b.path) > 0) == b.isHole())
                        ++bad;
    }
    return bad;
}

void scaledRegions(Rng& rng)
{
    std::vector<std::pair<Paths, std::vector<int>>> cases;
    {
        Paths loops;
        loops.push_back(reversedCopy(genRect(-6, -2, -2, 2)));
        loops.push_back(rotatedStart(genRect(-10, -5, 10, 5), 2));
        loops.push_back(circleAt(5, 0, 2));
        loops.push_back(rotatedStart(genRect(-8, -4, -1, 4), 1));
        loops.push_back(orient8(circleAt(0, 4, 1), 1));
        cases.push_back({loops, {3, -1, 1, 1, 0}});
        cases.push_back({Paths{circleAt(0, 0, 5)}, {-1}});             // the circle of the report
    }
    for (int i = 0; i < 12; ++i) {
        Paths loops = randomLoopWithHoles(rng, rng.range(3, 20), pt(rng.uniform(-20, 20), rng.uniform(-20, 20)), 5.0,
                                          30.0, 0.6, 3);
        std::vector<int> parent(loops.size(), 0);
        parent[0] = -1;
        for (Path& p : loops)
            if (rng.coin())
                p = reversedCopy(p);
        cases.push_back({loops, parent});
    }
    // Every 10th exponent from -270 to 270, and every one near the two edges of the domain
    // for these regions (just inside and just outside).
    std::vector<int> scales;
    for (int k = -270; k <= 270; k += 10)
        scales.push_back(k);
    for (int k = -260; k <= -240; ++k)
        scales.push_back(k);
    for (int k = 238; k <= 256; ++k)
        scales.push_back(k);
    long assembled = 0, transformedBad = 0, tolBad = 0, located = 0, locateBad = 0, cases1 = 0;
    long refused = 0, notRefused = 0, lowest = 1000, highest = -1000;
    const Real top = ldexp(1.0L, 250), bottom = ldexp(1.0L, -250);
    for (const auto& c : cases) {
        const double eps = tolerance(bounds(c.first));
        const Region base = RegionAccess::assemble(c.first, c.second, eps);
        CHECK(base.size() == c.first.size() && base.status() == Status::Ok);
        const Box bb = base.bounds();
        // The stored loops: a full circle is split at its leftmost and rightmost points, which
        // can lie farther out than the given vertices.
        Real largest = 0;
        for (const Contour& k : base.contours())
            for (const Vertex& v : k.path.v)
                largest = std::max(largest, static_cast<Real>(std::max(fabs(v.p.x), fabs(v.p.y))));
        const Real half = 0.5L * hypot(static_cast<Real>(bb.xmax) - bb.xmin,
                                                   static_cast<Real>(bb.ymax) - bb.ymin);
        std::vector<Point> probes;
        for (int j = 0; j < 40; ++j)
            probes.push_back(pt(rng.uniform(bb.xmin, bb.xmax), rng.uniform(bb.ymin, bb.ymax)));
        std::vector<Location> want;
        for (const Point& p : probes)
            want.push_back(locate(base, p, eps));
        for (int k : scales) {
            const Real f = ldexp(1.0L, k);
            const bool inside = largest * f <= top && half * f <= top && half * f >= bottom;
            if (!inside) {
                // Refused: transformed out of the domain (InvalidInput, empty); assembled there
                // (the library's own way in, which does not refuse) it is outside the domain
                // and every public function refuses it: nothing located.
                const Region s = RegionAccess::assemble(scaledLoops(c.first, k), c.second, ldexp(eps, k));
                const Region t = transformed(base, Transform::scale(ldexp(1.0, k)));
                const Point q = pt(ldexp(probes[0].x, k), ldexp(probes[0].y, k));
                if (!inDomain(s) && t.empty() && t.status() == Status::InvalidInput &&
                    locate(s, q, ldexp(eps, k)) == Location::Outside)
                    ++refused;
                else
                    ++notRefused;
                continue;
            }
            lowest = std::min(lowest, static_cast<long>(k));
            highest = std::max(highest, static_cast<long>(k));
            ++cases1;
            const Region s = RegionAccess::assemble(scaledLoops(c.first, k), c.second, ldexp(eps, k));
            assembled += scaledDifferences(base, s, k);
            const Region t = transformed(base, Transform::scale(ldexp(1.0, k)));
            transformedBad += scaledDifferences(base, t, k);
            if (t.tolerance() != ldexp(eps, k) || s.tolerance() != ldexp(eps, k))
                ++tolBad;
            for (std::size_t j = 0; j < probes.size(); ++j) {
                ++located;
                const Point q = pt(ldexp(probes[j].x, k), ldexp(probes[j].y, k));
                // A probe of the box beyond the largest vertex can lie beyond 2^250: refused.
                const bool qInside = fabs(q.x) <= ldexp(1.0, 250) && fabs(q.y) <= ldexp(1.0, 250);
                if (locate(s, q, ldexp(eps, k)) != (qInside ? want[j] : Location::Outside))
                    ++locateBad;
            }
        }
    }
    std::printf("F1: %zu regions at %zu scales, inside the domain from 2^%ld to 2^%ld (%ld cases), %ld located "
                "points; %ld refused beyond its edges\n",
                cases.size(), scales.size(), lowest, highest, cases1, located, refused);
    GUARANTEE("F1.1 assembled at 2^k differing from 2^k x assembled", static_cast<double>(assembled), 0.0);
    GUARANTEE("F1.2 transformed by 2^k differing from 2^k x region", static_cast<double>(transformedBad), 0.0);
    GUARANTEE("F1.3 tolerance not scaled exactly", static_cast<double>(tolBad), 0.0);
    GUARANTEE("F1.4 locate at 2^k differing", static_cast<double>(locateBad), 0.0);
    GUARANTEE("F1.7 scaled out of the domain and not refused", static_cast<double>(notRefused), 0.0);
    CHECK(cases1 > 0 && refused > 0 && lowest <= -250 && highest >= 240);

    // The report: a circle of radius 5 at 2^-550 had an area of 0 in doubles and must be
    // counter-clockwise as an outer loop, its centre inside. At the lower edge of the domain
    // (radius 5 2^-252, half diagonal 1.77 2^-250) it is; at 2^-550 and 1e-300 it is outside the
    // domain and refused by locate.
    {
        const double s = ldexp(1.0, -252);
        const Region r = RegionAccess::assemble({genCircle(pt(0, 0), 5.0 * s)}, {-1}, s * 1e-9);
        CHECK(r.size() == 1 && r[0].path.v[0].bulge > 0.0);
        CHECK(locate(r, pt(0, 0), s * 1e-9) == Location::Inside);
        CHECK(locate(r, pt(6.0 * s, 0), s * 1e-9) == Location::Outside);
    }
    for (double s : {ldexp(1.0, -550), 1e-300}) {
        const Region r = RegionAccess::assemble({genCircle(pt(0, 0), 5.0 * s)}, {-1}, s * 1e-9);
        CHECK(!inDomain(r) && locate(r, pt(0, 0), s * 1e-9) == Location::Outside);
    }
}


// F1.5: the stored area of a loop under the doubles. A square of side 10 with a square hole
// of side 4 and an island circle, scaled by 2^k for k from -1060 to -500, beside an outer
// square from (1, 1) to (2, 2) that puts the region inside the domain (the box of a
// region has a half diagonal of at least 2^-250; its loops may be as small as they like): the
// orientation of every contour is right (it is decided in units of the loop), the centre
// of the ring is Inside and the centre of the hole Outside down to 2^-1000, and the stored
// area has the sign of the orientation, or is 0 only when the exact area is below the
// smallest positive double 2^-1074 (region.h; it cannot be a nonzero double there).
void tinyAreas()
{
    long wrongWay = 0, wrongSign = 0, zeroAbove = 0, located = 0, wrongLocation = 0, zeros = 0;
    for (int k = -1060; k <= -500; ++k) {
        const double s = ldexp(1.0, k);
        Paths loops;
        loops.push_back(genRect(0, 0, 10.0 * s, 10.0 * s));
        loops.push_back(genRect(3.0 * s, 3.0 * s, 7.0 * s, 7.0 * s));
        loops.push_back(genCircle(pt(5.0 * s, 5.0 * s), 1.0 * s));
        loops.push_back(genRect(1, 1, 2, 2));
        const Real unit = ldexp(1.0L, 2 * k);              // exact areas in units of s^2
        const Real exact[] = {100.0L * unit, 16.0L * unit, 3.14159265358979323846L * unit};
        Box box;
        for (const Path& p : loops)
            detail::extendBox(box, detail::pathBounds(p));
        const Region r = RegionAccess::assemble(loops, {-1, 0, 1, -1}, tolerance(box));
        CHECK(r.size() == 4 && r.status() == Status::Ok);
        if (r.size() != 4)
            continue;
        for (std::size_t i = 0; i < 3; ++i) {                          // the tiny loops come first
            const Contour& c = r[i];
            const int want = c.isHole() ? -1 : 1;
            if (detail::pathOrientation(c.path) != want)
                ++wrongWay;
            if (c.area == 0.0) {
                ++zeros;
                if (!(exact[c.depth] < ldexp(1.0L, -1074)))
                    ++zeroAbove;
            } else if ((c.area > 0.0 ? 1 : -1) != want) {
                ++wrongSign;
            }
        }
        if (k >= -1000) {
            located += 2;
            // At a tol of the size of the tiny loops (the region's own eps is that of its box).
            if (locate(r, pt(1.5 * s, 1.5 * s), 1e-3 * s) != Location::Inside)
                ++wrongLocation;
            if (locate(r, pt(3.5 * s, 3.5 * s), 1e-3 * s) != Location::Outside)
                ++wrongLocation;
        }
    }
    std::printf("F1.5: 561 scales 2^-1060 to 2^-500, %ld contours with an area of 0 (exact area under 2^-1074), "
                "%ld points located\n",
                zeros, located);
    GUARANTEE("F1.5 contours the wrong way round", static_cast<double>(wrongWay), 0.0);
    GUARANTEE("F1.5 stored area of the wrong sign", static_cast<double>(wrongSign), 0.0);
    GUARANTEE("F1.5 stored area 0 for an exact area of 2^-1074 or more", static_cast<double>(zeroAbove), 0.0);
    GUARANTEE("F1.5 locate wrong", static_cast<double>(wrongLocation), 0.0);
    CHECK(zeros > 0);
}

// F1.6: a region moved far and back has its tolerance again (G14). Regions with holes and
// arcs, near the origin with eps = tolerance(box), moved by 2^j sizes (j from 10 to 240: every
// move that keeps them inside the domain; a move by 2^250 sizes is refused,
// in a random direction, the move back exactly the opposite) and back, also through a
// rotation and a power-of-two scaling on the way: the tolerance at the far place is at least
// the floor there, and back home it is that of the region bit for bit (2^k times it after a
// scaling by 2^k). dropSmall, component and subtree of a moved region keep the same pair.
void toleranceRoundTrip(Rng& rng)
{
    long cases = 0, belowFloor = 0, notBack = 0;
    for (int i = 0; i < 40; ++i) {
        Paths loops = randomLoopWithHoles(rng, rng.range(3, 12), pt(rng.uniform(-20, 20), rng.uniform(-20, 20)), 5.0,
                                          30.0, 0.6, 2);
        std::vector<int> parent(loops.size(), 0);
        parent[0] = -1;
        const Region r = RegionAccess::assemble(loops, parent, tolerance(bounds(loops)));
        CHECK(r.status() == Status::Ok);
        const Box bb = r.bounds();
        const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
        {
            const Region beyond = translated(r, ldexp(size, 250), 0.0);
            CHECK(beyond.empty() && beyond.status() == Status::InvalidInput);
        }
        for (int j = 10; j <= 240; j += 10) {
            const double ang = rng.uniform(0, 2.0 * kPi);
            const double dx = ldexp(size, j) * cos(ang), dy = ldexp(size, j) * sin(ang);
            const int k = rng.range(-8, 8);
            const Region far = translated(r, dx, dy);
            if (far.tolerance() < minTolerance(far.bounds()))
                ++belowFloor;
            Region back = translated(far, -dx, -dy);
            if (back.tolerance() != r.tolerance())
                ++notBack;
            // Through a rotation by a quarter turn and a scaling by 2^k far away.
            const Region turned = transformed(far, Transform::rotate(0.5 * kPi));
            const Region scaled = transformed(turned, Transform::scale(ldexp(1.0, k)));
            if (scaled.tolerance() < minTolerance(scaled.bounds()))
                ++belowFloor;
            const Region unscaled = transformed(scaled, Transform::scale(ldexp(1.0, -k)));
            const Region unturned = transformed(unscaled, Transform::rotate(-0.5 * kPi));
            const Box ub = unturned.bounds();
            back = translated(unturned, -0.5 * (ub.xmin + ub.xmax) + 0.5 * (bb.xmin + bb.xmax),
                              -0.5 * (ub.ymin + ub.ymax) + 0.5 * (bb.ymin + bb.ymax));
            if (back.tolerance() != r.tolerance())
                ++notBack;
            // The pieces of a far region carry its pair of tolerances.
            for (const Region& piece : {dropSmall(far, 0.0), far.component(0), far.subtree(0)}) {
                if (piece.tolerance() != far.tolerance())
                    ++notBack;
                if (translated(piece, -dx, -dy).tolerance() != r.tolerance())
                    ++notBack;
            }
            cases += 6;
        }
    }
    std::printf("F1.6: %ld regions moved far and back\n", cases);
    GUARANTEE("F1.6 tolerance far away under the floor there", static_cast<double>(belowFloor), 0.0);
    GUARANTEE("F1.6 tolerance back home differing from the region's", static_cast<double>(notBack), 0.0);
}
} // namespace

// ---- I5.1 exact bounds: every side of bounds(path), and so of a
// contour's stored box, is the exact extreme of the path rounded outward to a double. Checked
// against Real (64-bit significand, independent of the library's exact decisions): the
// extreme of each arc is formed from its centre and radius in Real, with its membership
// on the arc decided by the angles, and points sampled along the arc; a side may not be inside
// the extreme, nor a whole unit of the last place outside it, beyond the Real error
// (4 units of its last place). Arcs whose circle's extreme lies just beyond or just before an
// end (by 1e-16 to 1e-9 of a turn), where a rounded decision goes wrong, are a third of the
// cases. And the verifier's regions (circles tangent inside a square's side at a stored point,
// vz_tree cases 57 and 257): every child's stored box inside its parent's (a circle's extreme 1.1e-16 radians beyond the
// arc's end must not count, or a hole's box sticks one unit out of its outer loop's).
void exactBounds(Rng& rng, long count)
{
    using L = Real;
    const L pi = realPi();
    long arcs = 0, inside = 0, loose = 0, outside = 0;
    double worstLoose = 0.0, worstGap = 0.0;
    auto ulpOf = [](double x) { return std::nextafter(fabs(x), HUGE_VAL) - fabs(x); };
    for (long i = 0; i < count; ++i) {
        const int k = rng.range(-200, 200);
        const double s = ldexp(1.0, k);
        Point a, b;
        double bulge = 0.0;
        if (i % 3 == 0) {
            // An end next to an axis extreme of the circle.
            const double r = rng.uniform(0.1, 4.0) * s;
            const Point c = pt(rng.uniform(-4.0, 4.0) * s, rng.uniform(-4.0, 4.0) * s);
            const double axisAngle = 0.5 * kPi * rng.range(0, 3);
            const double off = (rng.coin() ? 1.0 : -1.0) * std::pow(10.0, rng.uniform(-16.0, -9.0)) * 2.0 * kPi;
            const double sweep = rng.uniform(0.1, 3.0) * (rng.coin() ? 1.0 : -1.0);
            const double a0 = axisAngle + off - (rng.coin() ? 0.0 : sweep);
            a = pt(c.x + r * cos(a0), c.y + r * sin(a0));
            b = pt(c.x + r * cos(a0 + sweep), c.y + r * sin(a0 + sweep));
            bulge = tan(sweep / 4.0);
        } else {
            a = pt(rng.uniform(-4.0, 4.0) * s, rng.uniform(-4.0, 4.0) * s);
            b = pt(rng.uniform(-4.0, 4.0) * s, rng.uniform(-4.0, 4.0) * s);
            bulge = rng.coin(0.8) ? rng.uniform(-1.0, 1.0) : rng.uniform(-8.0, 8.0);
        }
        if (bulge == 0.0 || samePoint(a, b))
            continue;
        Path p;
        p.closed = false;
        camclip::Vertex va, vb;
        va.p = a;
        va.bulge = bulge;
        vb.p = b;
        p.v = {va, vb};
        const Box B = bounds(p);
        ++arcs;
        // The arc in Real: centre, radius, start angle and signed sweep.
        const L dx = static_cast<L>(b.x) - a.x, dy = static_cast<L>(b.y) - a.y;
        const L kk = (1.0L - static_cast<L>(bulge) * bulge) / (4.0L * bulge);
        const L cx = 0.5L * (static_cast<L>(a.x) + b.x) - dy * kk, cy = 0.5L * (static_cast<L>(a.y) + b.y) + dx * kk;
        const L r = sqrt(dx * dx + dy * dy) * (1.0L + static_cast<L>(bulge) * bulge) / (4.0L * fabs(static_cast<L>(bulge)));
        const L t0 = atan2(static_cast<L>(a.y) - cy, static_cast<L>(a.x) - cx);
        const L sw = 4.0L * atan(static_cast<L>(bulge));
        // The extremes of the arc: its ends and the axis extremes of its circle within its sweep.
        L ext[4] = {std::min<L>(a.x, b.x), std::max<L>(a.x, b.x), std::min<L>(a.y, b.y), std::max<L>(a.y, b.y)};
        for (int q = 0; q < 4; ++q) {
            const L ang = 0.5L * pi * q;             // +x, +y, -x, -y
            L rel = (ang - t0) / sw;                 // the fraction of the sweep at that angle
            const L turn = 2.0L * pi / fabs(sw);
            rel = rel - floor(rel / turn) * turn;
            if (rel > 1.0L)
                continue;
            if (q == 0)
                ext[1] = std::max(ext[1], cx + r);
            if (q == 1)
                ext[3] = std::max(ext[3], cy + r);
            if (q == 2)
                ext[0] = std::min(ext[0], cx - r);
            if (q == 3)
                ext[2] = std::min(ext[2], cy - r);
        }
        const double side[4] = {B.xmin, B.xmax, B.ymin, B.ymax};
        for (int q = 0; q < 4; ++q) {
            const L e = ext[q];
            // The Real error: a few units of the last place of the largest term the
            // extreme is formed from (centre and radius cancel where the extreme is small).
            const L big = std::max({fabs(e), r, fabs(cx), fabs(cy), fabs(dx * kk), fabs(dy * kk)});
            const L tol = 16.0L * ldexp(1.0L, ilogb(big) - 63);
            const bool low = q % 2 == 0;                     // xmin, ymin: the side at or below e
            const double sd = side[q];
            if (low ? (sd > e + tol) : (sd < e - tol)) {
                if (++inside <= 10)
                    std::printf("I5.1 inside: a (%a, %a) b (%a, %a) bulge %a side %d %a extreme %.21Lg\n", a.x, a.y, b.x, b.y, bulge, q, sd, static_cast<long double>(e));
            }
            if (tol < ulpOf(sd) / 16.0)
                worstGap = std::max(worstGap, static_cast<double>(fabs(e - sd) / ulpOf(sd)));
            const double next = low ? std::nextafter(sd, HUGE_VAL) : std::nextafter(sd, -HUGE_VAL);
            if (low ? (next <= e - tol) : (next >= e + tol)) {
                if (++loose <= 10)
                    std::printf("I5.1 loose: a (%a, %a) b (%a, %a) bulge %a side %d %a extreme %.21Lg\n", a.x, a.y, b.x, b.y, bulge, q, sd, static_cast<long double>(e));
                worstLoose = std::max(worstLoose, static_cast<double>(fabs(e - sd) / ulpOf(sd)));
            }
        }
        // Points along the arc inside the box.
        for (int j = 0; j <= 16; ++j) {
            const L ang = t0 + sw * j / 16.0L;
            const L x = cx + r * cos(ang), y = cy + r * sin(ang);
            const L tol = 8.0L * ldexp(1.0L, ilogb(fabs(r) + fabs(cx) + fabs(cy)) - 63);
            if (x < B.xmin - tol || x > B.xmax + tol || y < B.ymin - tol || y > B.ymax + tol)
                ++outside;
        }
    }
    std::printf("I5.1: %ld arcs, %ld sides inside the exact extreme, %ld more than a unit outside it (worst %.3g units), %ld points "
                "outside the box\n",
                arcs, inside, loose, worstLoose, outside);
    GUARANTEE("I5.1 sides of bounds inside the exact extreme", static_cast<double>(inside), 0.0);
    GUARANTEE("I5.1 sides of bounds a unit or more outside the exact extreme", static_cast<double>(loose), 0.0);
    GUARANTEE("I5.1 arc points outside bounds", static_cast<double>(outside), 0.0);
    // Where the Real extreme is accurate to 1/16 of the side's last place: the side within
    // one unit of the exact extreme (outward rounding), so within 1 + 1/16 of the Real one.
    GUARANTEE("I5.1 |side - long double extreme| [units of the side's last place]", worstGap, 1.0 + 1.0 / 16.0);

    // Nested loops have nested boxes (the verifier's vz_tree cases).
    auto V = [](double x, double y, double bl) {
        camclip::Vertex v;
        v.p = pt(x, y);
        v.bulge = bl;
        return v;
    };
    const double c1 = 0x1.279a74590331cp-1, c2 = 0x1.279a74590331dp-1, c0 = 0x1.279a74590331ap-1;
    std::vector<Paths> cases;
    {
        Paths in(3);
        for (Path& q : in)
            q.closed = true;
        in[0].v = {V(1, -1, 0), V(-1, -1, 0), V(-1, -0x1.974fdc38bef5ep-2, 0), V(-1, 1, 0), V(1, 1, 0)};
        in[1].v = {V(-1, -0x1.974fdc38bef5ep-2, -c1), V(-0x1.97430cb99f4d2p-2, -0x1.99e78893f223p-5, -c1),
                   V(-0x1.97430cb99f4cep-2, -0x1.7db163af7fd3ap-1, -c2)};
        in[2].v = {V(-1, -0x1.974fdc38bef5ep-2, -c1), V(-0x1.8b832ae67ff92p-1, -0x1.10cdba9f19ad2p-2, -c1),
                   V(-0x1.8b832ae67ff91p-1, -0x1.0ee8fee9321f4p-1, -c2)};
        cases.push_back(in);
    }
    {
        Paths in(4);
        for (Path& q : in)
            q.closed = true;
        in[0].v = {V(0x1p+21, -0x1p+21, 0), V(0x1p+21, 0x1p+21, 0), V(-0x1.e06c2065710e2p+19, 0x1p+21, 0), V(-0x1p+21, 0x1p+21, 0),
                   V(-0x1p+21, -0x1p+21, 0)};
        in[1].v = {V(-0x1.e06c2065710e2p+19, 0x1p+21, c1), V(-0x1.4b34e01724a68p+20, 0x1.626433b16d1b8p+20, c1),
                   V(-0x1.2a6e809c98cf6p+19, 0x1.626433b16d1b7p+20, c2)};
        in[2].v = {V(-0x1.e06c2065710e2p+19, 0x1p+21, c0), V(0x1.ab229af36639p+15, 0x1.db96b346280cfp+21, c2),
                   V(-0x1.edc5353d0c3fbp+20, 0x1.db96b346280d2p+21, c2)};
        in[3].v = {V(-0x1.e06c2065710e2p+19, 0x1p+21, c0), V(0x1.ab227c3a459bp+15, 0x1.db96b2714cd98p+21, c2),
                   V(-0x1.edc53447433acp+20, 0x1.db96b2714cd9bp+21, c2)};
        cases.push_back(in);
    }
    long pairs = 0, notNested = 0;
    for (const Paths& in : cases)
        for (int o = 0; o < 8; ++o) {
            Paths t = in;
            for (Path& q : t)
                for (camclip::Vertex& v : q.v) {
                    Point w = v.p;
                    if (o & 1)
                        w = pt(-w.y, w.x);
                    if (o & 2)
                        w = pt(-w.x, -w.y);
                    if (o & 4) {
                        w = pt(w.x, -w.y);
                    }
                    v.p = w;
                    if (o & 4)
                        v.bulge = -v.bulge;
                }
            const Region R = makeRegion(t, FillRule::EvenOdd);
            for (std::size_t c = 0; c < R.size(); ++c) {
                if (R[c].parent < 0)
                    continue;
                ++pairs;
                const Box& in2 = R[c].bounds;
                const Box& out2 = R[static_cast<std::size_t>(R[c].parent)].bounds;
                if (!(out2.xmin <= in2.xmin && out2.ymin <= in2.ymin && in2.xmax <= out2.xmax && in2.ymax <= out2.ymax))
                    ++notNested;
            }
        }
    std::printf("I5.1: %ld child contours of tangent loops, %ld with a box not inside the parent's\n", pairs, notNested);
    CHECK_MSG(pairs > 0, "I5.1: the tangent regions have no holes");
    GUARANTEE("I5.1 child boxes not inside the parent's", static_cast<double>(notNested), 0.0);
}

// ---- I5.2 exact bounds of arcs whose radius is beyond the doubles: a
// chord along an axis with |bulge| 2^-k, k in [90, 1074]. The circle's radius c (1 + B^2) / (4 |B|)
// overflows from about k = 1024 - log2 c, and the search for the outward side started from that
// infinite estimate: the side on the bulge's side came out -inf or +inf (t_domain D8.4, a thin
// rectangle with an arc of bulge 2^-1074 at 2^-249). The extreme is the apex, on the chord's
// line moved by the sagitta h = c 2^-k / 2 (exact: a power of two times a double), so every side
// is known exactly: the chord's coordinate on the other side, and on the bulge's side the least
// double at or beyond y0 + h (y0 + h itself where it is a double, else the neighbour of y0 when h
// is below half a unit of y0's last place; y0 = 0 gives h rounded outward to the subnormals).
void hugeRadiusBounds(Rng& rng, long count)
{
    long arcs = 0, wrong = 0, notFinite = 0;
    for (long i = 0; i < count; ++i) {
        const int e = rng.range(-250, 240);
        const double c = ldexp(rng.uniform(1.0, 2.0), e);           // chord length
        const int k = rng.range(90, 1074);
        const double bulge = (rng.coin() ? 1.0 : -1.0) * ldexp(1.0, -k);
        const bool vertical = rng.coin();
        const double y0 = rng.coin(0.3) ? 0.0 : ldexp(rng.uniform(-1.0, 1.0), rng.range(e - 4, std::min(e + 8, 249)));
        const double x0 = ldexp(rng.uniform(-1.0, 1.0), std::min(e + 2, 249));
        const bool forward = rng.coin();
        // Along x from (x0, y0) to (x0 + c, y0) (or back); vertical: the same with x and y swapped.
        Point a = pt(x0, y0), b = pt(x0 + c, y0);
        if (!forward)
            std::swap(a, b);
        const double len = fabs(b.x - a.x);   // the chord as stored
        if (vertical) {
            a = pt(a.y, a.x);
            b = pt(b.y, b.x);
        }
        Path p;
        p.closed = false;
        camclip::Vertex va, vb;
        va.p = a;
        va.bulge = bulge;
        vb.p = b;
        p.v = {va, vb};
        if (!inDomain(p))
            continue;
        ++arcs;
        const Box B = bounds(p);
        if (!(isfinite(B.xmin) && isfinite(B.xmax) && isfinite(B.ymin) && isfinite(B.ymax))) {
            if (++notFinite <= 5)
                std::printf("I5.2 not finite: a (%a, %a) b (%a, %a) bulge %a\n", a.x, a.y, b.x, b.y, bulge);
            continue;
        }
        // The bulge's side: bulge > 0 puts the arc on the right of a -> b.
        const double dirAlong = vertical ? (b.y - a.y) : (b.x - a.x);
        // Right of +x is -y; right of +y is +x (in the swapped frame, the perpendicular axis is x).
        int side = 0;   // +1: the arc is on the + side of the chord's line, -1: on the - side
        if (!vertical)
            side = (bulge > 0.0) == (dirAlong > 0.0) ? -1 : 1;
        else
            side = (bulge > 0.0) == (dirAlong > 0.0) ? 1 : -1;
        // The sagitta len 2^(-k-1), rounded to the nearest double (maybe subnormal, or 0); scaling it
        // back by 2^(k+1) is exact, so comparing with len tells whether it is at or above the exact
        // sagitta.
        const double h = ldexp(len, -k - 1);
        double want = 0.0;
        if (y0 == 0.0) {
            // The least double at or beyond the sagitta.
            const double atOrAbove = ldexp(h, k + 1) >= len ? h : std::nextafter(h, HUGE_VAL);
            want = side * atOrAbove;
        } else {
            const double ulp = std::nextafter(fabs(y0), HUGE_VAL) - fabs(y0);
            if (!(h != 0.0 && h < ulp / 4.0) && h != 0.0)
                continue;                                               // not the case measured here
            want = std::nextafter(y0, side > 0 ? HUGE_VAL : -HUGE_VAL);
        }
        const double lo = side > 0 ? y0 : want, hi = side > 0 ? want : y0;
        const double gotLo = vertical ? B.xmin : B.ymin, gotHi = vertical ? B.xmax : B.ymax;
        const double gotA0 = vertical ? B.ymin : B.xmin, gotA1 = vertical ? B.ymax : B.xmax;
        const double wantA0 = vertical ? std::min(a.y, b.y) : std::min(a.x, b.x), wantA1 = vertical ? std::max(a.y, b.y) : std::max(a.x, b.x);
        if (gotLo != lo || gotHi != hi || gotA0 != wantA0 || gotA1 != wantA1) {
            if (++wrong <= 5)
                std::printf("I5.2 wrong: a (%a, %a) b (%a, %a) bulge %a: across [%a, %a] want [%a, %a]\n", a.x, a.y, b.x, b.y, bulge, gotLo,
                            gotHi, lo, hi);
        }
    }
    std::printf("I5.2: %ld arcs with |bulge| 2^-90 to 2^-1074 along an axis, %ld boxes not finite, %ld sides wrong\n", arcs, notFinite,
                wrong);
    CHECK(arcs > 0);
    GUARANTEE("I5.2 boxes of arcs of radius beyond the doubles not finite", static_cast<double>(notFinite), 0.0);
    GUARANTEE("I5.2 sides of such boxes not the exact extreme rounded outward", static_cast<double>(wrong), 0.0);
}

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 2000);
    Rng rng(args.seed);
    fixedRegion();
    rotatedTolerance();
    randomRegions(rng, args.count);
    scaledRegions(rng);
    tinyAreas();
    toleranceRoundTrip(rng);
    Rng boundsRng(args.seed + 7);
    exactBounds(boundsRng, 10 * args.count);
    hugeRadiusBounds(boundsRng, 5 * args.count);
    return finish();
}
