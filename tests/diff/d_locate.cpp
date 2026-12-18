// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test against Clipper2 2.0.1: locate and
// windingNumber against PointInPolygon on flattenings.
//
// A region (or loop) with arcs is flattened at chord tolerance e (ChordSide::Centred: every
// chord point within e of its arc) and put on Clipper2's integer grid g = 10^-precision, as
// a CAM program uses it (coordinates times 10^precision, rounded; the polygon then moves by
// at most g). A point farther than e + g from the exact boundary is on the same side of the
// polygon as of the region, so the two answers must agree there:
//
//   D3.1  locate(region, p, eps) and Locator::locate against PointInPolygon (even-odd over the
//         rings, which is winding number 1 for the loops of a region), for random points and
//         for points beside every kind of segment at 1.5 to 4 times e + g on both sides
//   D3.2  windingNumber of a single simple loop of either orientation: |w| = 1 iff Clipper2
//         says inside
//
// In 8 orientations and at scales 2^-8 to 2^8. Points within e + g of the boundary (by the
// oracle distance) are not compared, and are counted.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "camclip/measure.h"
#include "camclip/polyline.h"
#include "camclip/query.h"
#include "check.h"
#include "clipper_oracle.h"
#include "core/region_access.h"
#include "gen.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// Clipper2 on its integer grid: coordinates times 10^precision, rounded to whole numbers.
struct Grid {
    double scale = 1.0;
    Point  on(Point p) const { return pt(std::nearbyint(p.x * scale), std::nearbyint(p.y * scale)); }
    Rings  on(const Rings& rings) const
    {
        Rings out = rings;
        for (Ring& r : out)
            for (Point& p : r)
                p = on(p);
        return out;
    }
};

// Inside by Clipper2: +1 inside, -1 outside, 0 on a ring.
int c2Side(const Grid& grid, const Rings& gridRings, Point p)
{
    return c2PointInRings(grid.on(p), gridRings);
}

Point beside(const Path& path, std::size_t seg, double t, double s)
{
    const double h = 1e-7;
    const Point a = refPointOn(path, seg, std::max(0.0, t - h));
    const Point b = refPointOn(path, seg, std::min(1.0, t + h));
    const Point q = refPointOn(path, seg, t);
    const double n = std::hypot(b.x - a.x, b.y - a.y);
    return pt(q.x - s * (b.y - a.y) / n, q.y + s * (b.x - a.x) / n);
}

struct Tally {
    long cases = 0, near = 0, mismatches = 0;
};

Region randomRegion(Rng& rng, int orient, int scale)
{
    Paths loops;
    std::vector<int> parent;
    const Paths a = randomLoopWithHoles(rng, rng.range(3, 80), pt(0, 0), 20.0, 45.0, 0.4, 3);
    for (std::size_t i = 0; i < a.size(); ++i) {
        loops.push_back(a[i]);
        parent.push_back(i == 0 ? -1 : 0);
    }
    if (rng.coin()) {
        const Paths b = randomLoopWithHoles(rng, rng.range(3, 30), pt(110, -20), 8.0, 20.0, 0.6, 2);
        const int base = static_cast<int>(loops.size());
        for (std::size_t i = 0; i < b.size(); ++i) {
            loops.push_back(b[i]);
            parent.push_back(i == 0 ? -1 : base);
        }
    }
    loops = scalePow2(orient8(loops, orient), scale);
    return RegionAccess::assemble(loops, parent, tolerance(bounds(loops)));
}

void regionCase(Rng& rng, int orient, int scale, Tally& t)
{
    const Region r = randomRegion(rng, orient, scale);
    const Paths loops = r.paths();
    const Box bb = r.bounds();
    const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
    const double e = std::ldexp(size, -14);
    const int precision = static_cast<int>(std::ceil(std::log10(8.0 / e)));
    Grid grid;
    grid.scale = std::pow(10.0, precision);
    const double g = c2Grid(precision);
    const double margin = e + g;
    Rings rings;
    for (const std::vector<Point>& ring : flatten(r, e, ChordSide::Centred))
        rings.push_back(ring);
    const Rings gridRings = grid.on(rings);
    const Locator loc(r);
    const double eps = r.tolerance();

    std::vector<Point> pts;
    for (int i = 0; i < 60; ++i)
        pts.push_back(pt(rng.uniform(bb.xmin - 0.1 * size, bb.xmax + 0.1 * size),
                         rng.uniform(bb.ymin - 0.1 * size, bb.ymax + 0.1 * size)));
    for (const Path& l : loops)
        for (std::size_t s = 0; s < refSegmentCount(l); ++s)
            for (double side : {-1.0, 1.0})
                pts.push_back(beside(l, s, rng.uniform(0.0, 1.0), side * margin * rng.uniform(1.5, 4.0)));
    for (const Point& p : pts) {
        ++t.cases;
        if (!(refDistance(loops, p) > static_cast<long double>(margin))) {
            ++t.near;
            continue;
        }
        const int c2 = c2Side(grid, gridRings, p);
        const Location want = c2 > 0 ? Location::Inside : Location::Outside;
        const Location got = locate(r, p, eps);
        const Location gotLoc = loc.locate(p, eps);
        if (c2 == 0 || got != want || gotLoc != want) {
            ++t.mismatches;
            if (t.mismatches <= 5)
                std::printf("  D3.1: p (%.17g, %.17g): locate %d, Locator %d, Clipper2 %d\n", p.x, p.y,
                            static_cast<int>(got), static_cast<int>(gotLoc), c2);
        }
    }
}

void loopCase(Rng& rng, int orient, int scale, Tally& t)
{
    Path l = randomStarLoop(rng, rng.range(3, 60), pt(rng.uniform(-5, 5), rng.uniform(-5, 5)), 5.0, 30.0, 0.5);
    if (rng.coin())
        l = reversedCopy(l);
    l = scalePow2(orient8(l, orient), scale);
    const Paths one(1, l);
    const Box bb = bounds(l);
    const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
    const double e = std::ldexp(size, -14);
    const int precision = static_cast<int>(std::ceil(std::log10(8.0 / e)));
    Grid grid;
    grid.scale = std::pow(10.0, precision);
    const double margin = e + c2Grid(precision);
    const Rings gridRings = grid.on(Rings(1, flatten(l, e, ChordSide::Centred)));
    for (int i = 0; i < 80; ++i) {
        Point p = pt(rng.uniform(bb.xmin - 0.1 * size, bb.xmax + 0.1 * size),
                     rng.uniform(bb.ymin - 0.1 * size, bb.ymax + 0.1 * size));
        if (i % 2 == 1)
            p = beside(l, static_cast<std::size_t>(rng.range(0, static_cast<int>(refSegmentCount(l)) - 1)),
                       rng.uniform(0.0, 1.0), (i % 4 == 1 ? 1.0 : -1.0) * margin * rng.uniform(1.5, 4.0));
        ++t.cases;
        if (!(refDistance(one, p) > static_cast<long double>(margin))) {
            ++t.near;
            continue;
        }
        const int c2 = c2Side(grid, gridRings, p);
        const int w = windingNumber(one, p);
        const bool ok = c2 != 0 && (c2 > 0) == (w != 0) && (w >= -1 && w <= 1);
        if (!ok) {
            ++t.mismatches;
            if (t.mismatches <= 5)
                std::printf("  D3.2: p (%.17g, %.17g): winding %d, Clipper2 %d\n", p.x, p.y, w, c2);
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 33, 1);
    Rng rng(args.seed);
    const long n = std::max(1L, args.count);
    std::printf("Clipper2 %s\n", c2Version());
    Tally regions, loops;
    for (long k = 0; k < 3 * n; ++k)
        for (int orient = 0; orient < 8; ++orient)
            for (int scale = -8; scale <= 8; scale += 4) {
                regionCase(rng, orient, scale, regions);
                loopCase(rng, orient, scale, loops);
            }
    std::printf("D3.1: %ld points, %ld within e + g of the boundary (not compared)\n", regions.cases, regions.near);
    std::printf("D3.2: %ld points, %ld within e + g of the boundary (not compared)\n", loops.cases, loops.near);
    CHECK(regions.cases - regions.near > 1000 && loops.cases - loops.near > 1000);
    GUARANTEE("D3.1 locate vs PointInPolygon mismatches", static_cast<double>(regions.mismatches), 0.0);
    GUARANTEE("D3.2 windingNumber vs PointInPolygon mismatches", static_cast<double>(loops.mismatches), 0.0);
    return finish();
}
