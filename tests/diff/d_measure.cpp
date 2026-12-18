// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test against Clipper2 2.0.1: area() of random
// line-arc loops against Clipper2's Area of their flattening.
//
//   D1.1  |area(loop) - Area(flatten(loop, e))| <= perimeter * e, in each of the three
//         flattening modes, on loops of 3 to 200 segments with holes, at 8 orientations and
//         21 scales. (A chord of an arc cuts off or adds at most its length times its
//         sagitta; the flattening is within e of the arc, so the areas differ by at most
//         perimeter * e.)
//   D1.2  the bracket on loops whose arcs all bulge outwards, with the polygon
//         areas exact (rounded once), so that only the rounding of area() is allowed:
//         Area(inside flattening) <= area(loop) <= Area(outside flattening)
//   D1.3  the perimeter of the inside flattening is under length(loop) and within
//         (4 / 3) e per chord of it (a chord is shorter than its arc by 8 s^2 / (3 c) at
//         most, s its sagitta, c its length, and s <= c / 2)
//
// Clipper2 sees only the flattened rings.

#include <cmath>
#include <cstring>
#include <vector>

#include "camclip/measure.h"
#include "camclip/polyline.h"
#include "camclip/types.h"
#include "check.h"
#include "clipper_oracle.h"
#include "gen.h"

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

// The signed area of a ring, exact and then rounded once. Every product of two coordinates
// is split into two doubles without error (Dekker's product, no fused multiply-add: the
// tests are built with -ffp-contract=off), and the words are added into an expansion of
// non-overlapping doubles with Knuth's two-sum, so nothing is lost until the final sum.
void twoSumInto(std::vector<double>& expansion, double x)
{
    std::size_t out = 0;
    for (double e : expansion) {
        const double s = x + e;
        const double bv = s - x;
        const double err = (x - (s - bv)) + (e - bv);
        if (err != 0.0)
            expansion[out++] = err;
        x = s;
    }
    expansion.resize(out);
    expansion.push_back(x);
}

void twoProductInto(std::vector<double>& expansion, double a, double b)
{
    const double p = a * b;
    const double f = 134217729.0;                // 2^27 + 1
    const double ta = f * a, ah = ta - (ta - a), al = a - ah;
    const double tb = f * b, bh = tb - (tb - b), bl = b - bh;
    twoSumInto(expansion, p);
    twoSumInto(expansion, ((ah * bh - p) + ah * bl + al * bh) + al * bl);
}

double exactRingArea(const Ring& ring)
{
    std::vector<double> x;
    const std::size_t n = ring.size();
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = ring[i], b = ring[(i + 1) % n];
        twoProductInto(x, a.x, b.y);
        twoProductInto(x, -a.y, b.x);
    }
    double s = 0.0;
    for (double c : x)
        s += c;
    return 0.5 * s;
}

// An upper bound of the sum of the sizes of the arc terms of a path: an arc of at most half
// a turn cuts off at most chord times sagitta, c^2 |b| / 2; a larger one at most its disc.
double arcTermSizes(const Path& path)
{
    double sum = 0.0;
    const std::size_t n = path.v.size();
    for (std::size_t i = 0; i < n; ++i) {
        const double b = std::fabs(path.v[i].bulge);
        if (b == 0.0)
            continue;
        const Point p = path.v[i].p, q = path.v[(i + 1) % n].p;
        const double c = std::hypot(q.x - p.x, q.y - p.y);
        const double r = c * (1.0 + b * b) / (4.0 * b);
        sum += b <= 1.0 ? 0.5 * c * c * b : 3.14159265358979323846 * r * r;
    }
    return sum;
}

void loops(Rng& rng, long count)
{
    long arcs = 0, segments = 0;
    for (long i = 0; i < count; ++i) {
        const int n = i % 5 == 0 ? rng.range(60, 200) : rng.range(3, 60);
        const Point centre = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        const Paths set = randomLoopWithHoles(rng, n, centre, 5.0, 30.0, 0.6, 3);
        const int k8 = rng.range(0, 7);
        const int e2 = rng.range(-10, 10);
        const double scale = std::ldexp(1.0, e2);
        for (const Path& raw : set) {
            const Path loop = scalePow2(orient8(raw, k8), e2);
            segments += static_cast<long>(loop.v.size());
            for (const Vertex& v : loop.v)
                arcs += v.bulge != 0.0;
            const double a = area(loop);
            const double perimeter = length(loop);
            const double e = scale * std::exp(rng.uniform(std::log(1e-6), std::log(1.0)));
            for (ChordSide side : {ChordSide::Inside, ChordSide::Outside, ChordSide::Centred}) {
                const Ring ring = flatten(loop, e, side);
                const double flat = c2Area(ring);
                GUARANTEE("D1.1 area against Clipper2 Area of the flattening [perimeter * e]",
                          std::fabs(a - flat) / (perimeter * e), 1.0);
                // The sign is that of the loop: counter-clockwise positive in both.
                if (std::fabs(a) > 2.0 * perimeter * e)
                    CHECK((a > 0.0) == (flat > 0.0));
            }
            const Ring inside = flatten(loop, e, ChordSide::Inside);
            const double flatLength = c2Perimeter(Rings{inside});
            GUARANTEE("D1.3 perimeter of the inside flattening against length [e per chord]",
                      (perimeter - flatLength) / (e * static_cast<double>(inside.size())), 4.0 / 3.0);
            GUARANTEE_AT_LEAST("D1.3 a chord is not longer than its arc, relative",
                               (perimeter - flatLength) / perimeter, -1e-14);

            // All arcs bulging outwards: the two one-sided flattenings bracket the loop.
            Path bulged = loop;
            const double outward = a > 0.0 ? 1.0 : -1.0;
            for (Vertex& v : bulged.v)
                v.bulge = outward * std::fabs(v.bulge);
            // The polygon areas are exact (rounded once), so the only rounding left in the
            // bracket is that of area(): a few units in the last place of the area and of
            // each arc term. The margin is measured in units of
            // 2^-53 (|area| + sum of the sizes of the arc terms) and may not go below -8.
            const double exact = outward * area(bulged);
            const Ring inRing = flatten(bulged, e, ChordSide::Inside);
            const Ring outRing = flatten(bulged, e, ChordSide::Outside);
            const double lower = outward * exactRingArea(inRing);
            const double upper = outward * exactRingArea(outRing);
            const double unit = 1.1102230246251565e-16 * (std::fabs(exact) + arcTermSizes(bulged));
            GUARANTEE_AT_LEAST("D1.2 area above that of the inside flattening (exact polygon area) [ulp]",
                               (exact - lower) / unit, -8.0);
            GUARANTEE_AT_LEAST("D1.2 area below that of the outside flattening (exact polygon area) [ulp]",
                               (upper - exact) / unit, -8.0);
            // Clipper2's own Area of the same rings, for comparison: it rounds the polygon sum.
            GUARANTEE_AT_LEAST("D1.2 the same bracket with Clipper2 Area, relative",
                               std::fmin(exact - outward * c2Area(inRing), outward * c2Area(outRing) - exact) /
                                   std::fabs(exact),
                               -1e-13);
            CHECK(upper - lower <= 2.0 * length(bulged) * e + 16.0 * unit);
        }
    }
    CHECK(arcs > count && segments > 20 * count);
    std::printf("%ld loops' segments, %ld of them arcs\n", segments, arcs);
}

// Shapes with a known area: the exact value, CamClip and Clipper2 on a fine flattening.
void known()
{
    const double pi = 3.14159265358979323846;
    const double e = 1e-7;
    struct Case {
        Path path;
        double exact;
    };
    const Case cases[] = {
        {circle(pt(3, -2), 5.0), pi * 25.0},
        {roundedRect(pt(1, 1), 6.0, 4.0, 1.5), 4.0 * 24.0 - (4.0 - pi) * 2.25},
        {genSlot(pt(0, 0), 10.0, 4.0), 40.0 + pi * 4.0},
        {genLens(pt(0, 0), 2.0, 2.0), 2.0 * 4.0 * std::acos(0.5) - 1.0 * std::sqrt(12.0)},
        {rect(-1, -1, 2, 3), 12.0},
    };
    for (const Case& c : cases) {
        const double perimeter = length(c.path);
        CHECK_NEAR(area(c.path), c.exact, 1e-13 * c.exact);
        const double inside = c2Area(flatten(c.path, e, ChordSide::Inside));
        const double outside = c2Area(flatten(c.path, e, ChordSide::Outside));
        CHECK(inside <= c.exact * (1.0 + 1e-14) && c.exact <= outside * (1.0 + 1e-14));
        GUARANTEE("D1.1 area against Clipper2 Area of the flattening [perimeter * e]",
                  std::fabs(area(c.path) - inside) / (perimeter * e), 1.0);
        GUARANTEE("D1.1 area against Clipper2 Area of the flattening [perimeter * e]",
                  std::fabs(area(c.path) - outside) / (perimeter * e), 1.0);
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261129, 4000);
    CHECK_MSG(std::strcmp(c2Version(), "2.0.1") == 0, std::string("oracle version ") + c2Version());
    Rng rng(args.seed);
    known();
    loops(rng, args.count);
    return finish();
}
