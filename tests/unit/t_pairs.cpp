// CamClip v1. SPDX-License-Identifier: MIT
//
// t_pairs: makeRegion with segments that are each other's exact reverse (the same ends swapped, the bulge negated).
// Such a pair changes no winding number, so the region is that of the input without it, under every fill rule.
//
//   P1  random regions with some of their loops added again, once reversed and once as they are (any start): the
//       region is that of the regions alone, for each fill rule;
//   P2  faces that share edges: a rectangle cut into strips, a disc cut along a diameter, and a ring cut into quarters:
//       the region is that of the whole shape.
//
// Usage: t_pairs [seed] [count]
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "check.h"
#include "gen.h"

using namespace camclip;
using namespace camclip::test;

namespace {

Point pt(double x, double y) { return Point{x, y}; }

const FillRule kRules[] = {FillRule::NonZero, FillRule::EvenOdd, FillRule::Positive, FillRule::Negative};

// The two regions are the same: each without the other has no area beyond the tolerance of the booleans.
void sameRegion(const Region& got, const Region& want, const std::string& what)
{
    setContext(what);
    CHECK(got.status() == Status::Ok && want.status() == Status::Ok);
    const double scale = std::fmax(1.0, std::fabs(want.area()));
    CHECK(std::fabs(got.area() - want.area()) <= 1e-12 * scale);
    CHECK(subtract(got, want).area() <= 1e-9 * scale);
    CHECK(subtract(want, got).area() <= 1e-9 * scale);
    setContext("");
}

void randomPairs(Rng& rng, long count)
{
    long cases = 0;
    for (long i = 0; i < count; ++i) {
        const Point centre = pt(rng.uniform(-50, 50), rng.uniform(-50, 50));
        Paths loops = randomLoopWithHoles(rng, rng.range(3, 20), centre, 5.0, 30.0, 0.6, 3);
        for (Path& p : loops)
            if (rng.coin())
                p = reversedCopy(p);
        Paths more = loops;
        for (const Path& p : loops) {
            if (!rng.coin())
                continue;
            const std::size_t n = p.v.size();
            more.push_back(rotatedStart(reversedCopy(p), static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1))));
            more.push_back(rotatedStart(p, static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1))));
        }
        for (std::size_t k = more.size(); k > 1; --k)        // any order
            std::swap(more[k - 1], more[static_cast<std::size_t>(rng.range(0, static_cast<int>(k) - 1))]);
        for (const FillRule rule : kRules) {
            sameRegion(makeRegion(more, rule), makeRegion(loops, rule), "P1 case " + std::to_string(i) + " rule " + std::to_string(static_cast<int>(rule)));
            ++cases;
        }
    }
    std::printf("P1: %ld cases of loops given again both ways\n", cases);
}

Path loopOf(const std::vector<Point>& p, const std::vector<double>& bulge)
{
    Path out;
    out.moveTo(p[0]);
    out.v.back().bulge = bulge[0];
    for (std::size_t i = 1; i < p.size(); ++i) {
        out.v.push_back(Vertex{p[i], 0.0, {}});
        out.v.back().bulge = bulge[i];
    }
    out.close();
    return out;
}

void sharedEdges(Rng& rng, long count)
{
    long cases = 0;
    for (long i = 0; i < count; ++i) {
        // A rectangle cut into strips at random places.
        const double x0 = rng.uniform(-40, 0), y0 = rng.uniform(-40, 0), w = rng.uniform(5, 60), h = rng.uniform(5, 60);
        const int strips = rng.range(2, 6);
        std::vector<double> cut = {x0};
        for (int k = 1; k < strips; ++k)
            cut.push_back(x0 + w * k / strips + rng.uniform(-0.2, 0.2) * w / strips);
        cut.push_back(x0 + w);
        Paths parts;
        for (std::size_t k = 0; k + 1 < cut.size(); ++k)
            parts.push_back(loopOf({pt(cut[k], y0), pt(cut[k + 1], y0), pt(cut[k + 1], y0 + h), pt(cut[k], y0 + h)}, {0, 0, 0, 0}));
        const Region whole = makeRegion(loopOf({pt(x0, y0), pt(x0 + w, y0), pt(x0 + w, y0 + h), pt(x0, y0 + h)}, {0, 0, 0, 0}));
        // A disc cut along a diameter, and a ring cut into quarters (the arcs and the cuts shared exactly).
        const Point c = pt(rng.uniform(-30, 30), rng.uniform(-30, 30));
        const double R = rng.uniform(3, 20), r = R * rng.uniform(0.2, 0.8), q = std::tan(std::atan(1.0) / 2.0);
        Paths disc = {loopOf({pt(c.x - R, c.y), pt(c.x + R, c.y)}, {1, 0}), loopOf({pt(c.x + R, c.y), pt(c.x - R, c.y)}, {1, 0})};
        Paths ring;
        const Point E[4] = {pt(1, 0), pt(0, 1), pt(-1, 0), pt(0, -1)};
        for (int k = 0; k < 4; ++k) {
            const Point a = E[k], b = E[(k + 1) % 4];
            ring.push_back(loopOf({pt(c.x + R * a.x, c.y + R * a.y), pt(c.x + R * b.x, c.y + R * b.y), pt(c.x + r * b.x, c.y + r * b.y),
                                   pt(c.x + r * a.x, c.y + r * a.y)},
                                  {q, 0, -q, 0}));
        }
        const Region wholeDisc = makeRegion(genCircle(c, R));
        const Region wholeRing = makeRegion(Paths{genCircle(c, R), reversedCopy(genCircle(c, r))});
        for (const FillRule rule : kRules) {
            if (rule == FillRule::Negative)
                continue;                                    // every part is counter-clockwise
            const std::string tail = " case " + std::to_string(i) + " rule " + std::to_string(static_cast<int>(rule));
            sameRegion(makeRegion(parts, rule), whole, "P2 strips" + tail);
            sameRegion(makeRegion(disc, rule), wholeDisc, "P2 disc" + tail);
            sameRegion(makeRegion(ring, rule), wholeRing, "P2 ring" + tail);
            cases += 3;
        }
    }
    std::printf("P2: %ld cases of faces sharing edges\n", cases);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261220, 200);
    Rng rng(args.seed);
    randomPairs(rng, args.count);
    sharedEdges(rng, args.count);
    return finish();
}
