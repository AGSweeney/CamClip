// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test against Clipper2 2.0.1: clipOpen and
// levelIntervals against ClipperD with open subjects, by bracketing.
//
// The region A (loops with arcs and holes) is flattened at chord tolerance e
// (ChordSide::Centred: every chord point within e of its arc), and Clipper2 grows and shrinks
// that polygon by m = e + 3 g with round joins (g = 10^-precision, the grid). The shrunk
// polygon A- lies inside A at a distance of more than g everywhere and the grown one A+
// contains A grown by g, whatever Clipper2's grid does to the vertices (each moves by at most
// g / sqrt 2). Clipper2 clips the subject paths (lines only, so that the subject itself is
// exact) against A- and A+:
//
//   D4.1  total length: L(P n A-) - slack <= L(clipInside(P, A)) <= L(P n A+) + slack, where
//         slack = sqrt 2 g per subject segment (the subject on the grid moves by g / sqrt 2 at
//         each vertex) plus 2 g per Clipper2 piece (its ends are on the grid). clipOutside is
//         bracketed the other way round. Measured as the larger excess in units of the slack
//   D4.2  level intervals: every interval of levelIntervalsY lies, within 2 g, inside an
//         interval of the line clipped against A+; every interval of the line clipped
//         against A- lies, within 2 g, inside an interval of levelIntervalsY. The same for
//         levelIntervalsX
//
// Subjects: random open lines, paths through vertices of the region, horizontal and vertical
// lines through vertices (along edges of a polygonal region), random closed polygons. In 8
// orientations and at scales 2^-8 to 2^8.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "camclip/clip.h"
#include "camclip/measure.h"
#include "camclip/polyline.h"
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

double ringLength(const Ring& r)
{
    double s = 0.0;
    for (std::size_t i = 0; i + 1 < r.size(); ++i)
        s += std::hypot(r[i + 1].x - r[i].x, r[i + 1].y - r[i].y);
    return s;
}

double ringsLength(const Rings& rs)
{
    double s = 0.0;
    for (const Ring& r : rs)
        s += ringLength(r);
    return s;
}

double pathsLength(const Paths& ps)
{
    double s = 0.0;
    for (const Path& p : ps)
        s += length(p);
    return s;
}

// A path of lines as Clipper2 sees it: its points, the closing point repeated for a closed
// path (Clipper2 takes it as an open subject).
Ring ringOf(const Path& p)
{
    Ring r;
    for (const camclip::Vertex& v : p.v)
        r.push_back(v.p);
    if (p.closed && !p.v.empty())
        r.push_back(p.v.front().p);
    return r;
}

struct Tally {
    long subjects = 0, lengthBad = 0, levels = 0, levelBad = 0;
};

Region randomRegion(Rng& rng, int orient, int scale, bool arcs)
{
    Paths loops;
    std::vector<int> parent;
    const Paths a = randomLoopWithHoles(rng, rng.range(3, 60), pt(0, 0), 20.0, 45.0, arcs ? 0.4 : 0.0, 3);
    for (std::size_t i = 0; i < a.size(); ++i) {
        loops.push_back(a[i]);
        parent.push_back(i == 0 ? -1 : 0);
    }
    if (rng.coin(0.4)) {
        const Paths b = randomLoopWithHoles(rng, rng.range(3, 20), pt(80, -10), 8.0, 20.0, arcs ? 0.6 : 0.0, 1);
        const int base = static_cast<int>(loops.size());
        for (std::size_t i = 0; i < b.size(); ++i) {
            loops.push_back(b[i]);
            parent.push_back(i == 0 ? -1 : base);
        }
    }
    loops = scalePow2(orient8(loops, orient), scale);
    return RegionAccess::assemble(loops, parent, tolerance(bounds(loops)));
}

// Intervals of a horizontal (or vertical) Clipper2 result along the line.
std::vector<Interval> ringIntervals(const Rings& rs, bool vertical)
{
    std::vector<Interval> out;
    for (const Ring& r : rs) {
        if (r.size() < 2)
            continue;
        double lo = HUGE_VAL, hi = -HUGE_VAL;
        for (const Point& p : r) {
            const double c = vertical ? p.y : p.x;
            lo = std::min(lo, c);
            hi = std::max(hi, c);
        }
        if (hi > lo)
            out.push_back(Interval{lo, hi});
    }
    std::sort(out.begin(), out.end(), [](const Interval& a, const Interval& b) { return a.lo < b.lo; });
    return out;
}

// Every interval of inner lies within tol inside some interval of outer, up to the parts of
// inner shorter than 2 tol.
bool covered(const std::vector<Interval>& inner, const std::vector<Interval>& outer, double tol)
{
    for (const Interval& a : inner) {
        if (a.hi - a.lo <= 2 * tol)
            continue;
        bool ok = false;
        for (const Interval& b : outer)
            if (b.lo - tol <= a.lo && a.hi <= b.hi + tol)
                ok = true;
        if (!ok)
            return false;
    }
    return true;
}

void regionCase(Rng& rng, int orient, int scale, Tally& t)
{
    const bool arcs = rng.coin(0.7);
    const Region r = randomRegion(rng, orient, scale, arcs);
    const Box bb = r.bounds();
    const double size = std::max(bb.xmax - bb.xmin, bb.ymax - bb.ymin);
    const double e = std::ldexp(size, -14);
    const int precision = static_cast<int>(std::ceil(std::log10(8.0 / e)));
    const double g = c2Grid(precision);
    const double m = e + 3.0 * g;
    Rings flat;
    for (const std::vector<Point>& ring : flatten(r, e, ChordSide::Centred))
        flat.push_back(ring);
    const Rings inner = c2Inflate(flat, -m, C2Join::Round, C2End::Polygon, 2.0, precision, g);
    const Rings outer = c2Inflate(flat, m, C2Join::Round, C2End::Polygon, 2.0, precision, g);

    // Subjects.
    Paths subjects;
    const Box wide{bb.xmin - 0.2 * size, bb.ymin - 0.2 * size, bb.xmax + 0.2 * size, bb.ymax + 0.2 * size};
    for (int i = 0; i < 3; ++i)
        subjects.push_back(randomOpenPath(rng, rng.range(1, 8), wide, 0.0));
    subjects.push_back(randomCrossingLoop(rng, rng.range(3, 6), wide, 0.0));
    const Paths loops = r.paths();
    {
        std::vector<Point> pts{pt(rng.uniform(wide.xmin, wide.xmax), rng.uniform(wide.ymin, wide.ymax))};
        for (int i = 0; i < 3; ++i) {
            const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
            pts.push_back(l.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))].p);
        }
        pts.push_back(pt(rng.uniform(wide.xmin, wide.xmax), rng.uniform(wide.ymin, wide.ymax)));
        bool distinct = true;
        for (std::size_t i = 0; i + 1 < pts.size(); ++i)
            distinct = distinct && (pts[i].x != pts[i + 1].x || pts[i].y != pts[i + 1].y);
        if (distinct)
            subjects.push_back(genOpen(pts));
    }

    for (const Path& p : subjects) {
        ++t.subjects;
        const Paths one(1, p);
        const Ring ring = ringOf(p);
        // Each segment is its own open subject. Given whole, four subjects of seed 44 through
        // vertices of the region came back from Difference against A- shorter than from
        // Difference against A+, which no correct clip can do (A- lies inside A+); one segment
        // at a time they do not. Length is additive, so the bracket is the same.
        Rings rr;
        for (std::size_t i = 0; i + 1 < ring.size(); ++i)
            rr.push_back(Ring{ring[i], ring[i + 1]});
        const std::size_t segs = ring.size() - 1;
        const Rings inA = c2ClipOpen(C2Op::Intersection, rr, inner, C2Fill::NonZero, precision);
        const Rings inB = c2ClipOpen(C2Op::Intersection, rr, outer, C2Fill::NonZero, precision);
        const Rings outA = c2ClipOpen(C2Op::Difference, rr, outer, C2Fill::NonZero, precision);
        const Rings outB = c2ClipOpen(C2Op::Difference, rr, inner, C2Fill::NonZero, precision);
        const double li = pathsLength(clipInside(one, r));
        const double lo = pathsLength(clipOutside(one, r));
        auto slackOf = [&](const Rings& c2) {
            return std::sqrt(2.0) * g * static_cast<double>(segs) + 2.0 * g * static_cast<double>(c2.size()) + g;
        };
        const double sIn = std::max(slackOf(inA), slackOf(inB));
        const double sOut = std::max(slackOf(outA), slackOf(outB));
        const double excess = std::max(std::max(ringsLength(inA) - li, li - ringsLength(inB)) / sIn,
                                       std::max(ringsLength(outA) - lo, lo - ringsLength(outB)) / sOut);
        GUARANTEE("D4.1 inside / outside length beyond the bracket [slack]", excess, 1.0);
        if (!(excess <= 1.0)) {
            ++t.lengthBad;
            std::printf("  D4.1: closed %d, %zu segments: inside %.17g in [%.17g, %.17g], outside %.17g in [%.17g, %.17g]\n",
                        p.closed ? 1 : 0, segs, li, ringsLength(inA), ringsLength(inB), lo, ringsLength(outA),
                        ringsLength(outB));
        }
        // The whole length is accounted for.
        CHECK_NEAR(li + lo, length(p), 1e-12 * length(p) + 1e-300);
    }

    // Level intervals through vertices and at random levels, both directions.
    for (int k = 0; k < 6; ++k) {
        const bool vertical = k % 2 == 1;
        double level;
        if (k < 4) {
            const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
            const Point v = l.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))].p;
            level = vertical ? v.x : v.y;
        } else {
            level = vertical ? rng.uniform(bb.xmin, bb.xmax) : rng.uniform(bb.ymin, bb.ymax);
        }
        ++t.levels;
        const std::vector<Interval> got = vertical ? levelIntervalsX(r, level) : levelIntervalsY(r, level);
        Ring line;
        if (vertical) {
            line.push_back(pt(level, bb.ymin - 0.2 * size));
            line.push_back(pt(level, bb.ymax + 0.2 * size));
        } else {
            line.push_back(pt(bb.xmin - 0.2 * size, level));
            line.push_back(pt(bb.xmax + 0.2 * size, level));
        }
        const std::vector<Interval> a =
            ringIntervals(c2ClipOpen(C2Op::Intersection, Rings(1, line), inner, C2Fill::NonZero, precision), vertical);
        const std::vector<Interval> b =
            ringIntervals(c2ClipOpen(C2Op::Intersection, Rings(1, line), outer, C2Fill::NonZero, precision), vertical);
        const bool ok = covered(got, b, 2 * g) && covered(a, got, 2 * g);
        if (!ok) {
            ++t.levelBad;
            char buf[160];
            std::snprintf(buf, sizeof buf, "D4.2 %s = %.17g: %zu intervals, Clipper2 %zu inside A-, %zu inside A+",
                          vertical ? "x" : "y", level, got.size(), a.size(), b.size());
            CHECK_MSG(false, buf);
        }
        // Every interval end of CamClip is on the boundary of A: inside A+ minus A-.
        for (const Interval& iv : got) {
            for (double c : {iv.lo, iv.hi}) {
                const Point p = vertical ? pt(level, c) : pt(c, level);
                const bool inOuter = c2PointInRings(p, outer) >= 0;
                const bool inInner = c2PointInRings(p, inner) > 0;
                CHECK(inOuter && !inInner);
            }
        }
    }
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 44, 1);
    Rng rng(args.seed);
    const long n = std::max(1L, args.count);
    std::printf("Clipper2 %s\n", c2Version());
    Tally t;
    for (long k = 0; k < 2 * n; ++k)
        for (int orient = 0; orient < 8; ++orient)
            for (int scale = -8; scale <= 8; scale += 4)
                regionCase(rng, orient, scale, t);
    std::printf("D4.1: %ld subjects; D4.2: %ld lines\n", t.subjects, t.levels);
    CHECK(t.subjects > 300 && t.levels > 300);
    GUARANTEE("D4.1 subjects outside the bracket", static_cast<double>(t.lengthBad), 0.0);
    GUARANTEE("D4.2 level intervals outside the bracket", static_cast<double>(t.levelBad), 0.0);
    return finish();
}
