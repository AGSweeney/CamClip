// CamClip v1. SPDX-License-Identifier: MIT
//
// The input domain (options.h): coordinates within 2^250, finite bulges,
// a half diagonal of the box in [2^-250, 2^250] for a path or region with an extent, a caller's
// eps of 0 or in [2^-250, 2^250]. Every public entry point refuses input outside it with
// Status::InvalidInput where its result carries a status and the result of the empty input
// otherwise; inside it every guarantee holds, to its edges.
//
//   D1  inDomain() decides exactly: coordinates at 2^250 and the next double, half diagonals at
//       2^250 and 2^-250 and the doubles beside them, a half diagonal whose rounded value is
//       2^-250 while the exact one is below it, bulges that are not finite, arcs whose box
//       reaches beyond the edge, eps at both edges, regions, the segment rule of arcOf
//   D2  every public entry point of core, measure, query, polyline, clip and arr (noding):
//       just inside an edge it gives the answer known in closed form; just outside it refuses
//       (D2.x lines count the entry points checked and those that did not refuse)
//   D3  corpora (loops with holes and arcs, an open path, a region, points) scaled by 2^k for
//       every k from the lower to the upper edge of the domain for that corpus and a little
//       beyond: inside, every answer is the answer at scale 1 scaled exactly (G14: area,
//       length, bounds, flatten, windingNumber, locate, nearest, distance of paths, nest, the
//       Locator, clipOpen, the count of vertices and edges of noding); beyond, refused
//   D4  a corpus moved to the far edge of the domain (coordinates near 2^249): G11 for area
//       and length against the oracle, G10 for locate against the oracle
//   D5  the scalar arguments: the tol of locate and Locator::locate, the
//       dist of anyCloser and the radius of pathsWithin in [0, 2^250], the cutoff of nearest
//       and the chordTol of flatten in [-2^250, 2^250]: the answer of the definition inside,
//       at the edges; refused one double beyond, negative where a distance is asked, NaN,
//       infinite
//   D6  chords of one to three units of 2^-1074 with bulges up to 2^1023: G11
//       area and length against long double, G14 area under scaling by 2^k, the
//       distance from the circle's centre
//   D7  the numbers compared with what a function measures: the arcLength of pointAt
//       and splitAt, the t of rotateStart, the maxSweep of splitArcs, the minArea of dropSmall,
//       the minLength of levelIntervalsX/Y: finite inside, NaN and the infinities refused
//   D8  thin loops over the whole domain: rectangles, triangles, slanted parallelograms,
//       rectangles with an arc and lenses, W from 2^-249 to 2^249 and H from W down to the
//       smallest double, near the origin and far from it, at every scale that keeps them in
//       the domain: orientation, isConvex and orientedCounterClockwise; G11 with the allowance
//       of options.h (a loop of segments: the exact area rounded once); G14 of the area in the
//       loop's own units and of every normal area; regions assembled and moved by transformed
//       keep a counter-clockwise outer loop, and a point inside is Inside; D8.5 Region::area of
//       an outer loop and a hole that nearly cancel is the exact area rounded once
//   D9  thin loops in every direction: rotated triangles, rotated polygons that are
//       exactly convex, lenses on rotated chords with bulges from 2^-1074 to 1 and their
//       crossing counterparts with bulges of 2 and over, triangles with a long edge bulging
//       inwards: isConvex against the exact answer; locate with tol 0 inside a rotated thin
//       triangle within the rounding of the distance that G10 allows; D9.5 loops far from
//       convex whose reflex corners are hidden (cut by sides under eps, a fold read the loop's
//       way) are not convex, convex ones with cut corners or outward arcs are

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <new>
#include <vector>

#include "arr/noding.h"
#include "camclip/clip.h"
#include "camclip/measure.h"
#include "camclip/options.h"
#include "camclip/polyline.h"
#include "camclip/query.h"
#include "camclip/region.h"
#include "check.h"
#include "real.h"
#include "core/region_access.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

using Real = camclip::test::RealX;
const double kInf = std::numeric_limits<double>::infinity();
const double kTop = 0x1p+250, kBottom = 0x1p-250;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

double up(double x) { return std::nextafter(x, kInf); }
double down(double x) { return std::nextafter(x, -kInf); }

Path segment(Point a, Point b, double bulge = 0.0)
{
    Path p;
    p.moveTo(a);
    p.bulgeTo(b, bulge);
    return p;
}

bool samePoint(Point a, Point b) { return a.x == b.x && a.y == b.y; }

bool sameBox(const Box& a, const Box& b)
{
    return a.xmin == b.xmin && a.xmax == b.xmax && a.ymin == b.ymin && a.ymax == b.ymax;
}

bool noNearest(const Nearest& n) { return n.path == -1 && n.seg == -1 && n.distance == kInf; }

bool emptyNesting(const Nesting& n)
{
    return n.parent.empty() && n.depth.empty() && n.duplicateOf.empty() && n.crossing.empty();
}

// ---------------------------------------------------------------------------------------- D1

void decisions()
{
    long bad = 0, cases = 0;
    auto expect = [&](bool got, bool want, const char* what) {
        ++cases;
        if (got != want) {
            ++bad;
            std::printf("  D1 %s: inDomain %d, expected %d\n", what, static_cast<int>(got), static_cast<int>(want));
        }
    };
    // Points.
    expect(inDomain(pt(kTop, -kTop)), true, "point at (2^250, -2^250)");
    expect(inDomain(pt(up(kTop), 0)), false, "point just beyond 2^250");
    expect(inDomain(pt(0, -up(kTop))), false, "point just beyond -2^250");
    expect(inDomain(pt(std::nan(""), 0)), false, "point NaN");
    expect(inDomain(pt(0, kInf)), false, "point infinite");
    expect(inDomain(pt(0x1p-1074, 0)), true, "point at the smallest double (points have no lower bound)");
    // Paths: empty, one point, no extent.
    expect(inDomain(Path()), true, "empty path");
    {
        Path one;
        one.moveTo(pt(kTop, kTop));
        expect(inDomain(one), true, "one point at the corner");
        Path same = segment(pt(1, 1), pt(1, 1));
        expect(inDomain(same), true, "two equal points (no extent)");
    }
    // Half diagonals at the upper edge: a segment of length 2^251 has a half diagonal of
    // exactly 2^250; the coordinates stay within 2^250.
    expect(inDomain(segment(pt(-kTop, 0), pt(kTop, 0))), true, "half diagonal exactly 2^250");
    expect(inDomain(segment(pt(-kTop, 0), pt(kTop, 0x1p+200))), false, "half diagonal just above 2^250");
    expect(inDomain(segment(pt(-kTop, 0), pt(down(kTop), 0x1p+200))), true,
           "half diagonal just under 2^250 with a height");
    expect(inDomain(segment(pt(-kTop, 0), pt(up(kTop), 0))), false, "coordinate just beyond 2^250");
    // Half diagonals at the lower edge.
    expect(inDomain(segment(pt(0, 0), pt(0x1p-249, 0))), true, "half diagonal exactly 2^-250");
    expect(inDomain(segment(pt(0, 0), pt(down(0x1p-249), 0))), false, "half diagonal just under 2^-250");
    expect(inDomain(segment(pt(1, 1), pt(1 + 0x1p-200, 1))), true, "small path away from the origin");
    // The rounded half diagonal of a w x h box with w = 2^-249 (1 - 2^-53), h = 2^-276 is
    // 2^-250 in doubles, while the exact one is 2^-250 sqrt(1 - 2^-52 + 2^-54 + 2^-106) < 2^-250.
    {
        const double w = down(0x1p-249), h = 0x1.fep-276;
        const double rounded = 0.5 * hypot(w, h);
        std::printf("D1: the near tie at 2^-250: half diagonal rounded to %a, 2^-250 is %a\n", rounded, kBottom);
        expect(inDomain(segment(pt(0, 0), pt(w, h))), false, "half diagonal under 2^-250 by 2^-53, rounded to it");
        expect(inDomain(segment(pt(0, 0), pt(0x1p-249, h))), true, "half diagonal above 2^-250 by 2^-55");
    }
    // Bulges.
    expect(inDomain(segment(pt(0, 0), pt(1, 0), std::nan(""))), false, "bulge NaN");
    expect(inDomain(segment(pt(0, 0), pt(1, 0), kInf)), false, "bulge infinite");
    {
        Path open = segment(pt(0, 0), pt(1, 0));
        open.v[1].bulge = std::nan("");                 // the last bulge of an open path is unused
        expect(inDomain(open), true, "unused last bulge of an open path NaN");
        open.closed = true;
        expect(inDomain(open), false, "the same path closed");
    }
    // An arc whose box reaches beyond the edge, from coordinates inside it: chord 2, bulge
    // b, sagitta b; radius (1 + b^2) / (2 b).
    expect(inDomain(segment(pt(-1, 0), pt(1, 0), 0x1p+240)), true, "near-full arc of radius 2^239");
    expect(inDomain(segment(pt(-1, 0), pt(1, 0), 0x1p+251)), false, "near-full arc of radius 2^250");
    expect(inDomain(segment(pt(-1, 0), pt(1, 0), 1e300)), false, "arc of bulge 1e300");
    // Options.
    {
        Options o;
        expect(inDomain(o), true, "eps 0 (automatic)");
        for (double e : {kBottom, kTop, 1e-3})
            o.eps = e, expect(inDomain(o), true, "eps at an edge or inside");
        for (double e : {down(kBottom), up(kTop), -1e-3, kInf, std::nan(""), 0x1p-1074})
            o.eps = e, expect(inDomain(o), false, "eps beyond an edge, negative or not finite");
    }
    // Paths: every path on its own.
    {
        Paths ps{genRect(0, 0, 1, 1), segment(pt(0, 0), pt(0x1p-260, 0))};
        expect(inDomain(ps), false, "a set with one path under the floor");
        ps[1] = segment(pt(0, 0), pt(0x1p-249, 0));
        expect(inDomain(ps), true, "a set at the floor");
    }
    // Regions: the box of the whole region; a loop of it may be as small as it likes.
    {
        const Region r = RegionAccess::assemble({genRect(0, 0, 1, 1), genRect(0.5, 0.5, 0.5 + 0x1p-300, 0.5 + 0x1p-300)},
                                                {-1, 0}, 0x1p-32);
        expect(r.size() == 2 && r.status() == Status::Ok, true, "a region with a hole of 2^-300 is assembled");
        expect(inDomain(r), true, "a region with a hole of 2^-300");
        expect(inDomain(Region()), true, "the empty region");
        std::vector<Contour> far = r.contours();
        for (Contour& c : far) {
            c.path = scalePow2(c.path, 260);
            c.bounds = detail::pathBounds(c.path);
        }
        expect(inDomain(RegionAccess::adopt(far, 1.0)), false, "a region scaled by 2^260");
        const Region beyond = RegionAccess::assemble({scalePow2(genRect(0, 0, 1, 1), 260)}, {-1}, 1.0);
        expect(inDomain(beyond), false, "a region assembled beyond the domain (the library's own way in)");
        const Region moved = transformed(r, Transform::scale(0x1p+260));
        expect(moved.empty() && moved.status() == Status::InvalidInput, true, "transformed beyond the domain: refused");
    }
    // arcOf: the segment rule (no lower bound; coordinates and the box of the arc).
    {
        Path tiny = segment(pt(0, 0), pt(0x1p-300, 0), 0.5);
        ArcInfo info;
        expect(arcOf(tiny, 0, info) && info.radius > 0.0, true, "arcOf of an arc of 2^-300 (a segment may be small)");
        expect(arcOf(segment(pt(-1, 0), pt(1, 0), 0x1p+251), 0, info), false, "arcOf of an arc reaching 2^250");
        expect(arcOf(segment(pt(0, 0), pt(up(kTop), 0), 0.5), 0, info), false, "arcOf with an end beyond 2^250");
    }
    std::printf("D1: %ld decisions\n", cases);
    GUARANTEE("D1 inDomain decisions wrong", static_cast<double>(bad), 0.0);
}

// ---------------------------------------------------------------------------------------- D2

struct Tally {
    long checked = 0, failed = 0;
    void operator()(bool ok, const char* what)
    {
        ++checked;
        if (!ok) {
            ++failed;
            std::printf("  D2 %s\n", what);
        }
    }
};

Region assembled(const Paths& loops, const std::vector<int>& parent)
{
    Box box;
    for (const Path& p : loops)
        detail::extendBox(box, detail::pathBounds(p));
    return RegionAccess::assemble(loops, parent, tolerance(box));
}

// A region whose loops are scaled by 2^k without any check (adopt), for regions outside.
Region adoptedScaled(const Region& r, int k)
{
    std::vector<Contour> c = r.contours();
    for (Contour& x : c) {
        x.path = scalePow2(x.path, k);
        x.bounds = detail::pathBounds(x.path);
        x.area = ldexp(x.area, 2 * k);
    }
    return RegionAccess::adopt(c, ldexp(r.tolerance(), k));
}

Status nodeStatus(const Paths& boundary, const Paths& open, detail::Workspace& ws)
{
    std::vector<detail::NodingPath> in;
    for (const Path& p : boundary) {
        detail::NodingPath n;
        n.path = &p;
        in.push_back(n);
    }
    for (const Path& p : open) {
        detail::NodingPath n;
        n.path = &p;
        n.role = detail::Open;
        in.push_back(n);
    }
    detail::NodingOptions opt;
    return detail::node(in.data(), in.size(), opt, ws);
}

// The answers inside, at the upper edge (a 2^250 x 2^249 rectangle) and at the lower edge
// (a 2^-249 x 2^-249 rectangle, half diagonal 0.71 2^-249 = 1.41 2^-250), and the refusals just
// outside (the same rectangles with a corner one double beyond 2^250, or scaled to a half
// diagonal of 0.71 2^-250).
void entryPoints()
{
    Tally t;
    const double H = kTop, h = 0x1p-249;
    const Path hi = genRect(0, 0, H, 0.5 * H);
    const Path lo = genRect(0, 0, h, h);
    const Path hiOut = genRect(0, 0, up(H), 0.5 * H);
    const Path loOut = genRect(0, 0, 0.5 * h, 0.5 * h);
    const Path nanPath = genRect(0, 0, std::nan(""), 1);
    const std::vector<Path> outs{hiOut, loOut, nanPath};

    // ---- core
    t(transformed(hi, Transform::scale(0.5)).v.size() == 4 && transformed(hi, Transform::scale(2.0)).v.empty(),
      "core transformed: 2^-1 inside, 2^1 takes the rectangle beyond 2^250 and is refused");
    t(transformed(lo, Transform::scale(2.0)).v.size() == 4 && transformed(lo, Transform::scale(0.5)).v.empty(),
      "core transformed: at the lower edge");
    t(translated(lo, 1.0, 1.0).v.size() == 4 && translated(hi, H, 0).v.empty(), "core translated");
    t(reversed(hi).v.size() == 4 && reversed(lo).v.size() == 4, "core reversed inside");
    t(stamped(hi, 3).v.size() == 4 && splitArcs(hi, 0.1).v.size() == 4 && normalized(lo).v.size() == 4,
      "core stamped, splitArcs, normalized inside");
    t(normalized(lo, 0x1p-250).v.size() == 4 && normalized(lo, down(0x1p-250)).v.empty() &&
          normalized(hi, up(kTop)).v.empty(),
      "core normalized: eps at the edge accepted, beyond refused");
    for (const Path& q : outs)
        t(reversed(q).v.empty() && stamped(q, 1).v.empty() && splitArcs(q, 0.1).v.empty() && normalized(q).v.empty() &&
              transformed(q, Transform()).v.empty() && translated(q, 0, 0).v.empty(),
          "core: a path outside refused by reversed, stamped, splitArcs, normalized, transformed, translated");
    {
        const Region rh = assembled({hi}, {-1}), rl = assembled({lo}, {-1});
        t(rh.size() == 1 && rh.status() == Status::Ok && rl.size() == 1 && rl.status() == Status::Ok,
          "core regions at both edges assembled");
        const Region bigger = transformed(rh, Transform::scale(2.0));
        const Region smaller = transformed(rl, Transform::scale(0.5));
        t(bigger.empty() && bigger.status() == Status::InvalidInput && smaller.empty() &&
              smaller.status() == Status::InvalidInput,
          "core transformed(Region) beyond the edges: InvalidInput, empty");
        t(translated(rh, H, 0).status() == Status::InvalidInput && translated(rl, 1, 1).status() == Status::Ok,
          "core translated(Region)");
        t(dropSmall(rh, 0.0).size() == 1 && dropSmall(adoptedScaled(rh, 1), 0.0).status() == Status::InvalidInput,
          "core dropSmall inside, and of a region outside");
    }

    // ---- measure
    t(area(hi) == 0x1p+499 && length(hi) == 3 * H && sameBox(bounds(hi), detail::pathBounds(hi)) &&
          isCounterClockwise(hi) && isConvex(hi) && !isCircle(hi),
      "measure at the upper edge");
    t(area(lo) == h * h && length(lo) == 4 * h && isCounterClockwise(lo) && isConvex(lo) &&
          orientedCounterClockwise(lo).v.size() == 4,
      "measure at the lower edge");
    t(samePoint(pointAt(hi, H), pt(H, 0)) && longestSegment(hi) == 0 && rotateStart(lo, 1, 0.5).v.size() == 5 &&
          splitAt(hi, 0.5 * H)[1].v.size() == 6,
      "measure pointAt, longestSegment, rotateStart, splitAt inside");
    {
        Point c;
        double r = 0.0;
        t(isCircle(genCircle(pt(0, 0), 0x1p+249), &c, &r) && r == 0x1p+249, "measure isCircle at the upper edge");
    }
    for (const Path& q : outs) {
        Point c, tan;
        double r = 0.0;
        const std::vector<Path> parts = splitAt(q, 0.1);
        t(area(q) == 0.0 && length(q) == 0.0 && bounds(q).empty() && bounds(Paths{hi, q}).empty() &&
              !isCounterClockwise(q) && orientedCounterClockwise(q).v.empty() && !isCircle(q, &c, &r) &&
              !isConvex(q) && samePoint(pointAt(q, 0.1, &tan), Point()) && samePoint(tan, Point()) &&
              longestSegment(q) == 0 && rotateStart(q, 0).v.empty() && parts.size() == 2 && parts[0].v.empty() &&
              parts[1].v.empty(),
          "measure: every function refuses a path outside");
    }

    // ---- query
    {
        const Region rh = assembled({hi}, {-1});
        const Region rl = assembled({lo}, {-1});
        const Region out = adoptedScaled(rh, 1);
        Contour ch;
        ch.path = hi;
        const Point inHi = pt(0.5 * H, 0.25 * H), inLo = pt(0.5 * h, 0.5 * h);
        t(locate(rh, inHi, 1.0) == Location::Inside && locate(rl, inLo, 0.0) == Location::Inside &&
              locate(ch, inHi, 1.0) == Location::Inside && windingNumber(Paths{hi}, inHi) == 1 &&
              windingNumber(Paths{lo}, inLo) == 1,
          "query locate and windingNumber at both edges");
        t(nearest(hi, pt(0.5 * H, -0.25 * H)).distance == 0.25 * H && distance(rh, pt(H, H)) == 0.5 * H &&
              distance(lo, pt(2 * h, 0.5 * h)) == h && distance(hi, lo) == 0.0 &&
              distance(lo, genRect(2 * h, 0, 3 * h, h)) == h,
          "query nearest and distance at both edges");
        const Nesting n = nest({hi, genRect(0.25 * H, 0.125 * H, 0.5 * H, 0.25 * H)});
        t(n.parent.size() == 2 && n.parent[1] == 0 && nest({lo}, 0x1p-250).parent.size() == 1,
          "query nest at the edges, tol 2^-250 accepted");
        const Locator L(rh), P(Paths{lo});
        t(L.locate(inHi, 1.0) == Location::Inside && L.nearest(pt(H, H)).distance == 0.5 * H &&
              P.anyCloser(pt(2 * h, 0.5 * h), 1.5 * h) && P.pathsWithin(pt(2 * h, 0.5 * h), 1.5 * h).size() == 1 &&
              P.distance(genRect(2 * h, 0, 3 * h, h)) == h,
          "query Locator at both edges");
        // Refusals.
        const Point pOut = pt(up(H), 0);
        Contour co;
        co.path = hiOut;
        t(locate(out, inHi, 1.0) == Location::Outside && locate(rh, pOut, 1.0) == Location::Outside &&
              locate(co, inHi, 1.0) == Location::Outside && windingNumber(Paths{hiOut}, inHi) == 0 &&
              windingNumber(Paths{hi}, pOut) == 0,
          "query locate and windingNumber refuse");
        t(noNearest(nearest(hiOut, inHi)) && noNearest(nearest(out, inHi)) && noNearest(nearest(hi, pOut)) &&
              distance(loOut, inLo) == kInf && distance(out, inHi) == kInf && distance(hi, loOut) == kInf &&
              distance(nanPath, hi) == kInf,
          "query nearest and distance refuse");
        t(emptyNesting(nest({hi, loOut})) && emptyNesting(nest({lo}, down(0x1p-250))) &&
              emptyNesting(nest({lo}, -1.0)) && emptyNesting(nest({hi}, up(kTop))),
          "query nest refuses loops and tols outside");
        const Locator LO(out), PO(Paths{lo, loOut});
        t(LO.locate(inHi, 1.0) == Location::Outside && noNearest(LO.nearest(inHi)) && noNearest(PO.nearest(inLo)) &&
              !PO.anyCloser(inLo, 1.0) && PO.pathsWithin(inLo, 1.0).empty() && PO.distance(lo) == kInf &&
              noNearest(L.nearest(pOut)) && !L.anyCloser(pOut, kTop) && L.pathsWithin(pOut, kTop).empty() &&
              L.locate(pOut, 1.0) == Location::Outside && L.distance(hiOut) == kInf,
          "query Locator refuses");
    }

    // ---- polyline
    {
        const Region rl = assembled({genCircle(pt(0, 0), 0x1p-249)}, {-1});
        t(flatten(genCircle(pt(0, 0), 0x1p+249), 0x1p+240).size() > 2 && flatten(rl, 0x1p-260).size() == 1 &&
              flatten(rl, 0x1p-260)[0].size() > 2,
          "polyline flatten at both edges");
        t(flatten(hiOut, 1.0).empty() && flatten(genCircle(pt(0, 0), 0x1p-251), 0x1p-260).empty() &&
              flatten(adoptedScaled(rl, -2), 0x1p-262).empty(),
          "polyline flatten refuses");
    }

    // ---- clip
    {
        const Region rh = assembled({hi}, {-1});
        const Region out = adoptedScaled(rh, 1);
        const Path across = segment(pt(-0.5 * H, 0.25 * H), pt(0.5 * H, 0.25 * H));
        const Path acrossOut = segment(pt(-up(H), 0.25 * H), pt(0.5 * H, 0.25 * H));
        const std::vector<ClipPiece> pieces = clipOpen(Paths{across, acrossOut}, rh);
        bool onlyFirst = !pieces.empty();
        for (const ClipPiece& p : pieces)
            onlyFirst = onlyFirst && p.source == 0;
        t(pieces.size() == 2 && onlyFirst, "clip clipOpen: the path inside cut in two, the path outside has no piece");
        t(clipInside(Paths{across}, rh).size() == 1 && clipOutside(Paths{across}, rh).size() == 1,
          "clip clipInside, clipOutside inside");
        const PathSides s = sides(across, rh);
        t(s.inside && s.outside && crosses(across, rh) && !within(across, rh) && !avoids(across, rh),
          "clip sides and predicates inside");
        Options tooSmall;
        tooSmall.eps = down(0x1p-250);
        t(clipOpen(Paths{across}, out).empty() && clipOpen(Paths{across}, rh, tooSmall).empty() &&
              clipInside(Paths{across}, out).empty() && clipOutside(Paths{across}, out).empty(),
          "clip clipOpen refuses a region or an eps outside");
        const PathSides so = sides(acrossOut, rh);
        t(!so.inside && !so.outside && !so.boundary && !within(acrossOut, rh) && !avoids(acrossOut, rh) &&
              !crosses(acrossOut, rh) && !within(across, out) && !avoids(across, out) && !within(across, rh, tooSmall),
          "clip sides and predicates refuse (false)");
        const Locator L(rh);
        const PathSides sl = L.sides(acrossOut);
        t(L.sides(across).inside && L.clipOpen(Paths{across}).size() == 2 && !sl.inside && !sl.outside &&
              !sl.boundary && !L.within(acrossOut) && !L.avoids(acrossOut) && L.clipOpen(Paths{acrossOut}).empty(),
          "clip Locator forms inside and refusing");
        const std::vector<Interval> iy = levelIntervalsY(rh, 0.25 * H), ix = levelIntervalsX(rh, 0.5 * H);
        t(iy.size() == 1 && iy[0].lo == 0.0 && iy[0].hi == H && ix.size() == 1 && ix[0].hi == 0.5 * H,
          "clip levelIntervals at the upper edge");
        t(levelIntervalsY(out, 0.25 * H).empty() && levelIntervalsX(rh, up(H)).empty() &&
              levelIntervalsY(rh, -up(H)).empty(),
          "clip levelIntervals refuse a region or a level outside");
        Box w;
        w.xmin = 0.25 * H;
        w.xmax = kInf;
        w.ymin = -kInf;
        w.ymax = kInf;
        const Box b = boundsInWindow(rh, w);
        t(b.xmin == 0.25 * H && b.xmax == H && b.ymin == 0.0 && b.ymax == 0.5 * H && boundsInWindow(out, w).empty(),
          "clip boundsInWindow inside, refusing a region outside");
    }

    // ---- arr (noding)
    {
        detail::Workspace ws;
        t(nodeStatus({hi}, {}, ws) == Status::Ok && ws.stats.vertices == 4, "arr node at the upper edge");
        t(nodeStatus({lo}, {segment(pt(0, 0.5 * h), pt(h, 0.5 * h))}, ws) == Status::Ok && ws.stats.vertices == 6,
          "arr node at the lower edge");
        t(nodeStatus({hiOut}, {}, ws) == Status::InvalidInput && nodeStatus({hi, loOut}, {}, ws) == Status::InvalidInput &&
              nodeStatus({hi}, {nanPath}, ws) == Status::InvalidInput,
          "arr node refuses a path outside");
    }
    std::printf("D2: %ld entry-point checks\n", t.checked);
    GUARANTEE("D2 entry points not answering inside or not refusing outside", static_cast<double>(t.failed), 0.0);
}

// ---------------------------------------------------------------------------------------- D5

// The scalar arguments of the queries and of flatten (options.h): a
// distance (the tol of locate, dist, radius) in [0, 2^250], the cutoff of nearest and the
// chordTol of flatten in [-2^250, 2^250]; NaN and the infinities outside. Inside, the answer of
// the definition (OnBoundary within tol of the boundary, the paths within the radius, ...); at
// the edges and one double beyond, refused. The region is the verifier's: a 4 x 4 square with a
// 1 x 1 hole at (1, 1); (4, 2) is on its boundary, (3, 3) at distance 1 from the square and
// sqrt 2 from the hole, (8, 2) at 4 from the square.
void scalarArguments()
{
    Tally t;
    const double nan = std::nan("");
    const Path outer = genRect(0, 0, 4, 4);
    const Region R = assembled({outer, reversed(genRect(1, 1, 2, 2))}, {-1, 0});
    const Contour& C = R[0];
    const Locator L(R);
    const Point on = pt(4, 2), in = pt(3, 3), far = pt(8, 2);
    const double badDist[] = {nan, -1.0, -0x1p-1074, kInf, -kInf, 1e300, up(kTop)};
    const double badSigned[] = {nan, kInf, -kInf, 1e300, -1e300, up(kTop), -up(kTop)};

    // ---- the tol of locate (both forms) and of Locator::locate
    t(R.status() == Status::Ok && locate(R, on, 0.0) == Location::OnBoundary &&
          locate(C, on, 0.0) == Location::OnBoundary && L.locate(on, 0.0) == Location::OnBoundary,
      "D5 locate: tol 0, a point on the boundary is OnBoundary");
    t(locate(R, on, 0x1p-1074) == Location::OnBoundary && locate(R, in, 0.5) == Location::Inside &&
          L.locate(in, 0.5) == Location::Inside && locate(R, in, 1.0) == Location::OnBoundary &&
          L.locate(in, 1.0) == Location::OnBoundary,
      "D5 locate: inside the domain, OnBoundary exactly within tol");
    t(locate(R, in, kTop) == Location::OnBoundary && locate(C, far, kTop) == Location::OnBoundary &&
          L.locate(far, kTop) == Location::OnBoundary,
      "D5 locate: tol 2^250, every point within it is OnBoundary");
    for (const double tol : badDist)
        t(locate(R, on, tol) == Location::Outside && locate(R, in, tol) == Location::Outside &&
              locate(C, on, tol) == Location::Outside && locate(C, in, tol) == Location::Outside &&
              L.locate(on, tol) == Location::Outside && L.locate(in, tol) == Location::Outside,
          "D5 locate: a tol outside [0, 2^250] (NaN, negative, infinite, beyond) is refused");

    // ---- the cutoff of Locator::nearest
    const Nearest n0 = L.nearest(in);
    t(n0.path >= 0 && n0.distance == 1.0, "D5 nearest: no cutoff");
    t(L.nearest(in, -1.0).distance == 1.0 && L.nearest(in, -kTop).distance == 1.0 &&
          L.nearest(in, kTop).distance == 1.0 && L.nearest(in, 1.0).distance == 1.0 && noNearest(L.nearest(in, 0.5)),
      "D5 nearest: a cutoff in [-2^250, 2^250], negative none");
    for (const double cutoff : badSigned)
        t(noNearest(L.nearest(in, cutoff)) && noNearest(L.nearest(on, cutoff)),
          "D5 nearest: a cutoff that is NaN, infinite or beyond 2^250 is refused");

    // ---- the dist of anyCloser and the radius of pathsWithin
    t(L.anyCloser(in, 1.5) && !L.anyCloser(in, 1.0) && !L.anyCloser(in, 0.0) && L.anyCloser(far, kTop),
      "D5 anyCloser inside the domain");
    t(L.pathsWithin(in, 1.0).size() == 1 && L.pathsWithin(in, 1.5).size() == 2 && L.pathsWithin(in, 0.5).empty() && L.pathsWithin(on, 0.0).size() == 1 &&
          L.pathsWithin(far, kTop).size() == 2,
      "D5 pathsWithin inside the domain");
    for (const double d : badDist)
        t(!L.anyCloser(in, d) && !L.anyCloser(far, d) && L.pathsWithin(in, d).empty() &&
              L.pathsWithin(on, d).empty(),
          "D5 anyCloser and pathsWithin: a distance outside [0, 2^250] is refused");

    // ---- the chordTol of flatten
    const Path circ = genCircle(pt(0, 0), 1);
    const Region RC = assembled({circ}, {-1});
    const std::size_t chords = circ.v.size();
    t(flatten(circ, 0.0).size() == chords && flatten(circ, -1.0).size() == chords &&
          flatten(circ, -kTop).size() == chords && flatten(RC, -kTop).size() == 1 &&
          flatten(RC, -kTop)[0].size() == chords,
      "D5 flatten: a chordTol in [-2^250, 0] gives the chords");
    t(flatten(circ, kTop).size() >= chords && flatten(circ, 1e-3).size() > 50 && flatten(RC, kTop).size() == 1,
      "D5 flatten: a chordTol in (0, 2^250]");
    for (const double tol : badSigned)
        t(flatten(circ, tol).empty() && flatten(RC, tol).empty(),
          "D5 flatten: a chordTol that is NaN, infinite or beyond 2^250 is refused");

    std::printf("D5: %ld checks of the scalar arguments\n", t.checked);
    GUARANTEE("D5 scalar arguments not answering inside or not refusing outside", static_cast<double>(t.failed), 0.0);
}

// ---------------------------------------------------------------------------------------- D6

// A segment inside the domain may be as small as it likes (options.h): here chords of one,
// two and three units of 2^-1074, along x and on the diagonal, with the bulges (both signs,
// 2^826 up to 2^1023) that give an arc whose box is inside the domain, a loop of the arc and
// its chord, closed and open, its vertices at y0 = 0, 2^-1000 and 2^-300. G11: the area
// against the circular segment r^2 (theta - sin theta) / 2 in long double, r = c (b + 1/b) / 4,
// theta = 4 atan |b|; the length against r theta (plus the chord when closed). G14: the area
// of the loop scaled by 2 and by 2^k to the top of the domain is the area times 4^k bit for
// bit. The distance from the circle's centre to the loop is r. A one-unit chord rounds to 0
// when halved, so area() must not halve it.
void subnormalChords()
{
    double worstArea = 0.0, worstLength = 0.0, worstDistance = 0.0;
    long cases = 0, scaleBad = 0, scales = 0;
    const double offsets[] = {0.0, 0x1p-1000, 0x1p-300};
    for (int units = 1; units <= 3; ++units) {
        const double c1 = units * 0x1p-1074;
        for (int diagonal = 0; diagonal <= 1; ++diagonal) {
            for (const double y0 : offsets) {
                // The chord of the stored ends: y0 + c1 rounds to y0 beside 2^-300, and a
                // diagonal chord is then along x.
                const double y1 = diagonal ? y0 + c1 : y0;
                const Real dy = static_cast<Real>(y1) - static_cast<Real>(y0);
                const Real chord = sqrt(static_cast<Real>(c1) * static_cast<Real>(c1) + dy * dy);
                for (int k = 820; k <= 1023; ++k) {
                    for (int sign = -1; sign <= 1; sign += 2) {
                        for (int closed = 0; closed <= 1; ++closed) {
                            const double b = sign * ldexp(1.0, k);
                            Path p;
                            p.closed = closed != 0;
                            Vertex a, e;
                            a.p = pt(0.0, y0);
                            a.bulge = b;
                            e.p = pt(c1, y1);
                            p.v = {a, e};
                            if (!inDomain(p))
                                continue;
                            ++cases;
                            const Real ab = fabs(static_cast<Real>(b));
                            const Real r = chord * (ab + 1 / ab) / 4;
                            const Real theta = 4 * atan(ab);
                            const Real seg = r * r * (theta - sin(theta)) / 2;
                            const Real wantArea = sign * seg;
                            const Real wantLength = r * theta + (closed ? chord : 0);
                            const double got = area(p);
                            const double ra = static_cast<double>(fabs((got - wantArea) / wantArea));
                            const double rl = static_cast<double>(fabs((length(p) - wantLength) / wantLength));
                            worstArea = std::max(worstArea, isnan(ra) ? kInf : ra);
                            worstLength = std::max(worstLength, isnan(rl) ? kInf : rl);
                            GUARANTEE("D6 G11 area of a subnormal chord with a huge bulge, relative", ra, 1e-13);
                            GUARANTEE("D6 G11 length of a subnormal chord with a huge bulge, relative", rl, 1e-13);
                            for (int s = 1; s <= 600; s *= 2) {
                                const Path q = transformed(p, Transform::scale(ldexp(1.0, s)));
                                if (q.v.empty())
                                    break;
                                ++scales;
                                if (!(area(q) == ldexp(got, 2 * s)))
                                    ++scaleBad;
                            }
                            if (!diagonal) {
                                // The centre: (c / 2, y0 - sign r) to within 2^-1074 and the
                                // rounding of y0 - r, both far below 1e-13 r.
                                const Point centre = pt(0.0, y0 - sign * static_cast<double>(r));
                                const double rd = static_cast<double>(
                                    fabs((static_cast<Real>(distance(p, centre)) - r) / r));
                                worstDistance = std::max(worstDistance, isnan(rd) ? kInf : rd);
                                GUARANTEE("D6 distance from the centre of a subnormal chord's circle, relative", rd,
                                          1e-13);
                            }
                        }
                    }
                }
            }
        }
    }
    std::printf("D6: %ld subnormal chords with huge bulges: area %.3g, length %.3g, distance %.3g relative; "
                "%ld scaled areas, %ld not exact\n",
                cases, worstArea, worstLength, worstDistance, scales, scaleBad);
    GUARANTEE("D6 G14 area of a subnormal chord scaled by 2^k not exact", static_cast<double>(scaleBad), 0.0);
    CHECK(cases > 1000 && scales > cases);
}

// ---------------------------------------------------------------------------------------- D7

// The numbers compared with what a function measures (options.h): the
// arcLength of pointAt and splitAt, the t of rotateStart, the maxSweep of splitArcs, the minArea
// of dropSmall, the minLength of levelIntervalsX/Y. Every finite value has its meaning (clamped
// to the path, keeping or dropping all); NaN and the infinities are refused with the result of
// the empty input. splitArcs reserves its whole output first: a count no memory holds fails at
// once with std::bad_alloc, not after building the vertices that fit.
void measuredScalars()
{
    Tally t;
    const double nan = std::nan("");
    const double bad[] = {nan, kInf, -kInf};
    const Path sq = genRect(0, 0, 4, 4);
    const Region R = assembled({sq, reversed(genRect(1, 1, 2, 2))}, {-1, 0});
    const Path circ = genCircle(pt(0, 0), 1);

    Point tan;
    t(samePoint(pointAt(sq, 2.0, &tan), pt(2, 0)) && samePoint(pointAt(sq, -1e300), pt(0, 0)) &&
          samePoint(pointAt(sq, 1e300), pt(0, 0)) && samePoint(pointAt(sq, 16.0), pt(0, 0)),
      "D7 pointAt: a finite arcLength, clamped to the path");
    t(splitAt(sq, 2.0).size() == 2 && length(splitAt(sq, 2.0)[1]) == 16.0 && length(splitAt(sq, 1e300)[1]) == 16.0 &&
          length(splitAt(sq, -1e300)[1]) == 16.0,
      "D7 splitAt: a finite arcLength");
    t(rotateStart(sq, 1, 0.5).v.size() == 5 && rotateStart(sq, 1, -1e300).v.size() == 4 &&
          rotateStart(sq, 1, 1e300).v.size() == 4,
      "D7 rotateStart: a finite t, clamped to the segment");
    t(splitArcs(circ, 1.0).v.size() > circ.v.size() && splitArcs(circ, 1e300).v.size() == circ.v.size() &&
          splitArcs(circ, -1.0).v.size() == circ.v.size(),
      "D7 splitArcs: a finite maxSweep (not positive: unchanged)");
    t(dropSmall(R, 0.0).size() == 2 && dropSmall(R, -1e300).size() == 2 && dropSmall(R, 2.0).size() == 1 &&
          dropSmall(R, 1e300).empty() && dropSmall(R, 1e300).status() == Status::Ok,
      "D7 dropSmall: a finite minArea");
    t(levelIntervalsY(R, 3.0, 0.0).size() == 1 && levelIntervalsY(R, 3.0, -1e300).size() == 1 &&
          levelIntervalsY(R, 3.0, 1e300).empty() && levelIntervalsX(R, 1.5, 1.5).size() == 1,
      "D7 levelIntervals: a finite minLength");
    for (const double s : bad) {
        tan = pt(7, 7);
        t(samePoint(pointAt(sq, s, &tan), pt(0, 0)) && samePoint(tan, pt(0, 0)),
          "D7 pointAt: a NaN or infinite arcLength is refused");
        const std::vector<Path> parts = splitAt(sq, s);
        t(parts.size() == 2 && parts[0].v.empty() && parts[1].v.empty(),
          "D7 splitAt: a NaN or infinite arcLength is refused");
        t(rotateStart(sq, 1, s).v.empty(), "D7 rotateStart: a NaN or infinite t is refused");
        t(splitArcs(circ, s).v.empty(), "D7 splitArcs: a NaN or infinite maxSweep is refused");
        t(dropSmall(R, s).empty() && dropSmall(R, s).status() == Status::InvalidInput,
          "D7 dropSmall: a NaN or infinite minArea is refused");
        t(levelIntervalsY(R, 3.0, s).empty() && levelIntervalsX(R, 3.0, s).empty(),
          "D7 levelIntervals: a NaN or infinite minLength is refused");
    }
    bool threw = false;
    try {
        (void)splitArcs(circ, 1e-15);   // about 6e15 vertices: beyond any memory
    } catch (const std::bad_alloc&) {
        threw = true;
    }
    t(threw, "D7 splitArcs: an output no memory holds fails at once with bad_alloc");

    std::printf("D7: %ld checks of the measured scalars\n", t.checked);
    GUARANTEE("D7 measured scalars not answering inside or not refusing outside", static_cast<double>(t.failed), 0.0);
}

// ---------------------------------------------------------------------------------------- D3

Point scaledPoint(Point p, int k) { return pt(ldexp(p.x, k), ldexp(p.y, k)); }

bool sameScaled(const Nearest& a, const Nearest& b, int k)
{
    return b.path == a.path && b.seg == a.seg && b.t == a.t && b.distance == ldexp(a.distance, k) &&
           samePoint(b.point, scaledPoint(a.point, k));
}

bool sameNesting(const Nesting& a, const Nesting& b)
{
    return a.parent == b.parent && a.depth == b.depth && a.duplicateOf == b.duplicateOf && a.crossing == b.crossing;
}

bool sameScaledBox(const Box& a, const Box& b, int k)
{
    return b.xmin == ldexp(a.xmin, k) && b.xmax == ldexp(a.xmax, k) && b.ymin == ldexp(a.ymin, k) &&
           b.ymax == ldexp(a.ymax, k);
}

// The domain decided on its own terms (long double; the vertices and geom's exact box).
bool expectInDomain(const Path& path)
{
    for (const Vertex& v : path.v)
        if (!(fabs(v.p.x) <= kTop && fabs(v.p.y) <= kTop))
            return false;
    if (path.v.size() < 2)
        return true;
    const Box b = detail::pathBounds(path);
    if (b.xmin == b.xmax && b.ymin == b.ymax)
        return true;
    const Real half = 0.5L * hypot(static_cast<Real>(b.xmax) - b.xmin, static_cast<Real>(b.ymax) - b.ymin);
    return half <= ldexp(1.0L, 250) && half >= ldexp(1.0L, -250);
}

void scaledCorpora(Rng& rng, long count)
{
    long inside = 0, refused = 0, refusedBad = 0, lowest = 1000, highest = -1000;
    long bad[12] = {0};
    const char* names[12] = {"area, length, bounds", "flatten", "windingNumber", "locate(Region)",
                             "nearest(Region)", "distance(Path, Path)", "nest", "Locator",
                             "clipOpen", "noding counts", "transformed(Region)", "status"};
    detail::Workspace ws0, wsk;
    for (long c = 0; c < count; ++c) {
        // A corpus within [-1.25, 1.25]^2 with a half diagonal near 1.
        const Paths loops = randomLoopWithHoles(rng, rng.range(5, 16), pt(rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2)),
                                                0.5, 1.0, 0.5, 2);
        std::vector<int> parent(loops.size(), 0);
        parent[0] = -1;
        const Region region = assembled(loops, parent);
        Box openBox;
        openBox.xmin = openBox.ymin = -1.0;
        openBox.xmax = openBox.ymax = 1.0;
        const Path open = randomOpenPath(rng, rng.range(2, 8), openBox, 0.5, 2.0);
        std::vector<Point> pts;
        for (int j = 0; j < 16; ++j)
            pts.push_back(pt(rng.uniform(-1.2, 1.2), rng.uniform(-1.2, 1.2)));
        const double tol = 1e-3;
        // At scale 1.
        std::vector<double> a1, l1;
        std::vector<Box> b1;
        for (const Path& p : loops) {
            a1.push_back(area(p));
            l1.push_back(length(p));
            b1.push_back(bounds(p));
        }
        const std::vector<Point> f1 = flatten(loops[0], tol, ChordSide::Centred);
        std::vector<int> w1;
        std::vector<Location> loc1;
        std::vector<Nearest> n1, ln1;
        const Locator L1(region);
        for (const Point& p : pts) {
            w1.push_back(windingNumber(loops, p));
            loc1.push_back(locate(region, p, region.tolerance()));
            n1.push_back(nearest(region, p));
            ln1.push_back(L1.nearest(p));
        }
        const double d1 = distance(open, loops[0]);
        const Nesting nest1 = nest(loops);
        const std::vector<ClipPiece> clip1 = clipOpen(Paths{open}, region);
        const Status s1 = nodeStatus(loops, {open}, ws0);
        const int v1 = ws0.stats.vertices, e1 = ws0.stats.liveEdges;
        CHECK(s1 == Status::Ok && region.status() == Status::Ok);

        std::vector<int> ks;
        for (int k = -262; k <= 262; k += 12)
            ks.push_back(k);
        for (int k = -254; k <= -246; ++k)
            ks.push_back(k);
        for (int k = 246; k <= 252; ++k)
            ks.push_back(k);
        for (int k : ks) {
            const Paths lk = scalePow2(loops, k);
            const Path ok = scalePow2(open, k);
            bool in = expectInDomain(ok);
            for (const Path& p : lk)
                in = in && expectInDomain(p);
            for (const Contour& ct : region.contours())
                in = in && expectInDomain(scalePow2(ct.path, k)) == expectInDomain(scalePow2(ct.path, k));
            const Region rk = transformed(region, Transform::scale(ldexp(1.0, k)));
            if (!in) {
                ++refused;
                // Something outside: whichever is outside is refused.
                bool good = true;
                for (const Path& p : lk)
                    if (!expectInDomain(p))
                        good = good && area(p) == 0.0 && length(p) == 0.0 && bounds(p).empty() &&
                               emptyNesting(nest(lk)) && windingNumber(lk, pt(0, 0)) == 0;
                if (!expectInDomain(ok))
                    good = good && length(ok) == 0.0 && distance(ok, lk[0]) == kInf && clipOpen(Paths{ok}, rk).empty() &&
                           nodeStatus(lk, {ok}, wsk) == Status::InvalidInput;
                if (!good)
                    ++refusedBad;
                continue;
            }
            ++inside;
            lowest = std::min(lowest, static_cast<long>(k));
            highest = std::max(highest, static_cast<long>(k));
            for (std::size_t i = 0; i < lk.size(); ++i)
                if (area(lk[i]) != ldexp(a1[i], 2 * k) || length(lk[i]) != ldexp(l1[i], k) ||
                    !sameScaledBox(b1[i], bounds(lk[i]), k))
                    ++bad[0];
            {
                const std::vector<Point> fk = flatten(lk[0], ldexp(tol, k), ChordSide::Centred);
                bool same = fk.size() == f1.size();
                for (std::size_t i = 0; same && i < fk.size(); ++i)
                    same = samePoint(fk[i], scaledPoint(f1[i], k));
                if (!same)
                    ++bad[1];
            }
            if (rk.status() != Status::Ok || rk.size() != region.size() ||
                rk.tolerance() != ldexp(region.tolerance(), k))
                ++bad[10];
            const Locator Lk(rk);
            for (std::size_t j = 0; j < pts.size(); ++j) {
                const Point pk = scaledPoint(pts[j], k);
                if (windingNumber(lk, pk) != w1[j])
                    ++bad[2];
                if (locate(rk, pk, rk.tolerance()) != loc1[j])
                    ++bad[3];
                if (!inDomain(pk)) {
                    // A query point beyond 2^250 while the drawing is inside (the drawing's size
                    // comes from libm sin and cos, so which k this happens at depends on the
                    // platform): the answer for no geometry, as options.h says.
                    const Nearest nk = nearest(rk, pk), lnk = Lk.nearest(pk);
                    if (nk.path != -1 || nk.distance != kInf)
                        ++bad[4];
                    if (lnk.path != -1 || lnk.distance != kInf || Lk.locate(pk, rk.tolerance()) != Location::Outside)
                        ++bad[7];
                    continue;
                }
                if (!sameScaled(n1[j], nearest(rk, pk), k))
                    ++bad[4];
                if (!sameScaled(ln1[j], Lk.nearest(pk), k) || Lk.locate(pk, rk.tolerance()) != loc1[j])
                    ++bad[7];
            }
            if (distance(ok, lk[0]) != ldexp(d1, k))
                ++bad[5];
            if (!sameNesting(nest(lk), nest1))
                ++bad[6];
            {
                const std::vector<ClipPiece> ck = clipOpen(Paths{ok}, rk);
                bool same = ck.size() == clip1.size();
                for (std::size_t i = 0; same && i < ck.size(); ++i) {
                    same = ck[i].side == clip1[i].side && ck[i].s0 == ldexp(clip1[i].s0, k) &&
                           ck[i].s1 == ldexp(clip1[i].s1, k) && ck[i].path.v.size() == clip1[i].path.v.size();
                    for (std::size_t v = 0; same && v < ck[i].path.v.size(); ++v)
                        same = samePoint(ck[i].path.v[v].p, scaledPoint(clip1[i].path.v[v].p, k)) &&
                               ck[i].path.v[v].bulge == clip1[i].path.v[v].bulge;
                }
                if (!same)
                    ++bad[8];
            }
            if (nodeStatus(lk, {ok}, wsk) != Status::Ok)
                ++bad[11];
            else if (wsk.stats.vertices != v1 || wsk.stats.liveEdges != e1)
                ++bad[9];
        }
    }
    std::printf("D3: %ld corpora at %ld scales inside the domain (2^%ld .. 2^%ld), %ld refused beyond it\n", count,
                inside, lowest, highest, refused);
    CHECK(lowest <= -244 && highest >= 248 && refused > 0);
    char label[160];
    for (int i = 0; i < 12; ++i) {
        std::snprintf(label, sizeof(label), "D3 scaled by 2^k inside the domain, not 2^k x scale 1: %s", names[i]);
        GUARANTEE(label, static_cast<double>(bad[i]), 0.0);
    }
    GUARANTEE("D3 scaled beyond the domain and not refused", static_cast<double>(refusedBad), 0.0);
}

// ---------------------------------------------------------------------------------------- D4

// A corpus of half diagonal about 2^200 moved to coordinates near 2^249: G11 for area and length
// (relative 1e-13), and G10 for locate (the answer of the oracle outside the band
// |distance - tol| <= eps / 16). Bounds far from the origin are checked by t_far.
void farEdge(Rng& rng, long count)
{
    double worstArea = 0.0, worstLength = 0.0;
    long located = 0, locateBad = 0, band = 0;
    for (long c = 0; c < count; ++c) {
        const Paths atOne = randomLoopWithHoles(rng, rng.range(5, 16), pt(0, 0), 0.5, 1.0, 0.5, 2);
        const Paths scaled = scalePow2(atOne, 200);
        const double ang = rng.uniform(0.0, 6.283185307179586);
        const double dx = 0x1.8p+248 * cos(ang), dy = 0x1.8p+248 * sin(ang);
        Paths loops;
        for (const Path& p : scaled)
            loops.push_back(shifted(p, dx, dy));
        CHECK(inDomain(loops));
        std::vector<int> parent(loops.size(), 0);
        parent[0] = -1;
        const Region r = assembled(loops, parent);
        CHECK(r.status() == Status::Ok && r.size() == loops.size());
        for (const Path& p : loops) {
            const double ra = static_cast<double>(fabs((area(p) - refArea(p)) / refArea(p)));
            const double rl = static_cast<double>(fabs((length(p) - refLength(p)) / refLength(p)));
            worstArea = std::max(worstArea, ra);
            worstLength = std::max(worstLength, rl);
            GUARANTEE("D4 G11 area at the far edge of the domain, relative", ra, 1e-13);
            GUARANTEE("D4 G11 length at the far edge of the domain, relative", rl, 1e-13);
        }
        const double eps = r.tolerance();
        const Box bb = r.bounds();
        for (int j = 0; j < 40; ++j) {
            const Point p = pt(rng.uniform(bb.xmin, bb.xmax), rng.uniform(bb.ymin, bb.ymax));
            const long double d = refDistance(loops, p);
            if (fabs(static_cast<double>(d) - eps) <= eps / 16.0) {
                ++band;
                continue;
            }
            const int w = refWinding(loops, p);
            const Location want = d <= static_cast<long double>(eps) ? Location::OnBoundary
                                                                     : (w == 1 ? Location::Inside : Location::Outside);
            ++located;
            if (locate(r, p, eps) != want)
                ++locateBad;
        }
    }
    std::printf("D4: %ld corpora at the far edge: area %.3g, length %.3g relative; %ld points located (%ld in "
                "the band)\n",
                count, worstArea, worstLength, located, band);
    GUARANTEE("D4 G10 locate at the far edge of the domain vs oracle mismatches", static_cast<double>(locateBad), 0.0);
    CHECK(located > 0);
}

// ---------------------------------------------------------------------------------------- D8

// Thin loops over the whole domain. The domain bounds the box of a loop,
// not its thickness: a loop 1e-30 by 1e-300 is inside it, and its area (1e-330) is below the
// doubles. Its orientation must still be its sign: otherwise isCounterClockwise and isConvex
// would be false, orientedCounterClockwise would not reverse its clockwise copy, and a region made
// of it (or moved to that size by transformed) would have a clockwise outer loop and answer
// Outside inside.
//
// The family: widths W = w 2^(kw - 25) for kw from -249 to 249 and heights H = h 2^(kh - 25)
// from W down to the smallest double (kh to -1049), w and h integers of 26 bits, so that every
// area below is exact in long double (a product of 52 bits); placed at the origin or up to 2^24
// sizes from it (coordinates multiples of the quantum of the shape, so every vertex is the
// point it was made as). Shapes, counter-clockwise: a rectangle, a right triangle, a
// parallelogram slanted by up to 2^49 heights (its cross products cancel to the last place),
// the rectangle with its top edge an arc bulging out (bulges 2^-1074 to 0.5) and a lens of two
// such arcs over one chord (no polygon area at all). Each at the scales 2^k that keep it in the
// domain and exact: both ends, the steps next to them and every multiple of 64 between.
//
//   D8.1 orientation: pathOrientation +1, isCounterClockwise true and false for the reversed
//        loop, orientedCounterClockwise reverses the reversed loop, isConvex true for both
//   D8.2 G11 with its allowance (options.h): a loop of segments has the area of the exact sum
//        rounded once (correct rounding, subnormal results included); with arcs the error is
//        at most 1e-13 (|A| + the sum of the sizes of the arc terms) + 2^-1075
//   D8.3 G14: pathAreaScaled gives the same significand at every scale and an exponent moved
//        by 2k; area(2^k p) = 4^k area(p) wherever both are normal doubles
//   D8.4 a region assembled from the clockwise loop has a counter-clockwise outer loop, at
//        every scale through transformed; locate of a point inside the rectangle and the
//        triangle (half the height from its edges, exact arithmetic of the ray) is Inside at
//        every scale and the winding number of the loop there is 1 (with tol 0: the loops are
//        on the axes, where the distance is exact; turned loops are D9.4)
struct ThinLoop {
    Path        loop;
    Real        area = 0;        // exact
    Real        arcSizes = 0;    // sum of |area between an arc and its chord|
    bool        polygon = true;
    bool        located = false; // inside is decided exactly at every scale
    Point       inside;
    const char* what = "";
};

// c^2 g(b) / 8 in long double: the area between an arc of chord c and bulge b and its chord.
Real refSegment(Real c, Real b)
{
    const Real b2 = b * b;
    Real g;
    if (b2 <= 0.09L) {
        Real power = b, sum = b / 3;
        for (int n = 2; n < 60; ++n) {
            power *= -b2;
            const Real m = 2.0L * n;
            const Real term = power / ((m + 1) * (m - 1) * (m - 3));
            sum -= term;
            if (fabs(term) <= 1e-25L * fabs(sum))
                break;
        }
        g = 8 * sum;
    } else {
        const Real q = 1 + b2;
        g = (q * q * atan(b) - b * (1 - b) * (1 + b)) / b2;
    }
    return c * c * g / 8;
}

Path polygonOf(std::initializer_list<Point> pts)
{
    Path p;
    for (const Point q : pts) {
        Vertex v;
        v.p = q;
        p.v.push_back(v);
    }
    p.closed = true;
    return p;
}

std::vector<ThinLoop> thinShapes(double W, double H, double x0, double y0, double slant, double bulge)
{
    std::vector<ThinLoop> out;
    const Real A = static_cast<Real>(W) * static_cast<Real>(H);
    {
        ThinLoop t;
        t.loop = polygonOf({pt(x0, y0), pt(x0 + W, y0), pt(x0 + W, y0 + H), pt(x0, y0 + H)});
        t.area = A;
        t.located = true;
        t.inside = pt(x0 + 0.5 * W, y0 + 0.5 * H);
        t.what = "rectangle";
        out.push_back(t);
    }
    {
        ThinLoop t;
        t.loop = polygonOf({pt(x0, y0), pt(x0 + W, y0), pt(x0, y0 + H)});
        t.area = A / 2;
        t.located = true;
        t.inside = pt(x0 + 0.25 * W, y0 + 0.25 * H);
        t.what = "triangle";
        out.push_back(t);
    }
    {
        ThinLoop t;
        t.loop = polygonOf({pt(x0, y0), pt(x0 + W, y0 + slant), pt(x0 + W, y0 + slant + H), pt(x0, y0 + H)});
        t.area = A;
        t.what = "slanted parallelogram";
        out.push_back(t);
    }
    {
        ThinLoop t;
        t.loop = polygonOf({pt(x0, y0), pt(x0 + W, y0), pt(x0 + W, y0 + H), pt(x0, y0 + H)});
        t.loop.v[2].bulge = bulge;
        const Real s = refSegment(W, bulge);
        t.area = A + s;
        t.arcSizes = s;
        t.polygon = false;
        t.what = "rectangle with an arc";
        out.push_back(t);
    }
    {
        ThinLoop t;
        t.loop = polygonOf({pt(x0, y0), pt(x0 + W, y0)});
        t.loop.v[0].bulge = bulge;
        t.loop.v[1].bulge = bulge;
        const Real s = refSegment(W, bulge);
        t.area = 2 * s;
        t.arcSizes = 2 * s;
        t.polygon = false;
        t.what = "lens";
        out.push_back(t);
    }
    return out;
}

// Every coordinate of p scaled by 2^k exactly (none loses a digit).
bool scalesExactly(const Path& p, int k)
{
    for (const Vertex& v : p.v)
        if (ldexp(ldexp(v.p.x, k), -k) != v.p.x || ldexp(ldexp(v.p.y, k), -k) != v.p.y)
            return false;
    return true;
}

void thinLoops(Rng& rng)
{
    long loops = 0, scales = 0, orientBad = 0, convexBad = 0, roundBad = 0, scaledBad = 0, areaScaleBad = 0,
         regionBad = 0, locateBad = 0, subnormal = 0, belowDoubles = 0;
    double worstArc = 0.0;
    int kLow = 0, kHigh = 0;
    for (int kw = -249; kw <= 249; kw += 7) {
        for (int step = 0;; ++step) {
            const int kh = kw - (step == 0 ? 0 : std::min(kw + 1049, step * step * 8 + step));
            const double W = ldexp(static_cast<double>(rng.range(1 << 25, (1 << 26) - 1)), kw - 25);
            const double H = ldexp(static_cast<double>(rng.range(1 << 25, (1 << 26) - 1)), kh - 25);
            const bool far = (step & 1) != 0;
            // Offsets as multiples of the quanta 2^(kw - 25) and 2^(kh - 25), below 2^49 of them;
            // the coordinates must stay within 2^250.
            const int sx = std::min(24, 248 - kw), sy = std::min(24, 248 - kh);
            const double x0 = far ? ldexp(ldexp(rng.uniform(-1, 1), sx + 25), kw - 25) : 0.0;
            const double y0 = far ? ldexp(ldexp(rng.uniform(-1, 1), sy + 25), kh - 25) : 0.0;
            const double qx = ldexp(1.0, kw - 25), qy = ldexp(1.0, kh - 25);
            const double x0q = round(x0 / qx) * qx, y0q = round(y0 / qy) * qy;
            const double slant = round(ldexp(rng.uniform(-1, 1), rng.range(0, 49))) * qy;
            const int bulgeExp = rng.range(-1074, -1);
            const double bulge = step % 3 == 0 ? 0.5 : ldexp(1.0, bulgeExp);
            for (ThinLoop& t : thinShapes(W, H, x0q, y0q, slant, bulge)) {
                if (!inDomain(t.loop))
                    continue;
                // The point inside must be the point meant: H / 4 is a double from kh = -1047.
                t.located = t.located && kh >= -1047;
                ++loops;
                const Path rev = reversed(t.loop);
                // The scales: inside the domain and exact.
                int kmin = 0, kmax = 0;
                while (kmin > -1200 && inDomain(scalePow2(t.loop, kmin - 1)) && scalesExactly(t.loop, kmin - 1))
                    --kmin;
                while (kmax < 1200 && inDomain(scalePow2(t.loop, kmax + 1)) && scalesExactly(t.loop, kmax + 1))
                    ++kmax;
                kLow = std::min(kLow, kmin);
                kHigh = std::max(kHigh, kmax);
                std::vector<int> ks{kmin, kmin + 1, 0, kmax - 1, kmax};
                for (int k = (kmin / 64) * 64; k < kmax; k += 64)
                    if (k > kmin)
                        ks.push_back(k);
                std::sort(ks.begin(), ks.end());
                ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
                int e0 = 0;
                const double m0 = detail::pathAreaScaled(t.loop, e0);
                const double a0 = area(t.loop);
                const Region r0 = assembled(Paths{rev}, {-1});
                for (const int k : ks) {
                    if (k < kmin || k > kmax)
                        continue;
                    ++scales;
                    const Path p = scalePow2(t.loop, k), q = scalePow2(rev, k);
                    const Real A = ldexp(t.area, 2 * k), S = ldexp(t.arcSizes, 2 * k);
                    // D8.1
                    if (detail::pathOrientation(p) != 1 || detail::pathOrientation(q) != -1 || !isCounterClockwise(p)
                        || isCounterClockwise(q) || detail::pathOrientation(orientedCounterClockwise(q)) != 1
                        || detail::pathOrientation(orientedCounterClockwise(p)) != 1) {
                        if (++orientBad <= 5)
                            std::printf("D8.1 %s W %a H %a at 2^%d: orientation wrong\n", t.what, W, H, k);
                    }
                    if (!isConvex(p) || !isConvex(q)) {
                        if (++convexBad <= 5)
                            std::printf("D8.1 %s W %a H %a at 2^%d: not convex\n", t.what, W, H, k);
                    }
                    // D8.2
                    const double got = area(p);
                    if (fabs(A) < 0x1p-1022L)
                        ++subnormal;
                    if (fabs(A) < ldexp(Real(1), -1075))
                        ++belowDoubles;
                    if (t.polygon) {
                        if (got != static_cast<double>(A) || area(q) != -got) {
                            if (++roundBad <= 5)
                                std::printf("D8.2 %s W %a H %a at 2^%d: area %a, want %a\n", t.what, W, H, k, got,
                                            static_cast<double>(A));
                        }
                    } else {
                        const Real allowed = 1e-13L * (fabs(A) + S) + ldexp(Real(1), -1075);
                        const double used = static_cast<double>(fabs(static_cast<Real>(got) - A) / allowed);
                        worstArc = std::max(worstArc, isnan(used) ? kInf : used);
                    }
                    // D8.3
                    int e = 0;
                    const double m = detail::pathAreaScaled(p, e);
                    if (m != m0 || e != e0 + 2 * k)
                        ++scaledBad;
                    if (fabs(got) >= 0x1p-1022 && fabs(a0) >= 0x1p-1022 && got != ldexp(a0, 2 * k))
                        ++areaScaleBad;
                    // D8.4
                    const Region r = k == 0 ? r0 : transformed(r0, Transform::scale(ldexp(1.0, k)));
                    if (r.size() != 1 || r.status() != Status::Ok || detail::pathOrientation(r[0].path) != 1
                        || r[0].isHole()) {
                        if (++regionBad <= 5)
                            std::printf("D8.4 %s W %a H %a at 2^%d: region not one counter-clockwise outer loop\n",
                                        t.what, W, H, k);
                    } else if (t.located && scalesExactly(polygonOf({t.inside}), k)) {
                        const Point in = pt(ldexp(t.inside.x, k), ldexp(t.inside.y, k));
                        if (locate(r, in, 0.0) != Location::Inside || windingNumber(Paths{p}, in) != 1
                            || windingNumber(Paths{q}, in) != -1) {
                            if (++locateBad <= 5)
                                std::printf("D8.4 %s W %a H %a at 2^%d: not Inside\n", t.what, W, H, k);
                        }
                    }
                }
            }
            if (kh <= -1049)
                break;
        }
    }
    std::printf("D8: %ld thin loops, %ld loop-scales from 2^%d to 2^%d (%ld areas subnormal, %ld below half of "
                "2^-1074); arcs: worst %.3g of the allowance\n",
                loops, scales, kLow, kHigh, subnormal, belowDoubles, worstArc);
    CHECK(loops > 1000 && subnormal > 1000 && belowDoubles > 1000 && kLow <= -490 && kHigh >= 490);
    GUARANTEE("D8.1 orientation of a thin loop wrong at some scale", static_cast<double>(orientBad), 0.0);
    GUARANTEE("D8.1 thin convex loops not convex at some scale", static_cast<double>(convexBad), 0.0);
    GUARANTEE("D8.2 G11 area of a thin loop of segments not the exact area rounded once",
              static_cast<double>(roundBad), 0.0);
    GUARANTEE("D8.2 G11 area of a thin loop with arcs [1e-13 (|A| + arc terms) + 2^-1075]", worstArc, 1.0);
    GUARANTEE("D8.3 G14 pathAreaScaled of a thin loop not the same significand at every scale",
              static_cast<double>(scaledBad), 0.0);
    GUARANTEE("D8.3 G14 normal area of a thin loop not scaled by 4^k", static_cast<double>(areaScaleBad), 0.0);
    GUARANTEE("D8.4 region of a thin loop not one counter-clockwise outer loop", static_cast<double>(regionBad), 0.0);
    GUARANTEE("D8.4 point inside a thin loop not Inside", static_cast<double>(locateBad), 0.0);

    // The cases of the report, as they were given.
    const double tri = area(polygonOf({pt(1, 0), pt(0, 0x1p-1074), pt(0, 0)}));
    CHECK_MSG(tri == 0.0 && detail::pathOrientation(polygonOf({pt(1, 0), pt(0, 0x1p-1074), pt(0, 0)})) == 1,
              "D8 the triangle (1, 0), (0, 2^-1074), (0, 0): area 2^-1075 rounds to 0 (a tie, to even), "
              "orientation +1");
    // Its clockwise copy: the area -2^-1075 rounds to +0, the 0 of no area, not -0.
    const Path cwTri = polygonOf({pt(0, 0), pt(0, 0x1p-1074), pt(1, 0)});
    CHECK_MSG(area(cwTri) == 0.0 && !signbit(area(cwTri)) && !signbit(detail::pathArea(cwTri))
                  && detail::pathOrientation(cwTri) == -1,
              "D8 the clockwise triangle (0, 0), (0, 2^-1074), (1, 0): area +0, orientation -1");
    const Path thin = polygonOf({pt(0, 0), pt(1e-30, 0), pt(1e-30, 1e-300), pt(0, 1e-300)});
    CHECK(inDomain(thin) && isCounterClockwise(thin) && isConvex(thin) && !isCounterClockwise(reversed(thin))
          && isCounterClockwise(orientedCounterClockwise(reversed(thin))));
    const Region wide = assembled(Paths{polygonOf({pt(0, 0), pt(1, 0), pt(1, 1e-270), pt(0, 1e-270)})}, {-1});
    for (const int k : {-50, -100, -150}) {
        const Region s = transformed(wide, Transform::scale(ldexp(1.0, k)));
        CHECK_MSG(s.size() == 1 && detail::pathOrientation(s[0].path) == 1
                      && locate(s, pt(ldexp(0.5, k), ldexp(0.5e-270, k)), 0.0) == Location::Inside,
                  "D8 1 x 1e-270 region scaled by 2^" + std::to_string(k));
    }
}

// ---------------------------------------------------------------------------------------- D9

// Thin loops in every direction. D8 builds its loops on the axes, where
// the unit tangents are exact; turned to any direction they are rounded, and at the sharp
// corner of a thin loop the rounded sine of the turn can have the wrong sign. Every expected
// answer here is exact: the sign of a corner of a polygon is pathOrientation of the triangle
// of its three points (the sign of the exact cross product), and the number of turns of
// a polygon whose corners all turn left is the number of edges whose direction passes from
// the lower half-plane to the upper (the sign of a difference of two doubles is exact).
//
//   D9.1 a triangle with an exact area (pathOrientation not 0), rotated to any direction, of
//        thickness 2^0 to 2^-80 of its length and below, near the origin or far from it, at
//        scale 1 and at a random scale that keeps it in the domain and exact: isConvex true
//        for it and its reverse
//   D9.2 a polygon of 4 to 12 points on a thin rotated ellipse that is exactly convex (every
//        corner turns the way of the loop, exactly, and its edges turn once around): isConvex
//        true for it and its reverse
//   D9.3 a lens of two arcs of one bulge on a chord in any direction: convex for bulges from
//        2^-1074 to 1 (1: a circle), either way round; not convex for bulges of 2 and over (two
//        major arcs that cross); a rotated thin triangle with its long edge bulging inwards by
//        a sagitta from eps to a quarter of its thickness (it stays counter-clockwise): not convex
//   D9.4 locate with tol 0 of a point exactly inside a rotated thin triangle (the exact signs
//        of its three corners with the point): never Outside; where it says OnBoundary the
//        distance to the boundary is within the rounding that G10 allows, eps / 16; the winding
//        number is 1
int sideOf(Point a, Point b, Point c)
{
    return detail::pathOrientation(polygonOf({a, b, c}));
}

// The exact answer for a closed polygon: every corner turns the way of the loop and the edges
// turn once around.
bool exactlyConvex(const Path& p)
{
    const std::size_t n = p.v.size();
    if (n < 3)
        return false;
    const int s = detail::pathOrientation(p);
    if (s == 0)
        return false;
    for (std::size_t i = 0; i < n; ++i)
        if (sideOf(p.v[(i + n - 1) % n].p, p.v[i].p, p.v[(i + 1) % n].p) != s)
            return false;
    long turns = 0;
    auto upper = [&](std::size_t i) {
        const Point a = p.v[i].p, b = p.v[(i + 1) % n].p;
        const double dy = b.y - a.y, dx = b.x - a.x;
        return dy > 0.0 || (dy == 0.0 && dx > 0.0);
    };
    for (std::size_t i = 0; i < n; ++i)
        if (upper(i) != upper((i + 1) % n) && upper((i + 1) % n) == (s > 0))
            ++turns;
    return turns == 1;
}

// A random scale 2^k that keeps p in the domain and exact, or 0.
int randomScale(Rng& rng, const Path& p)
{
    const int k = rng.range(-600, 600);
    return inDomain(scalePow2(p, k)) && scalesExactly(p, k) ? k : 0;
}

void thinRotated(Rng& rng)
{
    const double twoPi = 6.283185307179586;
    long triangles = 0, triBad = 0, polygons = 0, polyBad = 0, lenses = 0, lensBad = 0, crossing = 0,
         crossBad = 0, dented = 0, dentBad = 0, located = 0, onBoundary = 0, outsideBad = 0, windBad = 0;
    double worstBoundary = 0.0;
    long thinTried[9] = {0};
    // A thin triangle in direction t: from a, length L along t, its third point a fraction f
    // along and h to the left.
    auto triangle = [&](double& L, Point& a, double& h) {
        L = ldexp(rng.uniform(0.5, 1.0), rng.range(-200, 200));
        const int thin = rng.coin(0.8) ? rng.range(0, 80) : rng.range(80, 700);
        h = ldexp(L, -thin) * rng.uniform(0.5, 1.0);
        const double t = rng.uniform(0.0, twoPi), c = cos(t), s = sin(t);
        a = rng.coin() ? pt(0.0, 0.0) : pt(rng.uniform(-1, 1) * L, rng.uniform(-1, 1) * L);
        const double f = rng.uniform(0.05, 0.95);
        ++thinTried[std::min(8, thin / 10)];
        return polygonOf({a, pt(a.x + L * c, a.y + L * s), pt(a.x + f * L * c - h * s, a.y + f * L * s + h * c)});
    };

    // D9.1
    for (int i = 0; i < 200000; ++i) {
        double L = 0, h = 0;
        Point a;
        const Path p = triangle(L, a, h);
        if (!inDomain(p) || detail::pathOrientation(p) == 0)
            continue;
        const int k = randomScale(rng, p);
        for (const Path& q : {p, scalePow2(p, k)}) {
            ++triangles;
            if (!isConvex(q) || !isConvex(reversed(q))) {
                if (++triBad <= 5)
                    std::printf("D9.1 not convex: (%a, %a) (%a, %a) (%a, %a)\n", q.v[0].p.x, q.v[0].p.y, q.v[1].p.x,
                                q.v[1].p.y, q.v[2].p.x, q.v[2].p.y);
            }
        }
    }
    // The case of the report, as it was given.
    const Path given = polygonOf({pt(0x1.3ecaf773b34eap+8, -0x1.07e143841e885p+7),
                                  pt(-0x1.5f35a1bab520ep+9, 0x1.bf3cf88191e4ap+8),
                                  pt(-0x1.72ca5d4ad207p+9, 0x1.d572e467b8fccp+8)});
    CHECK_MSG(inDomain(given) && detail::pathOrientation(given) == 1 && isConvex(given) && isConvex(reversed(given))
                  && isCounterClockwise(given),
              "D9.1 the triangle of the report (sharp corner: sine -2^-54, cosine -1) is convex");

    // D9.2
    for (int i = 0; i < 40000; ++i) {
        const double L = ldexp(rng.uniform(0.5, 1.0), rng.range(-200, 200));
        const double h = ldexp(L, -rng.range(0, 60));
        const double t = rng.uniform(0.0, twoPi), c = cos(t), s = sin(t);
        const Point o = rng.coin() ? pt(0.0, 0.0) : pt(rng.uniform(-4, 4) * L, rng.uniform(-4, 4) * L);
        const int n = rng.range(4, 12);
        Path p;
        p.closed = true;
        for (int j = 0; j < n; ++j) {
            const double phi = twoPi * (j + rng.uniform(0.1, 0.9)) / n;
            const double u = L * cos(phi), w = h * sin(phi);
            Vertex v;
            v.p = pt(o.x + u * c - w * s, o.y + u * s + w * c);
            p.v.push_back(v);
        }
        if (!inDomain(p) || !exactlyConvex(p))
            continue;
        const int k = randomScale(rng, p);
        for (const Path& q : {p, scalePow2(p, k)}) {
            ++polygons;
            if (!isConvex(q) || !isConvex(reversed(q))) {
                if (++polyBad <= 5)
                    std::printf("D9.2 not convex: %zu points, first (%a, %a)\n", q.v.size(), q.v[0].p.x, q.v[0].p.y);
            }
        }
    }

    // D9.3
    for (int i = 0; i < 40000; ++i) {
        const double L = ldexp(rng.uniform(0.5, 1.0), rng.range(-200, 200));
        const double t = rng.uniform(0.0, twoPi);
        const Point a = rng.coin() ? pt(0.0, 0.0) : pt(rng.uniform(-1, 1) * L, rng.uniform(-1, 1) * L);
        const Point b = pt(a.x + L * cos(t), a.y + L * sin(t));
        const int kind = rng.range(0, 3);
        const bool cross = i % 4 == 3;
        double bulge = 0.0;
        if (cross)
            bulge = kind == 0 ? 2.0 : kind == 1 ? rng.uniform(2.0, 1e6) : ldexp(1.0, rng.range(1, 200));
        else
            bulge = kind == 0 ? 1.0 : kind == 1 ? rng.uniform(1e-3, 1.0) : ldexp(1.0, -rng.range(1, 1074));
        Path p = polygonOf({a, b});
        p.v[0].bulge = bulge;
        p.v[1].bulge = bulge;
        if (!inDomain(p) || detail::pathOrientation(p) == 0)
            continue;
        const int k = randomScale(rng, p);
        for (const Path& q : {p, scalePow2(p, k)}) {
            const bool convex = isConvex(q) && isConvex(reversed(q));
            const bool notConvex = !isConvex(q) && !isConvex(reversed(q));
            if (cross) {
                ++crossing;
                if (!notConvex && ++crossBad <= 5)
                    std::printf("D9.3 crossing lens convex: chord %a bulge %a\n", L, bulge);
            } else {
                ++lenses;
                if (!convex && ++lensBad <= 5)
                    std::printf("D9.3 lens not convex: chord %a bulge %a\n", L, bulge);
            }
        }
    }
    for (int i = 0; i < 40000; ++i) {
        double L = 0, h = 0;
        Point a;
        Path p = triangle(L, a, h);
        if (!inDomain(p) || detail::pathOrientation(p) != 1)
            continue;
        // A sagitta from eps to a quarter of the thickness: the triangle keeps most of its area
        // (it stays counter-clockwise) and its long edge is a dent of eps or more. A deeper arc
        // would make the loop a clockwise cap with a reflex corner of about h at the third point.
        const double eps = tolerance(detail::pathBounds(p));
        if (!(0.25 * h > 2.0 * eps))
            continue;
        const double sag = std::exp(rng.uniform(std::log(1.5 * eps), std::log(0.25 * h)));
        const double bulge = -2.0 * sag / L;
        p.v[0].bulge = bulge;                          // the long edge, bulging inwards
        if (!inDomain(p) || detail::pathOrientation(p) != 1
            || detail::arcSagitta(p.v[0].p, p.v[1].p, bulge) < tolerance(detail::pathBounds(p)))
            continue;
        ++dented;
        if ((isConvex(p) || isConvex(reversed(p))) && ++dentBad <= 5)
            std::printf("D9.3 dented triangle convex: L %a bulge %a\n", L, bulge);
    }

    // D9.4
    for (int i = 0; i < 20000; ++i) {
        double L = 0, h = 0;
        Point a;
        const Path p = triangle(L, a, h);
        if (!inDomain(p) || detail::pathOrientation(p) != 1)
            continue;
        const Point& A = p.v[0].p;
        const Point& B = p.v[1].p;
        const Point& C = p.v[2].p;
        const double w = rng.uniform(0.2, 0.6), u = rng.uniform(0.1, 0.9 - w);
        const Point in = pt(A.x + u * (B.x - A.x) + w * (C.x - A.x), A.y + u * (B.y - A.y) + w * (C.y - A.y));
        if (sideOf(A, B, in) != 1 || sideOf(B, C, in) != 1 || sideOf(C, A, in) != 1)
            continue;
        const Region r = assembled(Paths{p}, {-1});
        ++located;
        const Location at = locate(r, in, 0.0);
        if (at == Location::Outside && ++outsideBad <= 5)
            std::printf("D9.4 inside a thin triangle, Outside: (%a, %a)\n", in.x, in.y);
        if (at == Location::OnBoundary) {
            ++onBoundary;
            // The distance to the boundary, from above and independent of the library: to the
            // nearest of the three lines, in long double (64 bits; the cross product errs by
            // a few units of 2^-64 of |e| |p - a|, so 2^-60 |p - a| is added). The point is
            // inside, so its foot on the nearest line is on the boundary.
            Real best = std::numeric_limits<Real>::infinity();
            const Point v[3] = {A, B, C};
            for (int j = 0; j < 3; ++j) {
                const Point& e0 = v[j];
                const Point& e1 = v[(j + 1) % 3];
                const Real ex = static_cast<Real>(e1.x) - e0.x, ey = static_cast<Real>(e1.y) - e0.y;
                const Real px = static_cast<Real>(in.x) - e0.x, py = static_cast<Real>(in.y) - e0.y;
                const Real len = sqrt(ex * ex + ey * ey), reach = sqrt(px * px + py * py);
                best = std::min(best, fabs(ex * py - ey * px) / len + ldexp(reach, -60));
            }
            worstBoundary = std::max(worstBoundary,
                                     static_cast<double>(best / (tolerance(detail::pathBounds(p)) / 16)));
        }
        if (windingNumber(Paths{p}, in) != 1)
            ++windBad;
    }

    std::printf("D9: %ld triangles (thickness 2^-0.. %ld, 2^-10.. %ld, 2^-20.. %ld, 2^-30.. %ld, 2^-40.. %ld, "
                "2^-50.. %ld, 2^-60.. %ld, 2^-70.. %ld, 2^-80 and below %ld), %ld convex polygons, %ld lenses, "
                "%ld crossing lenses, %ld dented triangles; locate tol 0: %ld points inside, %ld OnBoundary, "
                "worst distance %.3g of eps / 16\n",
                triangles, thinTried[0], thinTried[1], thinTried[2], thinTried[3], thinTried[4], thinTried[5],
                thinTried[6], thinTried[7], thinTried[8], polygons, lenses, crossing, dented, located, onBoundary,
                worstBoundary);
    CHECK(triangles > 100000 && polygons > 1000 && lenses > 10000 && crossing > 5000 && dented > 3000
          && located > 5000);
    GUARANTEE("D9.1 rotated thin triangles with an area not convex", static_cast<double>(triBad), 0.0);
    GUARANTEE("D9.2 rotated thin polygons exactly convex, not convex", static_cast<double>(polyBad), 0.0);
    GUARANTEE("D9.3 lenses of bulge 2^-1074 to 1 on rotated chords not convex", static_cast<double>(lensBad), 0.0);
    GUARANTEE("D9.3 lenses of bulge 2 and over (crossing arcs) convex", static_cast<double>(crossBad), 0.0);
    GUARANTEE("D9.3 thin triangles with an edge bulging inwards by eps or more convex",
              static_cast<double>(dentBad), 0.0);
    GUARANTEE("D9.4 locate tol 0 Outside for a point exactly inside a thin triangle",
              static_cast<double>(outsideBad), 0.0);
    GUARANTEE("D9.4 locate tol 0 OnBoundary inside: distance [eps / 16]", worstBoundary, 1.0);
    GUARANTEE("D9.4 winding number not 1 inside a thin triangle", static_cast<double>(windBad), 0.0);
}

// D9.5: loops far from convex whose reflex corners are hidden from a test
// of one corner at a time, over the domain, are not convex; convex loops with their corners
// cut by sides under eps and with outward arcs on their edges are.
//
//   D9.5 a polygon of 5 to 12 points on a rotated ellipse (thickness 2^0 to 2^-10) that is
//        exactly convex, one vertex moved towards the middle so that it lies 4 eps or more
//        inside the hull of the others and then cut by a side of 2^-40 to 2^-80 of the size:
//        not convex either way round; the figure-8 of t_measure M1.4 with its fold (of a
//        hundredth to a fifth of its size, read the loop's way) at either reflex corner and the
//        other corner cut, turned, moved and scaled over the domain: not convex either way
//        round; the exactly convex polygon with every corner cut by a side of 2^-40 to 2^-80
//        of the size, or with every edge an outward arc that turns its ends by at most a
//        quarter of the smallest corner: convex either way round
Path loopOf(const std::vector<Point>& pts)
{
    Path p;
    p.closed = true;
    for (const Point& q : pts) {
        Vertex v;
        v.p = q;
        p.v.push_back(v);
    }
    return p;
}

Point towardOf(Point a, Point b, double h)
{
    const double l = hypot(b.x - a.x, b.y - a.y);
    return pt(a.x + h * (b.x - a.x) / l, a.y + h * (b.y - a.y) / l);
}

Real segDistance(Point p, Point a, Point b)
{
    const Real ax = a.x, ay = a.y, dx = static_cast<Real>(b.x) - ax, dy = static_cast<Real>(b.y) - ay;
    const Real px = static_cast<Real>(p.x) - ax, py = static_cast<Real>(p.y) - ay;
    const Real dd = dx * dx + dy * dy;
    Real t = dd > 0 ? (px * dx + py * dy) / dd : 0;
    t = t < 0 ? 0 : t > 1 ? 1 : t;
    return sqrt((px - t * dx) * (px - t * dx) + (py - t * dy) * (py - t * dy));
}

void hiddenReflex(Rng& rng)
{
    const double twoPi = 6.283185307179586;
    long dents = 0, dentBad = 0, eights = 0, eightBad = 0, cut = 0, cutBad = 0, arcs = 0, arcBad = 0;
    for (int i = 0; i < 20000; ++i) {
        const double L = ldexp(rng.uniform(0.5, 1.0), rng.range(-200, 200));
        const double h = ldexp(L, -rng.range(0, 10));
        const double t = rng.uniform(0.0, twoPi), c = cos(t), s = sin(t);
        const Point o = rng.coin() ? pt(0.0, 0.0) : pt(rng.uniform(-4, 4) * L, rng.uniform(-4, 4) * L);
        const int n = rng.range(5, 12);
        std::vector<Point> ring;
        for (int j = 0; j < n; ++j) {
            const double phi = twoPi * (j + rng.uniform(0.1, 0.9)) / n;
            const double u = L * cos(phi), w = h * sin(phi);
            ring.push_back(pt(o.x + u * c - w * s, o.y + u * s + w * c));
        }
        const Path convex = loopOf(ring);
        if (!inDomain(convex) || !exactlyConvex(convex))
            continue;
        const double eps = tolerance(detail::pathBounds(convex));
        const double chamfer = ldexp(L, -rng.range(40, 80));
        // A dent, its corner cut.
        {
            const std::size_t j = static_cast<std::size_t>(rng.range(0, n - 1));
            const std::size_t jp = (j + ring.size() - 1) % ring.size(), jn = (j + 1) % ring.size();
            const double g = rng.uniform(0.05, 0.9);
            const Point d = pt(ring[j].x + g * (o.x - ring[j].x), ring[j].y + g * (o.y - ring[j].y));
            Real depth = std::numeric_limits<Real>::infinity();
            for (std::size_t k = 0; k < ring.size(); ++k)
                if (k != j && (k + 1) % ring.size() != j)
                    depth = std::min(depth, segDistance(d, ring[k], ring[(k + 1) % ring.size()]));
            depth = std::min(depth, segDistance(d, ring[jp], ring[jn]));
            // A dent: d on the inner side of the chord of its neighbours, 4 eps or more inside.
            if (sideOf(ring[jp], d, ring[jn]) == -detail::pathOrientation(convex) && depth >= 4.0L * eps) {
                std::vector<Point> pts;
                for (std::size_t k = 0; k < ring.size(); ++k) {
                    if (k != j) {
                        pts.push_back(ring[k]);
                        continue;
                    }
                    pts.push_back(towardOf(d, ring[jp], chamfer));
                    pts.push_back(towardOf(d, ring[jn], chamfer));
                }
                const Path p = loopOf(pts);
                if (inDomain(p) && detail::pathOrientation(p) != 0) {
                    ++dents;
                    if ((isConvex(p) || isConvex(reversed(p))) && ++dentBad <= 5)
                        std::printf("D9.5 dent hidden by a cut corner convex: L %a, depth %.3g eps\n", L,
                                    static_cast<double>(depth / eps));
                }
            }
        }
        // Every corner cut: convex.
        {
            std::vector<Point> pts;
            for (std::size_t k = 0; k < ring.size(); ++k) {
                const Point& prev = ring[(k + ring.size() - 1) % ring.size()];
                const Point& next = ring[(k + 1) % ring.size()];
                pts.push_back(towardOf(ring[k], prev, chamfer));
                pts.push_back(towardOf(ring[k], next, chamfer));
            }
            const Path p = loopOf(pts);
            if (inDomain(p) && detail::pathOrientation(p) != 0) {
                ++cut;
                if ((!isConvex(p) || !isConvex(reversed(p))) && ++cutBad <= 5)
                    std::printf("D9.5 convex polygon with its corners cut not convex: L %a\n", L);
            }
        }
        // Every edge an outward arc that turns its ends by at most a quarter of the smallest
        // corner (each end turns by 2 atan(bulge)).
        {
            double least = twoPi;
            for (std::size_t k = 0; k < ring.size(); ++k) {
                const Point& a = ring[(k + ring.size() - 1) % ring.size()];
                const Point& b = ring[k];
                const Point& e = ring[(k + 1) % ring.size()];
                least = std::min(least, fabs(atan2((b.x - a.x) * (e.y - b.y) - (b.y - a.y) * (e.x - b.x),
                                                             (b.x - a.x) * (e.x - b.x) + (b.y - a.y) * (e.y - b.y))));
            }
            Path p = convex;
            for (Vertex& v : p.v)
                v.bulge = rng.uniform(0.0, 1.0) * tan(least / 8.0);
            if (inDomain(p) && detail::pathOrientation(p) == 1) {
                ++arcs;
                if ((!isConvex(p) || !isConvex(reversed(p))) && ++arcBad <= 5)
                    std::printf("D9.5 convex polygon with outward arcs not convex: L %a\n", L);
            }
        }
    }
    // The figure-8 A(0, 0) B(4, 3) C(4, 0) D(0, 2) (clockwise, turning left at D and A): the
    // fold at D back along C -> D with A cut, or at A back along D -> A with D cut.
    for (int i = 0; i < 20000; ++i) {
        const double f = rng.uniform(0.01, 0.2), cutBy = ldexp(1.0, -rng.range(40, 50));
        const Point A = pt(0, 0), B = pt(4, 3), C = pt(4, 0), D = pt(0, 2);
        std::vector<Point> pts;
        if (rng.coin()) {
            const double ux = 4.0 / hypot(4.0, 2.0), uy = -2.0 / hypot(4.0, 2.0);
            const Point D2 = pt(D.x + f * (ux - 1e-12 * uy), D.y + f * (uy + 1e-12 * ux));
            pts = {towardOf(A, B, cutBy), B, C, D, D2, towardOf(A, D, cutBy)};
        } else {
            pts = {A, pt(1e-12 * f, f), B, C, towardOf(D, C, cutBy), towardOf(D, A, cutBy)};
        }
        const double t = rng.uniform(0.0, twoPi), c = cos(t), s = sin(t);
        const Point o = pt(rng.uniform(-20, 20), rng.uniform(-20, 20));
        for (Point& p : pts)
            p = pt(o.x + p.x * c - p.y * s, o.y + p.x * s + p.y * c);
        const Path p = scalePow2(loopOf(pts), rng.range(-240, 240));
        if (!inDomain(p))
            continue;
        ++eights;
        if ((isConvex(p) || isConvex(reversed(p))) && ++eightBad <= 5)
            std::printf("D9.5 figure-8 with a fold convex: f %a\n", f);
    }
    std::printf("D9.5: %ld dents hidden by a cut corner, %ld figure-8s with a fold; %ld convex polygons with their "
                "corners cut, %ld with outward arcs\n",
                dents, eights, cut, arcs);
    CHECK(dents > 5000 && eights > 10000 && cut > 10000 && arcs > 10000);
    GUARANTEE("D9.5 dents of 4 eps and more hidden by a cut corner, convex", static_cast<double>(dentBad), 0.0);
    GUARANTEE("D9.5 figure-8s with a fold read the loop's way, convex", static_cast<double>(eightBad), 0.0);
    GUARANTEE("D9.5 exactly convex polygons with their corners cut, not convex", static_cast<double>(cutBad), 0.0);
    GUARANTEE("D9.5 exactly convex polygons with outward arcs, not convex", static_cast<double>(arcBad), 0.0);
}

// D8.5: Region::area where an outer loop and its hole nearly cancel.
// The area of a region is the exact sum of the terms of all its loops rounded once, so for
// loops of segments it is the correct rounding of the exact area of the region (G11 of
// options.h with S = 0), bit for bit. The loops are a rectangle with integer corners below
// 2^31 and a hole inset by 1 to 2^20 units on each side, scaled by 2^-e over the domain: the
// exact area is an integer below 2^63 times 4^-e, exact in long double (64-bit significand,
// 15-bit exponent), whose conversion to double is the correct rounding. Also the case of the
// report: [0, 1]^2 with the hole [d, 1 - d]^2 for d = 2^-10 to 2^-53.
void regionAreaCancel(Rng& rng)
{
    long regions = 0, wrong = 0;
    double worst = 0.0;
    auto check = [&](const Region& r, Real exact) {
        ++regions;
        const double want = static_cast<double>(exact);
        const double got = r.area();
        if (got != want) {
            if (++wrong <= 5)
                std::printf("D8.5 Region::area %a, the exact area rounded %a\n", got, want);
            worst = std::max(worst, static_cast<double>(fabs((static_cast<Real>(got) - exact) / exact)));
        }
    };
    for (int k = 10; k <= 53; ++k) {                    // 1 - d is a double
        const double d = ldexp(1.0, -k);
        const Path outer = polygonOf({pt(0, 0), pt(1, 0), pt(1, 1), pt(0, 1)});
        const Path hole = polygonOf({pt(d, d), pt(d, 1 - d), pt(1 - d, 1 - d), pt(1 - d, d)});
        const Region r = assembled(Paths{outer, hole}, {-1, 0});
        CHECK(r.size() == 2);
        check(r, 4.0L * d - 4.0L * static_cast<Real>(d) * d);
    }
    for (int i = 0; i < 20000; ++i) {
        const long long x0 = rng.range(-(1 << 30), (1 << 30) - (1 << 22)), y0 = rng.range(-(1 << 30), (1 << 30) - (1 << 22));
        const long long w = rng.range(1 << 21, 1 << 30), h = rng.range(1 << 21, 1 << 30);
        const long long l = rng.range(1, 1 << rng.range(0, 20)), rr = rng.range(1, 1 << rng.range(0, 20));
        const long long b = rng.range(1, 1 << rng.range(0, 20)), t = rng.range(1, 1 << rng.range(0, 20));
        const int e = rng.range(-215, 270);
        auto at = [e](long long x, long long y) {
            return pt(ldexp(static_cast<double>(x), -e), ldexp(static_cast<double>(y), -e));
        };
        const Path outer = polygonOf({at(x0, y0), at(x0 + w, y0), at(x0 + w, y0 + h), at(x0, y0 + h)});
        const Path hole = polygonOf({at(x0 + l, y0 + b), at(x0 + l, y0 + h - t), at(x0 + w - rr, y0 + h - t),
                                     at(x0 + w - rr, y0 + b)});
        if (!inDomain(outer))
            continue;
        const long long net = w * h - (w - l - rr) * (h - b - t);       // below 2^62
        const Region r = assembled(Paths{outer, hole}, {-1, 0});
        CHECK(r.size() == 2);
        check(r, ldexp(static_cast<Real>(net), -2 * e));
    }
    std::printf("D8.5: %ld regions of a rectangle and a hole that nearly cancel, %ld areas not the exact one rounded; "
                "worst relative error %.3g\n",
                regions, wrong, worst);
    CHECK(regions > 15000);
    GUARANTEE("D8.5 Region::area not the exact area of the region rounded once", static_cast<double>(wrong), 0.0);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 20261130, 12);
    Rng rng(args.seed);
    decisions();
    entryPoints();
    scalarArguments();
    subnormalChords();
    measuredScalars();
    scaledCorpora(rng, args.count);
    farEdge(rng, args.count);
    thinLoops(rng);
    thinRotated(rng);
    hiddenReflex(rng);
    regionAreaCancel(rng);
    return finish();
}
