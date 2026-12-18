// CamClip v1. SPDX-License-Identifier: MIT
//
// Checks shared by the tests of the open offsets (t_openoffset, p_openoffset, d_open).
// The distances are those of tests/support/oracle.cpp (long double, from the definitions, no
// library code); the reference band is built with the booleans.
//
//   distanceSource   the paths as SourceDistance takes them: a one-point path becomes a segment
//                    of no length (the oracle measures it as the point).
//   openReference    the exact band at distance d: per segment the set of points
//                    within d of it apart from its ends (a rectangle across a line, the annular
//                    sector between r - d and r + d over an arc, a pie sector when d >= r), and a
//                    disc of radius d about every vertex and every point, united by makeRegion.
//                    Every point within d of a segment is within d of an end or has its foot
//                    inside the segment, where it lies in that segment's piece, so the union is
//                    the set of points within d of the paths (the Minkowski sum with the disc).
//   sideReference    the elementary offset on one side of an open path, from the definitions: the
//                    offset of every segment at d on that side, and the arc about every interior
//                    vertex where the path turns away from that side, as open paths (each with
//                    the index of its segment or vertex), sampled for the checks of offsetSide.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../unit/offset_oracle.h"
#include "camclip/boolean.h"
#include "camclip/openoffset.h"
#include "oracle.h"

namespace openoffsetcheck {

using namespace camclip;
using namespace camclip::test;
using offsetcheck::mkpt;

inline Paths distanceSource(const Paths& paths)
{
    Paths out;
    for (const Path& p : paths) {
        if (p.v.empty())
            continue;
        if (p.v.size() == 1) {
            Path q;
            q.closed = false;
            q.v.push_back(p.v[0]);
            q.v.push_back(p.v[0]);
            q.v[0].bulge = 0.0;
            out.push_back(q);
            continue;
        }
        out.push_back(p);
    }
    return out;
}

// A circle of radius r about c as one loop of two half arcs, counter-clockwise.
inline Path refCircle(Point c, double r)
{
    Path p;
    p.closed = true;
    camclip::Vertex a, b;
    a.p = mkpt(c.x - r, c.y);
    a.bulge = 1.0;
    b.p = mkpt(c.x + r, c.y);
    b.bulge = 1.0;
    p.v.push_back(a);
    p.v.push_back(b);
    return p;
}

inline Paths openPrimitives(const Paths& paths, double d)
{
    using L = long double;
    Paths out;
    for (const Path& P : paths) {
        for (const camclip::Vertex& v : P.v)
            out.push_back(refCircle(v.p, d));
        const std::size_t n = refSegmentCount(P);
        for (std::size_t i = 0; i < n; ++i) {
            const Point a = P.v[i].p, b = P.v[(i + 1) % P.v.size()].p;
            if (a.x == b.x && a.y == b.y)
                continue;
            L cx, cy, r, a0, sw;
            if (!refArc(P, i, cx, cy, r, a0, sw)) {
                const L dx = static_cast<L>(b.x) - a.x, dy = static_cast<L>(b.y) - a.y;
                const L l = std::sqrt(dx * dx + dy * dy);
                const L nx = -dy / l * d, ny = dx / l * d;
                out.push_back(offsetcheck::loopOf(
                    {mkpt(static_cast<double>(a.x + nx), static_cast<double>(a.y + ny)),
                     mkpt(static_cast<double>(a.x - nx), static_cast<double>(a.y - ny)),
                     mkpt(static_cast<double>(b.x - nx), static_cast<double>(b.y - ny)),
                     mkpt(static_cast<double>(b.x + nx), static_cast<double>(b.y + ny))},
                    {0, 0, 0, 0}));
                continue;
            }
            const double bu = P.v[i].bulge;
            const L ro = r + d;
            const Point ao = mkpt(static_cast<double>(cx + ro * std::cos(a0)), static_cast<double>(cy + ro * std::sin(a0)));
            const Point bo = mkpt(static_cast<double>(cx + ro * std::cos(a0 + sw)), static_cast<double>(cy + ro * std::sin(a0 + sw)));
            if (static_cast<L>(d) < r) {
                const L ri = r - d;
                const Point ai = mkpt(static_cast<double>(cx + ri * std::cos(a0)), static_cast<double>(cy + ri * std::sin(a0)));
                const Point bi = mkpt(static_cast<double>(cx + ri * std::cos(a0 + sw)), static_cast<double>(cy + ri * std::sin(a0 + sw)));
                out.push_back(offsetcheck::loopOf({ai, ao, bo, bi}, {0, bu, 0, -bu}));
            } else {
                const Point c = mkpt(static_cast<double>(cx), static_cast<double>(cy));
                out.push_back(offsetcheck::loopOf({c, ao, bo}, {0, bu, 0}));
            }
        }
    }
    return out;
}

inline Region openReference(const Paths& paths, double d, Report* rep = nullptr)
{
    Report r;
    const Region out = makeRegion(openPrimitives(paths, d), FillRule::NonZero, Options(), &r);
    if (rep)
        *rep = r;
    return out;
}

// ---- The arcs of a result (G2, G7).

// G2: both ends of every output arc at the same distance from the centre arcOf reports, in units
// of the bound 2 ulp of the radius + 4 ulp of the largest coordinate (as t_path). G7 as curve
// position: every output arc tagged Offset of a source arc lies on the exact offset circle (the
// source centre, radius r + d or |r - d|), and every arc tagged Join or Cap on the circle of
// radius d about its source vertex (an end of the tagged segment), at 11 points, in eps.
struct ArcStats {
    long   arcs = 0;
    double worstG2 = 0.0;      // in units of the G2 bound
    double worstG7 = 0.0;      // in eps
    long   g2Faults = 0, g7Faults = 0;
};

inline double ulpOf(double x)
{
    const double a = std::fabs(x);
    return std::nextafter(a, INFINITY) - a;
}

// Segment i of out, whose tag names segment tag.seg of src; d the distance of the raw curve.
inline void arcChecks(const Path& out, std::size_t i, const Path& src, double d, double eps, ArcStats& s)
{
    ArcInfo a;
    if (!arcOf(out, i, a))
        return;
    ++s.arcs;
    {
        const long double da = std::hypot(static_cast<long double>(a.start.x) - a.centre.x,
                                          static_cast<long double>(a.start.y) - a.centre.y);
        const long double db = std::hypot(static_cast<long double>(a.end.x) - a.centre.x,
                                          static_cast<long double>(a.end.y) - a.centre.y);
        const double coord = std::max({std::fabs(a.start.x), std::fabs(a.start.y), std::fabs(a.end.x),
                                       std::fabs(a.end.y), std::fabs(a.centre.x), std::fabs(a.centre.y)});
        const double bound = 2.0 * ulpOf(a.radius) + 4.0 * ulpOf(coord);
        const double g2 = static_cast<double>(std::fabs(da - db)) / bound;
        s.worstG2 = std::max(s.worstG2, g2);
        if (!(g2 <= 1.0))
            ++s.g2Faults;
    }
    const Tag& t = out.v[i].tag;
    const std::size_t n = refSegmentCount(src);
    if (src.v.empty() || t.seg < 0 || static_cast<std::size_t>(t.seg) >= std::max<std::size_t>(n, 1))
        return;
    const std::size_t j = static_cast<std::size_t>(t.seg);
    double worst = 0.0;
    if (t.kind == SegKind::Offset) {
        long double cx, cy, r, a0, sw;
        if (n == 0 || !refArc(src, j, cx, cy, r, a0, sw))
            return;
        for (int k = 0; k <= 10; ++k) {
            const Point p = refPointOn(out, i, k / 10.0);
            const long double q = std::hypot(static_cast<long double>(p.x) - cx, static_cast<long double>(p.y) - cy);
            const long double e = std::min(std::fabs(q - (r + d)), std::fabs(q - std::fabs(r - d)));
            worst = std::max(worst, static_cast<double>(e / eps));
        }
    } else if (t.kind == SegKind::Join || t.kind == SegKind::Cap) {
        // The vertex: either end of the tagged segment (the walk there and back of offsetOpen
        // passes each vertex both ways), the one the arc keeps d from.
        const Point v0 = src.v[j].p;
        const Point v1 = n == 0 ? v0 : src.v[(j + 1) % src.v.size()].p;
        double e0 = 0.0, e1 = 0.0;
        for (int k = 0; k <= 10; ++k) {
            const Point p = refPointOn(out, i, k / 10.0);
            e0 = std::max(e0, static_cast<double>(std::fabs(std::hypot(static_cast<long double>(p.x) - v0.x,
                                                                       static_cast<long double>(p.y) - v0.y) - d) / eps));
            e1 = std::max(e1, static_cast<double>(std::fabs(std::hypot(static_cast<long double>(p.x) - v1.x,
                                                                       static_cast<long double>(p.y) - v1.y) - d) / eps));
        }
        worst = std::min(e0, e1);
    } else {
        return;
    }
    s.worstG7 = std::max(s.worstG7, worst);
    if (!(worst <= 1.5))
        ++s.g7Faults;
}

// The tags of the lines of a result: arcChecks measures arcs only, so a line tagged
// Join or Cap (a join or cap arc written as its chord) or Offset was not measured against the set
// its tag names. Every output edge lies within 3/2 eps of its own piece (X10),
// and the piece of a line tagged with segment j is the exact offset of j at d, or the circle of
// radius d about an end of j. So, for every line of the result (9 points of it):
//   tagged Join or Cap: within 1.5 eps of the circle of radius d about an end of the tagged
//     segment (the end the line keeps d from, as arcChecks);
//   tagged Offset: its distance from the tagged segment within 1.5 eps of d.
// An arc of radius above the cap Rmax = eps 2^44 is replaced on entry by chords
// of sagitta at most eps / 2, all with the arc's tag; its offset is the offset of the chords and
// its joins are about the chords' vertices, points of the arc. For a line tagged with such
// an arc: its distance from the arc within 2 eps of d (1.5 eps from its piece, and the chords
// within eps / 2 of the arc), measured apart.
struct LineTagStats {
    long   lines = 0;
    double worst = 0.0;        // in eps, bound 1.5
    long   faults = 0;
    long   chordLines = 0;     // lines tagged with an arc above the radius cap
    double chordWorst = 0.0;   // in eps, bound 2
    long   chordFaults = 0;
};

// Segment i of out, whose tag names a segment of src.
inline void lineTagCheck(const Path& P, std::size_t i, const Path& src, double d, double eps, LineTagStats& s)
{
    if (P.v[i].bulge != 0.0 || src.v.empty())
        return;
    const Tag& t = P.v[i].tag;
    const std::size_t m = refSegmentCount(src);
    if (t.seg < 0 || static_cast<std::size_t>(t.seg) >= std::max<std::size_t>(m, 1))
        return;
    if (t.kind != SegKind::Join && t.kind != SegKind::Cap && t.kind != SegKind::Offset)
        return;
    const std::size_t j = static_cast<std::size_t>(t.seg);
    const bool chorded = m > 0 && offsetcheck::aboveRadiusCapRef(src, j, eps);
    Path one;   // segment j alone
    one.v.push_back(src.v[j]);
    if (m > 0) {
        camclip::Vertex end;
        end.p = src.v[(j + 1) % src.v.size()].p;
        one.v.push_back(end);
    }
    double worst = 0.0;
    if (!chorded && (t.kind == SegKind::Join || t.kind == SegKind::Cap || m == 0)) {
        const Point v0 = src.v[j].p;
        const Point v1 = m == 0 ? v0 : src.v[(j + 1) % src.v.size()].p;
        double e0 = 0.0, e1 = 0.0;
        for (int k = 0; k <= 8; ++k) {
            const Point p = refPointOn(P, i, k / 8.0);
            e0 = std::max(e0, static_cast<double>(std::fabs(std::hypot(static_cast<long double>(p.x) - v0.x,
                                                                       static_cast<long double>(p.y) - v0.y) - d) / eps));
            e1 = std::max(e1, static_cast<double>(std::fabs(std::hypot(static_cast<long double>(p.x) - v1.x,
                                                                       static_cast<long double>(p.y) - v1.y) - d) / eps));
        }
        worst = std::min(e0, e1);
    } else {
        for (int k = 0; k <= 8; ++k)
            worst = std::max(worst, static_cast<double>(std::fabs(refDistance(one, refPointOn(P, i, k / 8.0)) - d) / eps));
    }
    const double bound = chorded ? 2.0 : 1.5;
    if (chorded) {
        ++s.chordLines;
        s.chordWorst = std::max(s.chordWorst, worst);
    } else {
        ++s.lines;
        s.worst = std::max(s.worst, worst);
    }
    if (!(worst <= bound)) {
        ++(chorded ? s.chordFaults : s.faults);
        if (std::getenv("OPEN_TAG_DEBUG")) {
            const Point b = P.v[(i + 1) % P.v.size()].p;
            std::printf("  line %zu of %zu kind %d tag (%d,%d): (%.17g,%.17g)-(%.17g,%.17g), %.6g eps; source %zu vertices, %s, "
                        "segment %zu (%.17g,%.17g) bulge %.17g%s, d %.17g\n",
                        i, P.v.size(), static_cast<int>(t.kind), t.path, t.seg, P.v[i].p.x, P.v[i].p.y, b.x, b.y, worst, src.v.size(),
                        src.closed ? "closed" : "open", j, src.v[j].p.x, src.v[j].p.y, src.v[j].bulge, chorded ? " (chorded)" : "", d);
        }
    }
}

// Every line of an offsetOpen result; the tags name (path, seg) of srcs.
inline void lineTagChecks(const Region& out, const Paths& srcs, double d, double eps, LineTagStats& s)
{
    for (const Contour& c : out.contours()) {
        const std::size_t n = refSegmentCount(c.path);
        for (std::size_t i = 0; i < n; ++i) {
            const Tag& t = c.path.v[i].tag;
            if (t.path >= 0 && static_cast<std::size_t>(t.path) < srcs.size())
                lineTagCheck(c.path, i, srcs[static_cast<std::size_t>(t.path)], d, eps, s);
        }
    }
}

// G2 and G7 on every arc of an offsetOpen result; the tags name (path, seg) of srcs.
inline void arcChecks(const Region& out, const Paths& srcs, double d, double eps, ArcStats& s)
{
    const Path none;   // a tag that names no source path: G2 only
    for (const Contour& c : out.contours()) {
        const std::size_t n = refSegmentCount(c.path);
        for (std::size_t i = 0; i < n; ++i) {
            const Tag& t = c.path.v[i].tag;
            const bool known = t.path >= 0 && static_cast<std::size_t>(t.path) < srcs.size();
            arcChecks(c.path, i, known ? srcs[static_cast<std::size_t>(t.path)] : none, d, eps, s);
        }
    }
}

// ---- One side.

struct SideCurve {
    Path        path;      // open: a segment's offset (two vertices) or a join arc
    std::size_t index;     // the source segment (offset) or the segment that ends at the vertex (join)
    bool        join;
};

// The elementary offsets of the open path P at distance d on the left (side = +1) or the right
// (side = -1) of its direction.
inline std::vector<SideCurve> sideReference(const Path& P, double d, int side)
{
    using L = long double;
    const L pi = 3.141592653589793238462643383279502884L;
    std::vector<SideCurve> out;
    const std::size_t n = refSegmentCount(P);
    auto tangent = [&](std::size_t i, bool end, L& tx, L& ty) {
        const Point a = P.v[i].p, b = P.v[i + 1].p;
        L cx, cy, r, a0, sw;
        if (!refArc(P, i, cx, cy, r, a0, sw)) {
            const L dx = static_cast<L>(b.x) - a.x, dy = static_cast<L>(b.y) - a.y, l = std::sqrt(dx * dx + dy * dy);
            tx = dx / l;
            ty = dy / l;
            return;
        }
        const L ang = end ? a0 + sw : a0;
        const L s = sw > 0 ? 1 : -1;
        tx = -std::sin(ang) * s;
        ty = std::cos(ang) * s;
    };
    // The normal on the side: the left normal (-ty, tx) for side +1.
    auto normal = [&](L tx, L ty, L& nx, L& ny) {
        nx = side > 0 ? -ty : ty;
        ny = side > 0 ? tx : -tx;
    };
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = P.v[i].p, b = P.v[i + 1].p;
        if (a.x == b.x && a.y == b.y)
            continue;
        L cx, cy, r, a0, sw;
        SideCurve c;
        c.index = i;
        c.join = false;
        c.path.closed = false;
        if (!refArc(P, i, cx, cy, r, a0, sw)) {
            L tx, ty, nx, ny;
            tangent(i, false, tx, ty);
            normal(tx, ty, nx, ny);
            camclip::Vertex va, vb;
            va.p = mkpt(static_cast<double>(a.x + d * nx), static_cast<double>(a.y + d * ny));
            vb.p = mkpt(static_cast<double>(b.x + d * nx), static_cast<double>(b.y + d * ny));
            c.path.v = {va, vb};
            out.push_back(c);
            continue;
        }
        // The offset radius: r + d where the side is away from the centre, r - d towards it.
        const bool away = (sw > 0) != (side > 0);
        const L rho = away ? r + d : r - d;
        if (!(rho > 0))
            continue;   // the offset passes the centre: nothing on this side
        camclip::Vertex va, vb;
        va.p = mkpt(static_cast<double>(cx + rho * std::cos(a0)), static_cast<double>(cy + rho * std::sin(a0)));
        va.bulge = P.v[i].bulge;
        vb.p = mkpt(static_cast<double>(cx + rho * std::cos(a0 + sw)), static_cast<double>(cy + rho * std::sin(a0 + sw)));
        c.path.v = {va, vb};
        out.push_back(c);
    }
    for (std::size_t i = 1; i < n; ++i) {
        L t1x, t1y, t2x, t2y;
        tangent(i - 1, true, t1x, t1y);
        tangent(i, false, t2x, t2y);
        const L turn = std::atan2(t1x * t2y - t1y * t2x, t1x * t2x + t1y * t2y);
        // The path turns away from the side: to the right for the left side.
        if (!(side > 0 ? turn < 0 : turn > 0))
            continue;
        if (std::fabs(turn) > pi - 1e-9L)
            continue;   // a cusp: the cap is not tested here
        const Point v = P.v[i].p;
        L n1x, n1y, n2x, n2y;
        normal(t1x, t1y, n1x, n1y);
        normal(t2x, t2y, n2x, n2y);
        SideCurve c;
        c.index = i - 1;
        c.join = true;
        c.path.closed = false;
        camclip::Vertex va, vb;
        va.p = mkpt(static_cast<double>(v.x + d * n1x), static_cast<double>(v.y + d * n1y));
        va.bulge = static_cast<double>(std::tan(turn / 4));
        vb.p = mkpt(static_cast<double>(v.x + d * n2x), static_cast<double>(v.y + d * n2y));
        if (va.p.x == vb.p.x && va.p.y == vb.p.y)
            continue;
        c.path.v = {va, vb};
        out.push_back(c);
    }
    return out;
}

// The checks of offsetSide against the definitions, on one result.
//   S1 (P9 for pieces) every piece segment at its ends, its middle and 8 more points: the
//      brute-force distance from the source in [|delta|, |delta| + 6 eps] with safeSide (lo, hi);
//   S2 every such point within 4 eps of the elementary offset on the side asked (sideReference):
//      a piece never lies on the other side;
//   S3 completeness: every sample of the elementary offset (20 a curve) whose computed distance
//      from the whole source is at least d - eps / 1024 lies within 6 eps of a piece. Every sample
//      lies on the elementary offset of its own curve, so its exact distance from the source is at
//      most d, and it is a point of the true one-sided offset exactly when that distance is d. A
//      sample is computed to within a few units in the last place of its coordinates: under
//      2^-18 eps for work within its own size of the origin (options.cpp: eps >= 2^-32 of the
//      box), so every sample of a point of the true offset is asked for, with a margin of 2^8 (far
//      from the origin, where eps >= 2^-47 of the coordinates decides, a rounded sample of the true
//      offset can fall under the threshold and is then not asked for: the check is weaker there,
//      never wrong). A sample whose
//      distance is under d by more is covered by another curve and is not asked for: the offset of
//      a segment can be covered along its whole length, at its end by 0.3 eps, with no point of the
//      true offset near it (a threshold of d - eps / 2 would ask
//      for that end). A sample with distance in [d - eps / 1024, d) is still asked for: near a cusp
//      of turn within about 1e-5 rad of a half turn the check can ask for such a point (a known gap);
//   S4 order and direction: along each piece and from piece to piece the tags (Tag::seg) never
//      decrease, and every Offset segment runs the way of its source segment;
//   S5 dropped: a segment is in dropped exactly when no piece segment of kind Offset names it,
//      and no sample of its elementary offset is a point of the true one-sided offset.
//   S6 maximal runs: no piece ends within 8 eps of where the next one starts (two
//      such pieces are one run of the valid curve split in two); the least such gap is reported.
//   P4 of pieces: open, at least two vertices, finite, |bulge| <= 1, no segment at or under
//      eps / 2.
//   G2 and G7 on every arc of the pieces (arcChecks); every line against the set its tag names
//      (lineTagCheck).
struct SideStats {
    long points = 0, samples = 0, validSamples = 0;
    double worstLo = INFINITY, worstHi = -INFINITY;   // S1, (distance - |delta|) / eps
    double worstOff = 0.0;                            // S2, in eps
    double worstMiss = 0.0;                           // S3, in eps
    long below = 0, above = 0, offSide = 0, missed = 0, orderFaults = 0, droppedFaults = 0;
    long splits = 0, joints = 0;                      // S6: touching joints, joints seen
    double leastGap = INFINITY;                       // S6, in eps
    long p4Faults = 0;
    ArcStats arcs;
    LineTagStats lines;   // the lines of the pieces against the sets their tags name
    std::string detail;                               // the first faults of S3 and S5, for the log
};

inline void sideChecks(const Path& P, double delta, const SideOffset& so, double eps, bool safe, SideStats& s,
                       std::size_t stride = 1)
{
    const double ad = std::fabs(delta);
    const double d = ad + (safe ? 4.0 * eps : 0.0);
    const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
    const Paths src = distanceSource(Paths(1, P));
    const offsetcheck::SourceDistance sd(src);
    const std::vector<SideCurve> ref = sideReference(P, d, delta > 0 ? 1 : -1);
    Paths refPaths;
    for (const SideCurve& c : ref)
        refPaths.push_back(c.path);
    const offsetcheck::SourceDistance refDist(refPaths);
    const offsetcheck::SourceDistance pieceDist(so.pieces);
    // S1, S2.
    std::size_t seen = 0;
    for (const Path& piece : so.pieces) {
        const std::size_t n = refSegmentCount(piece);
        for (std::size_t i = 0; i < n; ++i) {
            if (seen++ % stride != 0)
                continue;
            for (int k = 0; k <= 10; ++k) {
                if (k == 10 && i + 1 < n)
                    continue;
                const Point p = refPointOn(piece, i, k / 10.0);
                const long double dist = sd(p, ad + (hi + 64.0) * eps);
                const double m = static_cast<double>((dist - ad) / eps);
                ++s.points;
                s.worstLo = std::min(s.worstLo, m);
                s.worstHi = std::max(s.worstHi, m);
                if (m < lo)
                    ++s.below;
                if (m > hi)
                    ++s.above;
                const double off = refPaths.empty() ? INFINITY
                                                    : static_cast<double>(refDist(p, 64.0 * eps) / eps);
                s.worstOff = std::max(s.worstOff, off);
                if (!(off <= 4.0))
                    ++s.offSide;
            }
        }
    }
    // S3, S5.
    const std::size_t nseg = refSegmentCount(P);
    std::vector<std::uint8_t> anyValid(nseg, 0);
    std::size_t curveNo = 0;
    for (const SideCurve& c : ref) {
        if (curveNo++ % stride != 0)
            continue;
        for (int k = 0; k <= 20; ++k) {
            const Point p = refPointOn(c.path, 0, k / 20.0);
            ++s.samples;
            const long double dist = sd.exact(p);
            if (dist < static_cast<long double>(d) - static_cast<long double>(eps) / 1024)
                continue;
            ++s.validSamples;
            if (!c.join)
                anyValid[c.index] = 1;
            const double miss = so.pieces.empty() ? INFINITY : static_cast<double>(pieceDist(p, 64.0 * eps) / eps);
            s.worstMiss = std::max(s.worstMiss, miss);
            if (!(miss <= 6.0)) {
                ++s.missed;
                if (s.detail.size() < 2000)
                    s.detail += "S3: sample " + std::to_string(k) + "/20 of the " + (c.join ? "join at vertex " : "offset of segment ") +
                                std::to_string(c.index) + " at " + std::to_string(static_cast<double>((dist - d) / eps)) +
                                " eps from d, " + std::to_string(miss) + " eps from the pieces; ";
            }
        }
    }
    // S4.
    std::int32_t last = -1;
    std::vector<std::uint8_t> named(nseg, 0);
    for (const Path& piece : so.pieces) {
        const std::size_t n = refSegmentCount(piece);
        for (std::size_t i = 0; i < n; ++i) {
            const Tag& t = piece.v[i].tag;
            if (t.seg < last)
                ++s.orderFaults;
            last = std::max(last, t.seg);
            if (t.kind == SegKind::Offset && t.seg >= 0 && static_cast<std::size_t>(t.seg) < nseg) {
                named[static_cast<std::size_t>(t.seg)] = 1;
                // The direction: the tangent of the piece and of its source segment at the foot.
                const Point m0 = refPointOn(piece, i, 0.45), m1 = refPointOn(piece, i, 0.55);
                const Point mid = refPointOn(piece, i, 0.5);
                const std::size_t j = static_cast<std::size_t>(t.seg);
                Path one;
                one.closed = false;
                one.v = {P.v[j], P.v[j + 1]};
                const offsetcheck::SourceDistance::Foot f = offsetcheck::SourceDistance::footOn(one, mid);
                // The source tangent at the foot by a small step along the segment.
                double best = 0.0, bestT = 0.0;
                for (int q = 0; q <= 64; ++q) {
                    const Point x = refPointOn(one, 0, q / 64.0);
                    const double dd = std::hypot(x.x - f.f.x, x.y - f.f.y);
                    if (q == 0 || dd < best) {
                        best = dd;
                        bestT = q / 64.0;
                    }
                }
                const Point s0 = refPointOn(one, 0, std::max(0.0, bestT - 1.0 / 64.0));
                const Point s1 = refPointOn(one, 0, std::min(1.0, bestT + 1.0 / 64.0));
                const double dot = (m1.x - m0.x) * (s1.x - s0.x) + (m1.y - m0.y) * (s1.y - s0.y);
                if (!(dot > 0.0))
                    ++s.orderFaults;
            }
        }
    }
    // S6, P4, G2, G7.
    for (std::size_t k = 0; k < so.pieces.size(); ++k) {
        const Path& piece = so.pieces[k];
        if (piece.closed || piece.v.size() < 2)
            ++s.p4Faults;
        const std::size_t n = refSegmentCount(piece);
        for (std::size_t i = 0; i < piece.v.size(); ++i) {
            const camclip::Vertex& v = piece.v[i];
            if (!std::isfinite(v.p.x) || !std::isfinite(v.p.y) || !std::isfinite(v.bulge))
                ++s.p4Faults;
            if (i < n) {
                const Point b = piece.v[i + 1].p;
                if (!(std::fabs(v.bulge) <= 1.0) || !(std::hypot(b.x - v.p.x, b.y - v.p.y) > eps / 2))
                    ++s.p4Faults;
                arcChecks(piece, i, P, d, eps, s.arcs);
                lineTagCheck(piece, i, P, d, eps, s.lines);
            }
        }
        if (k + 1 < so.pieces.size() && !piece.v.empty() && !so.pieces[k + 1].v.empty()) {
            const Point a = piece.v.back().p, b = so.pieces[k + 1].v.front().p;
            const double g = std::hypot(b.x - a.x, b.y - a.y) / eps;
            ++s.joints;
            s.leastGap = std::min(s.leastGap, g);
            if (g <= 8.0)
                ++s.splits;
        }
    }
    std::vector<std::uint8_t> dropped(nseg, 0);
    for (const Tag& t : so.dropped)
        if (t.seg >= 0 && static_cast<std::size_t>(t.seg) < nseg)
            dropped[static_cast<std::size_t>(t.seg)] = 1;
    for (std::size_t j = 0; j < nseg; ++j) {
        if (dropped[j] == named[j])
            ++s.droppedFaults;      // dropped and named, or neither
        if (dropped[j] && anyValid[j])
            ++s.droppedFaults;
        if ((dropped[j] == named[j] || (dropped[j] && anyValid[j])) && s.detail.size() < 2000)
            s.detail += "S5: segment " + std::to_string(j) + (dropped[j] ? " dropped" : "") + (named[j] ? " named" : "") +
                        (anyValid[j] ? " with valid samples" : "") + "; ";
    }
}

} // namespace openoffsetcheck
