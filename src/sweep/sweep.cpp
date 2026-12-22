// CamClip v1. SPDX-License-Identifier: MIT
//
// sweep: all points covered by the region shape when
// its origin moves along path, without rotating. With p0 the first point of the path,
//
//     sweep = (shape + p0) + union over shape segments s and path segments g of patch(s, g).
//
// Proof. A point covered at the position p(t) of the path is either in shape + p0, or, moving the
// position back from p(t) to p0 along the path, the boundary of the moving shape passes over it:
// then it is s(u) + g(v) for a boundary segment s and a path segment g. Every point of a patch is
// a boundary point of the shape at a position on the path, and the shape is closed, so it is
// covered. The sum is the filled one: a one-point path gives the translated shape, and no hole
// opens where the path segments are short.
//
// Front faces only. Moving the position back from a covering position to
// p0, the shape leaves the point at the last time it covers it, and it can only leave through a
// boundary point whose outward normal n has dot(n, g') >= 0. So only the parts of each patch with
// cross(s', g') <= 0 (s' along the loop, region on its left) are needed; the parts with a zero
// Jacobian have no area, and the sweep is the closure of its interior, so the union of the closed
// front parts with shape + p0 is the sweep exactly. patches.cpp keeps the parts with
// cross(s', g') < 0 only.
//
// Every patch is cut into pieces that are simple counter-clockwise loops (patches.cpp). The shape
// at p0 goes in with its own loops (holes clockwise): it contributes winding number 1 on the
// shape, 0 elsewhere, and each piece 1 inside it, 0 outside, so the selection winding >= 1 of the
// one channel is the union. The loops are noded and labelled as one region operation
// (arr/driver.cpp, with its attempts); the tags of the copies decide the tags of the
// result (the contributor first in the call wins on coincident edges; the shape at p0
// comes first).
//
// Before that, the sides that two pieces share go, and those that a piece shares with the shape at p0
// (cancelSharedSides): each is there once in each direction, bit for bit, and adds nothing to any
// winding number. For a convex shape they are most of the segments, and the copies of a path arc
// among them touch one another and the envelopes, the slowest input of the arrangement.
//
// The circle shortcut: when the shape is one loop for which isCircle holds, with centre c and
// radius r, the sweep is offsetOpen(path + c, r) without safeSide (G6: within 3 eps of the exact
// band, and the shape is within its own tolerance of that circle, at most eps: G3's 4 eps holds).
// The tags of the result are mapped to the kinds of a sweep.
//
// eps: that of the box of the path plus the box of the shape (the work grown by the
// shape), the caller's honoured down to the floor of that box. Safe result: the box
// of the path grown by the shape's radius about the origin, with round corners, tagged Generated.

#include <algorithm>
#include <cmath>
#include <vector>

#include "arr/topology.h"
#include "camclip/measure.h"
#include "camclip/openoffset.h"
#include "camclip/sweep.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "sweep/patches.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

const double kPi = 3.14159265358979323846;

Region emptyRegion(double eps, Status status)
{
    return RegionAccess::adopt(std::vector<Contour>(), eps, status);
}

bool selectCovered(const std::int32_t* w, const void*)
{
    return w[0] >= 1;
}

Tag withKind(Tag t, SegKind kind)
{
    t.kind = kind;
    t.flags = 0;
    return t;
}

bool inDomainBox(const Box& b)
{
    if (b.empty())
        return true;
    return std::fabs(b.xmin) <= kDomainLimit && std::fabs(b.xmax) <= kDomainLimit &&
           std::fabs(b.ymin) <= kDomainLimit && std::fabs(b.ymax) <= kDomainLimit;
}

// The safe result: the box of the path grown by R, round corners, Generated. R is
// raised by a few units in the last place so that the rounded corners stay outside the exact set.
Region sweepFallback(const Box& b, double R, double eps)
{
    const double d = R + 4.0 * eps;
    const double k = 0.41421356237309503;   // tan(pi / 8): a quarter turn
    Tag tag;
    tag.kind = SegKind::Generated;
    std::vector<Point> p;
    std::vector<double> bu;
    auto put = [&](double x, double y, double bulge) {
        p.push_back(detail::pt(x, y));
        bu.push_back(bulge);
    };
    put(b.xmin, b.ymin - d, 0.0);
    put(b.xmax, b.ymin - d, k);
    put(b.xmax + d, b.ymin, 0.0);
    put(b.xmax + d, b.ymax, k);
    put(b.xmax, b.ymax + d, 0.0);
    put(b.xmin, b.ymax + d, k);
    put(b.xmin - d, b.ymax, 0.0);
    put(b.xmin - d, b.ymin, k);
    Path loop;
    loop.closed = true;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const std::size_t next = (i + 1) % p.size();
        if (detail::same(p[i], p[next]))
            continue;
        camclip::Vertex v;
        v.p = p[i];
        v.bulge = bu[i];
        v.tag = tag;
        loop.v.push_back(v);
    }
    if (loop.v.size() < 2)
        return emptyRegion(eps, Status::Fallback);
    Paths loops(1, loop);
    std::vector<int> parent(1, -1);
    return RegionAccess::assemble(loops, parent, eps, Status::Fallback);
}

// The largest distance of the shape from the origin, rounded up: every point of the shape is
// within it (the corners of the shape's box are as far as anything in it).
double shapeRadius(const Box& s)
{
    const double x = std::max(std::fabs(s.xmin), std::fabs(s.xmax));
    const double y = std::max(std::fabs(s.ymin), std::fabs(s.ymax));
    const double r = std::hypot(x, y);
    return std::nextafter(std::nextafter(r, HUGE_VAL), HUGE_VAL);
}

// The kinds of a sweep on the result of the shortcut: an offset line is a
// translated path segment (SweepPath), an offset arc an envelope (SweepEnvelope), both with the
// path segment's tag; a join or a cap is a translated part of the circle (SweepShape). A join or
// cap arc that spans directions of more than one segment of the circle is split where the
// circle's vertices lie, at points on the arc (pointOnSeg), and each part takes the tag of the
// circle segment it is a copy of; a split nearer than eps to an end of the arc is not made (the
// part is then named by its larger neighbour, within eps of its set). A join or cap written as a
// line is named by the circle segment that holds its outward normal.
void retagShortcut(Region& out, const Path& circleLoop, Point centre, double eps)
{
    std::vector<detail::SweepSeg> shapeSegs;
    std::vector<double> vertexAngle;
    const std::size_t n = detail::segCount(circleLoop);
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Seg s = detail::segOf(circleLoop, i);
        shapeSegs.push_back(detail::makeSweepSeg(s.a, s.b, s.bulge, circleLoop.v[i].tag));
        vertexAngle.push_back(std::atan2(s.a.y - centre.y, s.a.x - centre.x));
    }
    // The circle segment whose angle range holds ang.
    auto segAt = [&](double ang) {
        for (std::size_t k = 0; k < shapeSegs.size(); ++k) {
            const detail::SweepSeg& g = shapeSegs[k];
            double a = ang;
            while (a < g.lo)
                a += 2.0 * kPi;
            while (a > g.lo + 2.0 * kPi)
                a -= 2.0 * kPi;
            if (a <= g.hi)
                return k;
        }
        return std::size_t(0);
    };
    for (Contour& c : RegionAccess::contours(out)) {
        Path& P = c.path;
        const std::size_t m = P.v.size();
        std::vector<camclip::Vertex> nv;
        nv.reserve(m);
        for (std::size_t i = 0; i < m; ++i) {
            camclip::Vertex v = P.v[i];
            Tag& t = v.tag;
            if (t.kind == SegKind::Offset) {
                t.kind = v.bulge == 0.0 ? SegKind::SweepPath : SegKind::SweepEnvelope;
                nv.push_back(v);
                continue;
            }
            if (t.kind != SegKind::Join && t.kind != SegKind::Cap) {
                nv.push_back(v);
                continue;
            }
            if (v.bulge == 0.0) {
                // A join or cap written as a line (its sagitta under eps): the chord of an arc of
                // the circle about a path vertex V, with V on its left (the band holds the disc
                // about V, and the region lies left of its boundary). The direction from V to the
                // chord's middle is its right normal; the line is a copy of the circle segment
                // whose angle range holds that direction (before, always circle segment 0).
                const detail::Seg s = detail::segOf(P, i);
                const double dx = s.b.x - s.a.x, dy = s.b.y - s.a.y;
                const std::uint8_t flags = t.flags;
                t = withKind(circleLoop.v[segAt(std::atan2(-dx, dy))].tag, SegKind::SweepShape);
                t.flags = flags;
                nv.push_back(v);
                continue;
            }
            const std::uint8_t flags = t.flags;
            const detail::Seg s = detail::segOf(P, i);
            Point cc;
            double rr = 0.0;
            detail::arcCentre(s.a, s.b, s.bulge, cc, rr);
            const double a0 = std::atan2(s.a.y - cc.y, s.a.x - cc.x);
            const double sw = detail::sweepOfBulge(s.bulge);     // signed
            // The fractions of the arc at which a circle vertex lies, away from its ends.
            std::vector<double> cut;
            for (const double va : vertexAngle) {
                double d = (va - a0) * (sw > 0.0 ? 1.0 : -1.0);
                d = std::fmod(d, 2.0 * kPi);
                if (d < 0.0)
                    d += 2.0 * kPi;
                const double f = d / std::fabs(sw);
                if (f > 0.0 && f < 1.0 && d * rr > eps && (std::fabs(sw) - d) * rr > eps)
                    cut.push_back(f);
            }
            std::sort(cut.begin(), cut.end());
            cut.push_back(1.0);
            double f0 = 0.0;
            Point from = s.a;
            for (const double f1 : cut) {
                camclip::Vertex w;
                w.p = from;
                w.bulge = detail::partBulge(s.bulge, f1 - f0);
                const double mid = a0 + sw * 0.5 * (f0 + f1);
                w.tag = withKind(circleLoop.v[segAt(mid)].tag, SegKind::SweepShape);
                w.tag.flags = flags;
                nv.push_back(w);
                if (f1 < 1.0)
                    from = detail::pointOnSeg(s.a, s.b, s.bulge, f1);
                f0 = f1;
            }
        }
        P.v.swap(nv);
    }
}

// The tangent of a segment of a counter-clockwise loop at its start (atStart) or end.
Point segTangent(const detail::SweepSeg& s, bool atStart)
{
    if (!s.arc)
        return detail::pt(s.b.x - s.a.x, s.b.y - s.a.y);
    const double t = atStart ? s.lo : s.hi;      // a convex loop's arcs run counter-clockwise
    return detail::pt(-std::sin(t), std::cos(t));
}

// The convex shortcut: a shape of one convex loop moved along one line by d. The sweep is the
// convex hull of the shape at p0 and at p1 = p0 + d. Its boundary, counter-clockwise: the part of
// the shape whose outward normal n has dot(n, d) < 0 (the back) at p0, the part with
// dot(n, d) > 0 (the front) at p1, and between them the two lines that the points of the shape
// with normal perpendicular to d trace (a vertex, the tangent point of an arc, or a side
// parallel to d, which the line then covers). Arcs are cut where their normal is
// perpendicular to d, and each piece goes with the side of its middle. Every vertex is a point of
// the shape translated by p0 or p1, so the result is within one rounding of the exact sweep.
// Convexity: every arc counter-clockwise and every corner turning left, up to rounding of the
// tangents (a corner reflex by 1e-9 of a radian leaves the loop simple). Returns false, and
// the general construction runs, when the shape is not such a loop or the result is not a valid
// region.
bool convexLineSweep(const Path& loop, const Path& P, double eps, Region& out)
{
    const std::size_t n = detail::segCount(loop);
    if (n < 2 || P.v.size() != 2 || P.v[0].bulge != 0.0)
        return false;
    std::vector<detail::SweepSeg> S;
    S.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Seg s = detail::segOf(loop, i);
        if (s.bulge < 0.0 || detail::same(s.a, s.b))
            return false;
        S.push_back(detail::makeSweepSeg(s.a, s.b, s.bulge, withKind(loop.v[i].tag, SegKind::SweepShape)));
    }
    for (std::size_t i = 0; i < n; ++i) {
        const Point tin = segTangent(S[(i + n - 1) % n], false), tout = segTangent(S[i], true);
        const double c = tin.x * tout.y - tin.y * tout.x;
        if (c < -1e-9 * std::hypot(tin.x, tin.y) * std::hypot(tout.x, tout.y))
            return false;
    }
    const Point p0 = P.v[0].p, p1 = P.v[1].p;
    const double dx = p1.x - p0.x, dy = p1.y - p0.y;
    const double thd = std::atan2(dy, dx);
    const Tag pathTag = withKind(P.v[0].tag, SegKind::SweepPath);

    // The pieces in loop order: the segment, its angle range (arcs) and its side, -1 the back,
    // +1 the front, 0 a line parallel to d.
    struct Piece {
        std::size_t seg;
        double t0, t1;
        int side;
    };
    std::vector<Piece> pieces;
    pieces.reserve(n + 4);
    for (std::size_t i = 0; i < n; ++i) {
        const detail::SweepSeg& s = S[i];
        if (!s.arc) {
            // outward normal of a counter-clockwise loop: the right normal of the direction
            const double d = (s.b.y - s.a.y) * dx - (s.b.x - s.a.x) * dy;
            pieces.push_back(Piece{i, 0.0, 0.0, d > 0.0 ? 1 : (d < 0.0 ? -1 : 0)});
            continue;
        }
        double cut[2];
        int nc = 0;
        for (const double base : {thd + 0.5 * kPi, thd - 0.5 * kPi}) {
            double a = base;
            while (a < s.lo)
                a += 2.0 * kPi;
            while (a >= s.lo + 2.0 * kPi)
                a -= 2.0 * kPi;
            if (a > s.lo && a < s.hi)
                cut[nc++] = a;
        }
        if (nc == 2 && cut[1] < cut[0])
            std::swap(cut[0], cut[1]);
        double at = s.lo;
        for (int k = 0; k <= nc; ++k) {
            const double to = k < nc ? cut[k] : s.hi;
            const double mid = 0.5 * (at + to);
            const double d = std::cos(mid) * dx + std::sin(mid) * dy;
            pieces.push_back(Piece{i, at, to, d > 0.0 ? 1 : -1});
            at = to;
        }
    }
    // Start at a back piece that follows a piece that is not one.
    const std::size_t m = pieces.size();
    std::size_t first = m;
    for (std::size_t k = 0; k < m; ++k)
        if (pieces[k].side < 0 && pieces[(k + m - 1) % m].side >= 0) {
            first = k;
            break;
        }
    if (first == m || std::none_of(pieces.begin(), pieces.end(), [](const Piece& pc) { return pc.side > 0; }))
        return false;

    Path q;
    q.closed = true;
    q.v.reserve(m + 2);
    int at = -1;                  // the copy of the last piece put: -1 at p0, +1 at p1
    Point lastEnd;                // the end of the last piece put, in the shape's frame
    bool any = false;
    for (std::size_t k = 0; k < m; ++k) {
        Piece pc = pieces[(first + k) % m];
        if (pc.side == 0)
            pc.side = at;          // a side parallel to d: its copy where the walk is, then the line
        const detail::SweepSeg& s = S[pc.seg];
        const Point start = s.arc ? detail::arcPointAt(s, pc.t0) : s.a;
        const Point end = s.arc ? detail::arcPointAt(s, pc.t1) : s.b;
        if (any && pc.side != at) {
            // the line traced from the end of the last piece to the start of this one
            camclip::Vertex v;
            v.p = detail::add(lastEnd, at < 0 ? p0 : p1);
            v.bulge = 0.0;
            v.tag = pathTag;
            q.v.push_back(v);
        }
        const Point off = pc.side < 0 ? p0 : p1;
        if (s.arc) {
            detail::putArc(q, s, off, pc.t0, pc.t1, s.tag, nullptr);
        } else {
            camclip::Vertex v;
            v.p = detail::add(start, off);
            v.bulge = 0.0;
            v.tag = s.tag;
            q.v.push_back(v);
        }
        at = pc.side;
        lastEnd = end;
        any = true;
    }
    if (at > 0) {
        // the line back from the front at p1 to the first back piece at p0
        camclip::Vertex v;
        v.p = detail::add(lastEnd, p1);
        v.bulge = 0.0;
        v.tag = pathTag;
        q.v.push_back(v);
    }
    Path clean;
    if (detail::normalizePath(q, eps, clean) != Status::Ok || clean.v.size() < 2)
        return false;
    Paths loops(1, std::move(clean));
    out = RegionAccess::assemble(loops, std::vector<int>(1, -1), eps, Status::Ok);
    return out.status() == Status::Ok && out.size() == 1 && out[0].area > 0.0;
}

} // namespace

Region sweep(const Region& shape, const Path& path, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    detail::SweepStats& stats = detail::sweepStats();
    stats = detail::SweepStats();
    Report rep;
    auto done = [&](Region r) {
        if (report)
            *report = rep;
        return r;
    };
    if (!inDomain(shape) || !inDomain(path) || !inDomain(opt)) {
        rep.status = Status::InvalidInput;
        return done(emptyRegion(0.0, Status::InvalidInput));
    }
    if (shape.empty() || path.v.empty())
        return done(emptyRegion(opt.eps, Status::Ok));

    // The box of the work: the box of the path plus the box of the shape.
    const Box pb = detail::pathBounds(path);
    const Box sb = shape.bounds();
    Box B;
    B.xmin = pb.xmin + sb.xmin;
    B.xmax = pb.xmax + sb.xmax;
    B.ymin = pb.ymin + sb.ymin;
    B.ymax = pb.ymax + sb.ymax;
    if (!inDomainBox(B) || !std::isfinite(B.xmin) || !std::isfinite(B.xmax) || !std::isfinite(B.ymin) ||
        !std::isfinite(B.ymax)) {
        rep.status = Status::InvalidInput;
        return done(emptyRegion(0.0, Status::InvalidInput));
    }
    const double floorEps = minTolerance(B);
    double eps = opt.eps != 0.0 ? opt.eps : tolerance(B);
    if (!(eps >= floorEps))
        eps = floorEps;
    rep.eps = eps;

    // The path at eps: a path that is one point after it is its first point.
    Path P;
    int chorded = 0;
    if (detail::normalizePath(path, eps, P, &chorded) == Status::InvalidInput) {
        rep = Report();
        rep.status = Status::InvalidInput;
        return done(emptyRegion(0.0, Status::InvalidInput));
    }
    const std::size_t pathSegs = P.v.empty() ? 0 : detail::segCount(P);
    const Point p0 = P.v.empty() ? path.v[0].p : P.v[0].p;

    // The circle shortcut.
    Point centre;
    double radius = 0.0;
    if (detail::sweepShortcutEnabled() && shape.size() == 1 && isCircle(shape[0].path, &centre, &radius)) {
        stats.shortcut = true;
        Path moved = path;
        if (centre.x != 0.0 || centre.y != 0.0)
            for (camclip::Vertex& v : moved.v)
                v.p = detail::add(v.p, centre);
        OffsetOptions o;
        o.eps = opt.eps;
        o.safeSide = false;
        o.check = OffsetCheck::Exact;
        Region out = offsetOpen(moved, radius, o, &rep);
        if (rep.status == Status::Fallback) {
            Region fb = sweepFallback(pb, shapeRadius(sb), rep.eps);
            return done(fb);
        }
        retagShortcut(out, shape[0].path, centre, rep.eps);
        RegionAccess::finish(out);   // the start vertex and the order of 3.4 after the splits
        if (out.status() == Status::InvalidInput)
            rep.status = Status::InvalidInput;
        return done(out);
    }

    // The convex shortcut: one convex loop along one line.
    if (detail::sweepShortcutEnabled() && shape.size() == 1 && pathSegs == 1 && chorded == 0) {
        Region out;
        if (convexLineSweep(shape[0].path, P, eps, out)) {
            stats.shortcut = true;
            rep.status = Status::Ok;
            return done(out);
        }
    }

    // The segments of the shape and of the path, with the vertices at their ends.
    std::vector<detail::SweepSeg> S, G;
    std::vector<Tag> sTag, gTag, eTag;
    std::vector<std::size_t> sStart, sEnd, gStart, gEnd;
    std::size_t shapeVertices = 0;
    for (const Contour& c : shape.contours()) {
        const std::size_t n = detail::segCount(c.path);
        for (std::size_t i = 0; i < n; ++i) {
            const detail::Seg s = detail::segOf(c.path, i);
            if (detail::same(s.a, s.b))
                continue;
            S.push_back(detail::makeSweepSeg(s.a, s.b, s.bulge, c.path.v[i].tag));
            sTag.push_back(withKind(c.path.v[i].tag, SegKind::SweepShape));
            sStart.push_back(shapeVertices + i);
            sEnd.push_back(shapeVertices + (i + 1) % n);
        }
        shapeVertices += c.path.v.size();
    }
    const std::size_t pathVertices = P.v.size();
    for (std::size_t i = 0; i < pathSegs; ++i) {
        const detail::Seg s = detail::segOf(P, i);
        if (detail::same(s.a, s.b))
            continue;
        G.push_back(detail::makeSweepSeg(s.a, s.b, s.bulge, P.v[i].tag));
        gTag.push_back(withKind(P.v[i].tag, SegKind::SweepPath));
        eTag.push_back(withKind(P.v[i].tag, SegKind::SweepEnvelope));
        gStart.push_back(i);
        gEnd.push_back((i + 1) % pathVertices);
    }
    stats.shapeSegments = static_cast<int>(S.size());
    stats.pathSegments = static_cast<int>(G.size());

    // The split angles of every copy (patches.h): of shape segment i at
    // path vertex v, sAt[i * pathVertices + v]; of path segment j at shape vertex w,
    // gAt[j * shapeVertices + w].
    std::vector<std::vector<double>> sAt(S.size() * pathVertices), gAt(G.size() * shapeVertices);
    for (std::size_t j = 0; j < G.size(); ++j)
        for (std::size_t i = 0; i < S.size(); ++i) {
            if (S[i].arc) {
                detail::cutsOnShape(S[i], G[j], true, sAt[i * pathVertices + gStart[j]]);
                detail::cutsOnShape(S[i], G[j], false, sAt[i * pathVertices + gEnd[j]]);
            }
            if (G[j].arc) {
                detail::cutsOnPath(S[i], G[j], true, gAt[j * shapeVertices + sStart[i]]);
                detail::cutsOnPath(S[i], G[j], false, gAt[j * shapeVertices + sEnd[i]]);
            }
        }
    for (std::vector<std::vector<double>>* list : {&sAt, &gAt})
        for (std::vector<double>& v : *list)
            if (v.size() > 1) {
                std::sort(v.begin(), v.end());
                v.erase(std::unique(v.begin(), v.end()), v.end());
            }

    // The loops: the shape at p0 first (its tags win on coincident edges), its arcs split as the
    // patches at the first path vertex split them; then the patches.
    Paths loops;
    {
        std::size_t k = 0;
        for (const Contour& c : shape.contours()) {
            Path q;
            q.closed = true;
            const std::size_t n = detail::segCount(c.path);
            for (std::size_t i = 0; i < n; ++i) {
                const detail::Seg s = detail::segOf(c.path, i);
                const Tag t = withKind(c.path.v[i].tag, SegKind::SweepShape);
                if (detail::same(s.a, s.b))
                    continue;
                const std::size_t idx = k++;
                if (s.bulge == 0.0 || G.empty()) {
                    camclip::Vertex v;
                    v.p = detail::add(s.a, p0);
                    v.bulge = s.bulge;
                    v.tag = t;
                    q.v.push_back(v);
                    continue;
                }
                const detail::SweepSeg& ss = S[idx];
                detail::putArc(q, ss, p0, s.bulge > 0.0 ? ss.lo : ss.hi, s.bulge > 0.0 ? ss.hi : ss.lo, t,
                               &sAt[idx * pathVertices + 0]);
            }
            loops.push_back(std::move(q));
        }
    }
    for (std::size_t j = 0; j < G.size(); ++j)
        for (std::size_t i = 0; i < S.size(); ++i) {
            detail::PatchSplits sp;
            if (S[i].arc) {
                sp.sAtGStart = &sAt[i * pathVertices + gStart[j]];
                sp.sAtGEnd = &sAt[i * pathVertices + gEnd[j]];
            }
            if (G[j].arc) {
                sp.gAtSStart = &gAt[j * shapeVertices + sStart[i]];
                sp.gAtSEnd = &gAt[j * shapeVertices + sEnd[i]];
            }
            const int k = detail::addPatch(S[i], G[j], sTag[i], gTag[j], eTag[j], sp, loops);
            if (k > 0) {
                ++stats.patches;
                stats.pieces += k;
            }
        }
    if (detail::sweepCancelEnabled())
        stats.cancelled = detail::cancelSharedSides(loops);
    for (const Path& q : loops)
        stats.loopSegments += static_cast<int>(q.v.size());

    std::vector<detail::NodingPath> np(loops.size());
    for (std::size_t i = 0; i < loops.size(); ++i) {
        np[i].path = &loops[i];
        np[i].channel = 0;
        np[i].role = detail::Boundary;
        np[i].loopOfRegion = true;     // the work as a whole was checked against the domain above
    }
    Region out = detail::runRegionOperation(np.data(), np.size(), eps, selectCovered, nullptr, &rep);
    rep.chordedArcs += chorded;
    if (rep.status == Status::Fallback)
        return done(sweepFallback(pb, shapeRadius(sb), rep.eps));
    return done(out);
}

} // namespace camclip
