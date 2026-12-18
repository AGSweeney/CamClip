// CamClip v1. SPDX-License-Identifier: MIT
//
// Miter and square joins: the round result first, then one corner polygon per
// vertex that is convex towards the offset side, united with a grown result and subtracted from
// a shrunk one. Both corner shapes contain the round join's sector, so the result is still never
// closer than |delta|.
//
//   miter: the kite v, E, T, S, E and S the offset ends at the vertex, T = v + d (n1 + n2) /
//     (1 + n1.n2) (n1, n2 the normals at the vertex, of an arc at that end); squared when
//     1 / cos(turn / 2) exceeds miterLimit;
//   square: the pentagon v, E, E', S', S cut by the line perpendicular to the bisector at
//     distance d from the vertex: E' = E + t1 d tan(|turn| / 4), S' = S - t2 d tan(|turn| / 4).
//   Each is given to the booleans without its triangle v, E, S, which lies in the disc of radius
//   d about v: the triangle E, T, S and the quadrilateral E, E', S', S.
//
// Corner edges are tagged Generated with the path, seg and user of the segment that ends at the
// vertex.

#include <algorithm>
#include <cmath>

#include "camclip/boolean.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "offset/offset_impl.h"

namespace camclip {
namespace detail {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kCuspTurn = 0x1p-20;       // as in rawcurve.cpp

Point sideNormalOf(Point t, int side)
{
    return side > 0 ? pt(t.y, -t.x) : pt(-t.y, t.x);
}

} // namespace

Region cornerJoins(const Region& round, const OffsetSource& src, double delta, double d,
                   const OffsetOptions& opt, Report& rep)
{
    const int side = delta > 0.0 ? 1 : -1;
    Paths corners;
    // The vertices of the source loops: those of the region, or for an open source
    // the open paths walked there and back and the bands both ways, so that every vertex of a
    // path is met once with each side; the ends of an open path (caps) stay round.
    for (std::size_t l = 0; l + 1 < src.loopFirst.size(); ++l) {
        const std::size_t first = static_cast<std::size_t>(src.loopFirst[l]);
        const std::size_t n = static_cast<std::size_t>(src.loopFirst[l + 1]) - first;
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t prev = (i + n - 1) % n;
            if (!src.capEnd.empty() && src.capEnd[first + prev])
                continue;
            const Seg& sp = src.seg[first + prev];
            const Seg& sn = src.seg[first + i];
            if (same(sp.a, sp.b) || same(sn.a, sn.b))
                continue;
            const Point t1 = tangentOnSeg(sp.a, sp.b, sp.bulge, 1.0);
            const Point t2 = tangentOnSeg(sn.a, sn.b, sn.bulge, 0.0);
            const double turn = std::atan2(cross(t1, t2), dot(t1, t2));
            // An interior cusp of an open path or band (the path turns back on itself) is convex
            // on both sides: each walk past it gets its corner, a square in front of the tip,
            // whatever the sign of the computed turn. There that sign is the rounding of the
            // tangents, or the sign of a zero cross product, the same on both walks:
            // otherwise neither walk could take the corner and the tip would stay round. The raw
            // curve takes the same rule.
            const bool cusp = src.open && std::fabs(turn) > kPi - kCuspTurn;
            if (!cusp && !(side * turn > 0.0))
                continue;
            const Point v = sn.a;
            const Point n1 = sideNormalOf(t1, side), n2 = sideNormalOf(t2, side);
            const Point E = add(v, mul(n1, d)), S = add(v, mul(n2, d));
            const double half = std::fabs(turn) / 2.0;
            // The corner without the triangle v, E, S: that triangle lies in
            // the closed disc of radius d about v (E and S on its circle), which the round result
            // holds for a grow and misses for a shrink, so the union (the difference) is the
            // same. Without v the corners of a dense outline no longer all overlap one another
            // over the source (each kite spanned d from its vertex, so a point there lay in about
            // d / spacing of them): their noding was 10 to 100 times that of the round offset.
            std::vector<Point> poly;
            poly.push_back(E);
            const bool miter = opt.join == JoinType::Miter && 1.0 / std::cos(half) <= opt.miterLimit;
            if (miter) {
                poly.push_back(add(v, mul(add(n1, n2), d / (1.0 + dot(n1, n2)))));
            } else {
                const double k = d * std::tan(half / 2.0);
                poly.push_back(add(E, mul(t1, k)));
                poly.push_back(sub(S, mul(t2, k)));
            }
            poly.push_back(S);
            Path p;
            p.closed = true;
            Tag tag = src.tag[first + prev];
            tag.kind = SegKind::Generated;
            tag.flags = 0;
            for (const Point& q : poly) {
                camclip::Vertex vx;
                vx.p = q;
                vx.tag = tag;
                p.v.push_back(vx);
            }
            if (pathArea(p) < 0.0)
                p = reversedPath(p);
            corners.push_back(std::move(p));
        }
    }
    if (corners.empty())
        return round;
    // The booleans work at the eps of the offset (rep.eps: that of the box of the source grown by
    // |delta|, or the caller's), the eps the result reports and P4 is stated in. With the automatic
    // eps of their own operands (the round result and the corners, a box up to |delta| smaller on
    // every side for a shrink) they could work at half of it and keep a segment between a quarter
    // and a half of the offset's eps.
    Options o;
    o.eps = rep.eps > 0.0 ? rep.eps : opt.eps;
    Report rc;
    const Region cornerRegion = makeRegion(corners, FillRule::NonZero, o, &rc);
    Report rb;
    Region out = side > 0 ? unite(round, cornerRegion, o, &rb) : subtract(round, cornerRegion, o, &rb);
    auto rank = [](Status s) {
        return s == Status::Ok ? 0 : s == Status::Repaired ? 1 : s == Status::Fallback ? 2 : 3;
    };
    Status st = rep.status;
    if (rank(rc.status) > rank(st))
        st = rc.status;
    if (rank(rb.status) > rank(st))
        st = rb.status;
    rep.status = st;
    rep.attempt = std::max(rep.attempt, std::max(rc.attempt, rb.attempt));
    rep.eps = std::fmax(rep.eps, std::fmax(rc.eps, rb.eps));
    rep.droppedSlivers += rc.droppedSlivers + rb.droppedSlivers;
    rep.fanTies += rc.fanTies + rb.fanTies;
    RegionAccess::setStatus(out, st);
    return out;
}

} // namespace detail
} // namespace camclip
