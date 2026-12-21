// CamClip v1. SPDX-License-Identifier: MIT
//
// The branches of a medial axis that end in convex corners, and what each is worth (docs/medial-axis.md section 6).
//
// A branch runs from the corner to the first node where the axis forks. The disk of that node touches the boundary on
// both sides of the branch and cuts a piece of the region off, the one with the corner. Without the branch that piece is
// covered by the disk alone, so what stays uncovered is as far from it as the farthest boundary point of the piece:
// the boundary is followed from the corner to the contacts on both sides.
#include "camclip/experimental/medial.h"

#include <algorithm>
#include <cmath>

#include "core/fpenv.h"
#include "geom/arcmath.h"

namespace camclip {
namespace experimental {

namespace {

constexpr double kPi = 3.14159265358979323846;

std::size_t idx(int i) { return static_cast<std::size_t>(i); }

// A contact at one end of an edge, seen when going along it: on the right or on the left.
struct Side {
    MedialSite site;
    double     t = 0.0;
};

Side sideOf(const MedialEdge& e, bool forward, bool atEnd, bool right)
{
    Side s;
    const bool onA = right == forward, last = forward == atEnd;
    s.site = onA ? e.a : e.b;
    s.t = onA ? (last ? e.a1 : e.a0) : (last ? e.b1 : e.b0);
    if (s.site.vertex)
        s.t = 0.0;                               // the start of its segment
    return s;
}

// The largest distance from c to the part t0 .. t1 of a segment.
double farthest(const Path& path, int seg, double t0, double t1, Point c)
{
    const detail::Seg g = detail::segOf(path, idx(seg));
    double far = std::fmax(detail::dist(c, detail::pointOnSeg(g.a, g.b, g.bulge, t0)),
                           detail::dist(c, detail::pointOnSeg(g.a, g.b, g.bulge, t1)));
    if (g.bulge == 0.0 || detail::same(g.a, g.b))
        return far;
    Point  o;
    double radius = 0.0;
    detail::arcCentre(g.a, g.b, g.bulge, o, radius);
    // The point of the circle on the other side of its centre.
    const double sweep = detail::sweepOfBulge(g.bulge);
    double       w = std::atan2(o.y - c.y, o.x - c.x) - std::atan2(g.a.y - o.y, g.a.x - o.x);
    w = sweep < 0.0 ? -w : w;
    w -= 2.0 * kPi * std::floor(w / (2.0 * kPi));
    const double t = w / std::fabs(sweep);
    if (t >= t0 && t <= t1)
        far = std::fmax(far, detail::dist(c, o) + radius);
    return far;
}

} // namespace

std::vector<MedialCorner> cornerBranches(const Region& region, const MedialComponent& component)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::vector<MedialCorner> out;
    if (component.status == Status::Fallback)
        return out;
    for (std::size_t i = 0; i < component.nodes.size(); ++i) {
        const MedialNode& tip = component.nodes[i];
        if (tip.kind != MedialNodeKind::Corner || tip.edges.size() != 1)
            continue;
        MedialCorner c;
        c.node = static_cast<int>(i);
        int        at = c.node, edge = tip.edges[0];
        bool       forward = component.edges[idx(edge)].from == at;
        const Side right = sideOf(component.edges[idx(edge)], forward, false, true);
        const Side left = sideOf(component.edges[idx(edge)], forward, false, false);
        for (;;) {
            c.edges.push_back(edge);
            forward = component.edges[idx(edge)].from == at;
            at = forward ? component.edges[idx(edge)].to : component.edges[idx(edge)].from;
            const MedialNode& n = component.nodes[idx(at)];
            if (n.edges.size() != 2)
                break;
            edge = n.edges[0] == edge ? n.edges[1] : n.edges[0];
        }
        c.end = at;
        c.at = right.site;
        const Path&       p = region[idx(right.site.contour)].path;
        const detail::Seg before = detail::segOf(region[idx(left.site.contour)].path, idx(left.site.seg));
        const detail::Seg after = detail::segOf(p, idx(right.site.seg));
        const Point       u = detail::tangentOnSeg(before.a, before.b, before.bulge, 1.0);
        const Point       v = detail::tangentOnSeg(after.a, after.b, after.bulge, 0.0);
        c.bend = std::fabs(std::atan2(detail::cross(u, v), detail::dot(u, v)));   // near half a turn the sign is rounding
        const MedialNode& n = component.nodes[idx(at)];
        const Side        rightEnd = sideOf(component.edges[idx(edge)], forward, true, true);
        const Side        leftEnd = sideOf(component.edges[idx(edge)], forward, true, false);
        c.uncovered = HUGE_VAL;
        if (n.kind != MedialNodeKind::Corner && rightEnd.site.contour == right.site.contour &&
            leftEnd.site.contour == right.site.contour && left.site.contour == right.site.contour) {
            const int count = static_cast<int>(p.segmentCount());
            double    far = 0.0;
            for (int k = right.site.seg, steps = 0; steps < count; k = (k + 1) % count, ++steps) {
                const bool last = k == rightEnd.site.seg;
                far = std::fmax(far, farthest(p, k, 0.0, last ? rightEnd.t : 1.0, n.centre));
                if (last)
                    break;
            }
            for (int k = left.site.seg, steps = 0; steps < count; k = (k + count - 1) % count, ++steps) {
                const bool last = k == leftEnd.site.seg;
                far = std::fmax(far, farthest(p, k, last ? leftEnd.t : 0.0, 1.0, n.centre));
                if (last)
                    break;
            }
            c.uncovered = std::fmax(far - n.radius, 0.0);
        }
        out.push_back(std::move(c));
    }
    return out;
}

std::vector<bool> edgesWithout(const MedialComponent& component, const std::vector<MedialCorner>& corners, double limit)
{
    std::vector<bool> keep(component.edges.size(), true);
    for (const MedialCorner& c : corners)
        if (c.uncovered < limit)
            for (const int e : c.edges)
                if (e >= 0 && idx(e) < keep.size())
                    keep[idx(e)] = false;
    return keep;
}

} // namespace experimental
} // namespace camclip
