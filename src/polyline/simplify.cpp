// CamClip v1. SPDX-License-Identifier: MIT
//
// simplify.
//
// Path. Two steps, each on its own segments, so their errors do not add:
//
//   1. Without a side (KeepOff::Neither): neighbouring arcs of one circle are merged. A group of
//      arcs of one direction from a to b becomes the arc through a, the junction nearest the
//      middle of the group and b, if that arc is at most half a turn, every junction lies in its
//      wedge in order, and for every arc i of the group |c_i - c| + |r_i - r| + margin <= tol
//      (c, r of the merged arc): every point of arc i is then within that of the merged circle
//      (|p - c| is within |c_i - c| of r_i), inside the wedge between the junctions it joins, and
//      every ray of that part of the wedge meets arc i. With a side the arcs are kept: a merged
//      arc whose ends are input vertices cannot be shown to stay on one side of arcs that differ
//      from it by rounding.
//   2. On every run of lines (between arcs, or between two anchors of a loop without arcs:
//      its smallest vertex and the vertex farthest from it), Ramer-Douglas-Peucker with the
//      distance to the chord SEGMENT (withinSegment: the exact distance is at most tol). A chord
//      accepted that way is within tol of its stretch both ways (fit.cpp states why). With
//      KeepOff::Left a chord is also refused while a skipped vertex lies strictly to its right
//      (exact orientation), so the chord never passes to the left of the stretch it replaces:
//      the stretch lies in the closed half-plane to the left of the chord's line; Right the
//      mirror. The split is at the vertex farthest from the chord among those that fail.
//
// Output vertices are input vertices with their coordinates, bulges and tags (G15); a chord has
// the tag of the first segment it replaces, a merged arc that of the first arc of its group.
//
// Region. Every loop is simplified with the side that keeps it inside (Bias::Shrink: the region
// is on the left of each of its loops, so KeepOff::Right) or outside (Grow: Left), or without a
// side, and the loops go through makeRegion (NonZero). A chord can still cross a part of the
// region that is not its own stretch where the region is narrower than tol; Shrink therefore
// intersects the simplified loops with the input region and Grow unites them with it, in the same
// call of the kernel, so that Shrink lies inside and Grow contains the input up to the G3 bound
// of that boolean. Every point farther than tol from the boundary keeps its membership: each
// loop is homotopic to its input through curves within tol of the input loop (a chord and its
// stretch, an arc and the arcs it merges), so the winding number of such a point is unchanged.
//
// A loop is never lost by its own simplification: a simplified loop whose
// area is zero, of the other sign, or at most eps times its length (a sliver that makeRegion
// would remove) is replaced by its input loop. Otherwise a hole or island of diameter under
// about 2 tol could collapse to a chord and vanish, filling the hole or dropping the island
// although points of it lie farther than tol from every other boundary.

#include "camclip/polyline.h"

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/measure.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "geom/arcmath.h"
#include "polyline/polyline_impl.h"
#include "query/locator_impl.h"
#include "core/fpenv.h"

namespace camclip {

namespace detail {

double segmentDistance(Point a, Point b, Point v)
{
    const Point d = sub(b, a), w = sub(v, a);
    const double dd = dot(d, d);
    if (!(dd > 0.0))
        return norm(w);
    const double t = dot(w, d);
    if (t <= 0.0)
        return norm(w);
    if (t >= dd)
        return dist(v, b);
    return std::fabs(cross(d, w)) / norm(d);
}

double segmentMargin(Point a, Point b, Point v)
{
    return 0x1p-48 * (norm(sub(v, a)) + norm(sub(b, a))) + 0x1p-1060;
}

bool withinSegment(Point a, Point b, Point v, double tol)
{
    // On the segment exactly: within every tolerance, 0 included.
    if (same(v, a) || same(v, b))
        return true;
    if (!same(a, b) && orientExact(a, b, v) == 0 &&
        std::fmin(a.x, b.x) <= v.x && v.x <= std::fmax(a.x, b.x) &&
        std::fmin(a.y, b.y) <= v.y && v.y <= std::fmax(a.y, b.y))
        return true;
    return segmentDistance(a, b, v) + segmentMargin(a, b, v) <= tol;
}

} // namespace detail

namespace {

using detail::cross;
using detail::norm;
using detail::same;
using detail::sub;

// The bulge of the arc from a to b through m (fit.cpp states the formula).
double bulgeThrough(Point a, Point m, Point b)
{
    const Point u = sub(a, m), w = sub(b, m);
    const double c = cross(u, w);
    if (c == 0.0)
        return 0.0;
    return -(norm(u) * norm(w) + detail::dot(u, w)) / c;
}

// Step 1: the arcs of segments [first, last] (each an arc, one direction, |bulge| <= 1) as one
// arc, if the merge is within tol of each. Returns the bulge, or 0.
double mergedBulge(const Path& path, std::size_t first, std::size_t last, double tol)
{
    const std::size_t n = path.v.size();
    auto at = [&](std::size_t i) { return path.v[i % n].p; };
    const Point a = at(first), b = at(last + 1);
    if (same(a, b))
        return 0.0;
    // The junction nearest the middle by count of segments.
    const std::size_t mid = first + (last - first + 1) / 2;
    const double bulge = bulgeThrough(a, at(mid), b);
    if (!(std::fabs(bulge) <= 1.0) || bulge == 0.0 || (bulge > 0.0) != (path.v[first].bulge > 0.0))
        return 0.0;
    Point c;
    double r = 0.0;
    detail::arcCentre(a, b, bulge, c, r);
    if (!std::isfinite(c.x) || !std::isfinite(c.y) || !std::isfinite(r))
        return 0.0;
    const double sigma = bulge > 0.0 ? 1.0 : -1.0;
    const Point ca = sub(a, c), cb = sub(b, c);
    Point prev = ca;
    for (std::size_t k = first; k <= last; ++k) {
        const Point s = at(k), e = at(k + 1);
        const Point ce = sub(e, c);
        if (k < last && (sigma * cross(ca, ce) < 0.0 || sigma * cross(ce, cb) < 0.0))
            return 0.0;
        if (sigma * cross(prev, ce) < 0.0)
            return 0.0;
        prev = ce;
        Point ck;
        double rk = 0.0;
        detail::arcCentre(s, e, path.v[k % n].bulge, ck, rk);
        const double dev = norm(sub(ck, c)) + std::fabs(rk - r);
        const double margin = 0x1p-46 * (r + rk + norm(sub(ck, c)));
        if (!(dev + margin <= tol))
            return 0.0;
    }
    return bulge;
}

// Step 1 on the whole path: groups of neighbouring arcs merged (not across the start of a
// closed path). At most 256 arcs to a group, so that the step stays linear.
Path mergeArcs(const Path& path, double tol)
{
    const std::size_t n = path.v.size();
    const std::size_t segs = detail::segCount(path);
    Path out;
    out.closed = path.closed;
    out.v.reserve(n);
    std::size_t i = 0;
    while (i < segs) {
        const Vertex& v = path.v[i];
        std::size_t last = i;
        double bulge = v.bulge;
        if (v.bulge != 0.0 && std::fabs(v.bulge) <= 1.0) {
            while (last + 1 < segs && last + 1 - i < 256) {
                const double nb = path.v[last + 1].bulge;
                if (nb == 0.0 || !(std::fabs(nb) <= 1.0) || (nb > 0.0) != (v.bulge > 0.0))
                    break;
                const double m = mergedBulge(path, i, last + 1, tol);
                if (m == 0.0)
                    break;
                ++last;
                bulge = m;
            }
        }
        Vertex w = v;
        w.bulge = bulge;
        out.v.push_back(w);
        i = last + 1;
    }
    if (!path.closed)
        out.v.push_back(path.v.back());
    return out;
}

// Step 2: RDP on the run of lines from vertex i to vertex j (indices modulo n, j after i),
// marking the vertices it keeps.
void thinRun(const Path& path, std::size_t i, std::size_t j, double tol, KeepOff keepOff,
             std::vector<char>& keep, std::vector<std::pair<std::size_t, std::size_t>>& stack)
{
    const std::size_t n = path.v.size();
    auto at = [&](std::size_t k) { return path.v[k % n].p; };
    stack.clear();
    stack.emplace_back(i, j);
    while (!stack.empty()) {
        const std::size_t s = stack.back().first, e = stack.back().second;
        stack.pop_back();
        if (e - s < 2)
            continue;
        const Point a = at(s), b = at(e);
        std::size_t split = 0;              // 0: none (s < split always holds otherwise)
        double worst = -1.0;
        bool failed = false;
        for (std::size_t k = s + 1; k < e; ++k) {
            const Point v = at(k);
            const bool within = !same(a, b) && detail::withinSegment(a, b, v, tol);
            bool wrongSide = false;
            if (within && keepOff != KeepOff::Neither) {
                const int o = detail::orientExact(a, b, v);
                wrongSide = keepOff == KeepOff::Left ? o < 0 : o > 0;
            }
            if (within && !wrongSide)
                continue;
            const double d = detail::segmentDistance(a, b, v);
            // A vertex out of tol is preferred to one only on the wrong side.
            if (!failed && !within) {
                failed = true;
                worst = -1.0;
            }
            if (failed && within)
                continue;
            if (d > worst) {
                worst = d;
                split = k;
            }
        }
        if (split == 0)
            continue;
        keep[split % n] = 1;
        stack.emplace_back(s, split);
        stack.emplace_back(split, e);
    }
}

Path simplifyPath(const Path& in, double tol, KeepOff keepOff)
{
    const std::size_t segsIn = detail::segCount(in);
    if (segsIn < 2)
        return in;
    const Path path = keepOff == KeepOff::Neither ? mergeArcs(in, tol) : in;
    const std::size_t n = path.v.size();
    const std::size_t segs = detail::segCount(path);
    std::vector<char> keep(n, 0);
    bool anyArc = false;
    for (std::size_t k = 0; k < segs; ++k)
        if (path.v[k].bulge != 0.0) {
            anyArc = true;
            keep[k] = 1;
            keep[(k + 1) % n] = 1;
        }
    if (!path.closed) {
        keep[0] = 1;
        keep[n - 1] = 1;
    } else if (!anyArc) {
        // Two anchors: the smallest vertex and the vertex farthest from it.
        std::size_t lo = 0;
        for (std::size_t k = 1; k < n; ++k)
            if (detail::lexLess(path.v[k].p, path.v[lo].p))
                lo = k;
        std::size_t far = lo;
        double best = -1.0;
        for (std::size_t k = 0; k < n; ++k) {
            const double d = norm(sub(path.v[k].p, path.v[lo].p));
            if (d > best) {
                best = d;
                far = k;
            }
        }
        keep[lo] = 1;
        keep[far] = 1;
    }
    std::vector<std::size_t> anchors;
    for (std::size_t k = 0; k < n; ++k)
        if (keep[k])
            anchors.push_back(k);
    std::vector<std::pair<std::size_t, std::size_t>> stack;
    if (anchors.size() == 1) {
        // A closed path whose vertices are all one point but one: nothing to thin.
        return path;
    }
    const std::size_t runs = path.closed ? anchors.size() : anchors.size() - 1;
    for (std::size_t r = 0; r < runs; ++r) {
        const std::size_t s = anchors[r];
        std::size_t e = r + 1 < anchors.size() ? anchors[r + 1] : anchors[0] + n;
        if (path.v[s].bulge != 0.0)
            continue;                       // an arc: its ends are kept, nothing between
        thinRun(path, s, e, tol, keepOff, keep, stack);
    }
    Path out;
    out.closed = path.closed;
    std::size_t start = 0;
    while (!keep[start])
        ++start;
    for (std::size_t c = 0; c < n; ++c) {
        const std::size_t k = (start + c) % n;
        if (!keep[k])
            continue;
        // The segment from a kept vertex is a chord (bulge 0) or an arc of the path, whose end
        // is the next vertex and kept: the vertex is copied either way.
        out.v.push_back(path.v[k]);
    }
    return out;
}

Region refused(Report* report)
{
    if (report) {
        *report = Report();
        report->status = Status::InvalidInput;
    }
    Region r;
    RegionAccess::setStatus(r, Status::InvalidInput);
    return r;
}

} // namespace

// A path outside the domain (options.h) or a tol outside [0, 2^250] gives the
// empty path.
Path simplify(const Path& path, double tol, KeepOff keepOff)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!detail::distanceInDomain(tol) || !inDomain(path))
        return Path();
    return simplifyPath(path, tol, keepOff);
}

Region simplify(const Region& region, double tol, Bias bias, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!detail::distanceInDomain(tol) || !inDomain(region) || !inDomain(opt))
        return refused(report);
    if (region.empty()) {
        if (report)
            *report = Report();
        return Region();
    }
    const KeepOff side = bias == Bias::Shrink ? KeepOff::Right
                         : bias == Bias::Grow ? KeepOff::Left
                                              : KeepOff::Neither;
    // A loop is never lost by its own simplification: where the simplified
    // form of a loop has no area, the other orientation, or an area that makeRegion would drop as
    // a sliver (|area| <= eps length), the loop is kept as it is. So a hole or an island narrower
    // than 2 tol stays (simplified or whole) instead of being filled or dropped.
    const Box box = region.bounds();
    const double floorEps = minTolerance(box);
    const double eps = opt.eps != 0.0 ? std::fmax(opt.eps, floorEps) : tolerance(box);
    Paths loops;
    loops.reserve(region.size());
    for (const Contour& c : region.contours()) {
        Path s = simplifyPath(c.path, tol, side);
        const double a = area(s);
        const bool lost = !(a != 0.0) || (a > 0.0) != (c.area > 0.0) || std::fabs(a) <= eps * length(s);
        loops.push_back(lost ? c.path : std::move(s));
    }
    if (bias == Bias::Either)
        return makeRegion(loops, FillRule::NonZero, opt, report);
    return boolean(bias == Bias::Shrink ? BoolOp::Intersection : BoolOp::Union, loops,
                   region.paths(), FillRule::NonZero, opt, report);
}

} // namespace camclip
