// CamClip v1. SPDX-License-Identifier: MIT
//
// Path builders, the centre form (arcTo, arcOf), shapes, reversal, stamping, and the input
// normalisation (the input rules).

#include "camclip/types.h"

#include <algorithm>
#include <cmath>
#include <new>
#include <utility>

#include "camclip/options.h"
#include "core/pathops.h"
#include "geom/arcmath.h"
#include "geom/chords.h"

namespace camclip {

using detail::pt;
using detail::same;

// ---------------------------------------------------------------------------------- Path

std::size_t Path::segmentCount() const
{
    return detail::segCount(*this);
}

bool Path::isArc(std::size_t seg) const
{
    return v[seg].bulge != 0.0;
}

Point Path::start(std::size_t seg) const
{
    return v[seg].p;
}

Point Path::end(std::size_t seg) const
{
    const std::size_t n = v.size();
    return v[seg + 1 < n ? seg + 1 : (closed ? 0 : seg)].p;
}

Path& Path::moveTo(Point p)
{
    v.clear();
    closed = false;
    Vertex vx;
    vx.p = p;
    v.push_back(vx);
    return *this;
}

Path& Path::lineTo(Point end, Tag tag)
{
    return bulgeTo(end, 0.0, tag);
}

Path& Path::bulgeTo(Point end, double bulge, Tag tag)
{
    if (v.empty())
        return moveTo(end);
    v.back().bulge = bulge;
    v.back().tag = tag;
    Vertex vx;
    vx.p = end;
    v.push_back(vx);
    return *this;
}

Path& Path::arcTo(Point end, Point centre, bool clockwise, Tag tag, double* mismatch)
{
    if (mismatch)
        *mismatch = 0.0;
    if (v.empty())
        return moveTo(end);
    const Point from = v.back().p;
    if (same(from, end)) {
        // A full circle: two half arcs through the point opposite the current one.
        const Point opposite = pt(centre.x + (centre.x - from.x), centre.y + (centre.y - from.y));
        if (same(opposite, from))
            return *this;                        // the centre is the point: nothing to draw
        const double half = clockwise ? -1.0 : 1.0;
        bulgeTo(opposite, half, tag);
        return bulgeTo(end, half, tag);
    }
    return bulgeTo(end, detail::bulgeOfCentre(from, end, centre, clockwise, mismatch), tag);
}

Path& Path::close()
{
    if (v.size() > 1 && same(v.back().p, v.front().p))
        v.pop_back();
    closed = true;
    return *this;
}

// --------------------------------------------------------------------------------- arcOf

bool arcOf(const Path& path, std::size_t seg, ArcInfo& out)
{
    if (seg >= path.segmentCount())
        return false;
    const detail::Seg s = detail::segOf(path, seg);
    if (s.bulge == 0.0 || same(s.a, s.b) || !detail::segmentInDomain(s.a, s.b, s.bulge))
        return false;
    out.start = s.a;
    out.end = s.b;
    detail::arcCentre(s.a, s.b, s.bulge, out.centre, out.radius);
    out.startAngle = std::atan2(s.a.y - out.centre.y, s.a.x - out.centre.x);
    out.sweep = detail::sweepOfBulge(s.bulge);
    return true;
}

// -------------------------------------------------------------------------------- shapes

namespace {

Vertex vertexOf(Point p, double bulge, const Tag& tag)
{
    Vertex vx;
    vx.p = p;
    vx.bulge = bulge;
    vx.tag = tag;
    return vx;
}

} // namespace

Path circle(Point centre, double radius, Tag tag)
{
    Path p;
    if (!(radius > 0.0))
        return p;
    p.closed = true;
    p.v.push_back(vertexOf(pt(centre.x - radius, centre.y), 1.0, tag));
    p.v.push_back(vertexOf(pt(centre.x + radius, centre.y), 1.0, tag));
    return p;
}

Path rect(double xmin, double ymin, double xmax, double ymax)
{
    Path p;
    p.closed = true;
    const Tag tag;
    p.v.push_back(vertexOf(pt(xmin, ymin), 0.0, tag));
    p.v.push_back(vertexOf(pt(xmax, ymin), 0.0, tag));
    p.v.push_back(vertexOf(pt(xmax, ymax), 0.0, tag));
    p.v.push_back(vertexOf(pt(xmin, ymax), 0.0, tag));
    return p;
}

Path roundedRect(Point centre, double halfX, double halfY, double cornerRadius, double rotation)
{
    Path p;
    if (!(halfX > 0.0) || !(halfY > 0.0))
        return p;
    double r = cornerRadius;
    if (!(r > 0.0))
        r = 0.0;
    if (r > halfX) r = halfX;
    if (r > halfY) r = halfY;
    const Tag tag;
    p.closed = true;
    if (r == 0.0) {
        p.v.push_back(vertexOf(pt(-halfX, -halfY), 0.0, tag));
        p.v.push_back(vertexOf(pt(halfX, -halfY), 0.0, tag));
        p.v.push_back(vertexOf(pt(halfX, halfY), 0.0, tag));
        p.v.push_back(vertexOf(pt(-halfX, halfY), 0.0, tag));
    } else {
        const double quarter = 0.41421356237309504880;       // tan(pi / 8)
        const double ix = halfX - r, iy = halfY - r;         // exactly 0 for a side with no line
        // A side with no line has one vertex: the start of its corner arc.
        if (ix > 0.0)
            p.v.push_back(vertexOf(pt(-ix, -halfY), 0.0, tag));
        p.v.push_back(vertexOf(pt(ix, -halfY), quarter, tag));
        if (iy > 0.0)
            p.v.push_back(vertexOf(pt(halfX, -iy), 0.0, tag));
        p.v.push_back(vertexOf(pt(halfX, iy), quarter, tag));
        if (ix > 0.0)
            p.v.push_back(vertexOf(pt(ix, halfY), 0.0, tag));
        p.v.push_back(vertexOf(pt(-ix, halfY), quarter, tag));
        if (iy > 0.0)
            p.v.push_back(vertexOf(pt(-halfX, iy), 0.0, tag));
        p.v.push_back(vertexOf(pt(-halfX, -iy), quarter, tag));
    }
    return transformed(p, [&] {
        Transform t = Transform::rotate(rotation);
        t.tx = centre.x;
        t.ty = centre.y;
        return t;
    }());
}

Path polyline(const std::vector<Point>& points, bool closed)
{
    Path p;
    const Tag tag;
    p.v.reserve(points.size());
    for (const Point& q : points)
        p.v.push_back(vertexOf(q, 0.0, tag));
    if (closed)
        p.close();
    return p;
}

// ------------------------------------------------------------------- reversed, stamped

namespace detail {

Path reversedPath(const Path& path)
{
    Path out;
    out.closed = path.closed;
    const std::size_t n = path.v.size();
    out.v.resize(n);
    if (n == 0)
        return out;
    if (path.closed) {
        // The start stays: new vertex j is old vertex (n - j) mod n, and new segment j is the
        // old segment n - 1 - j backwards.
        for (std::size_t j = 0; j < n; ++j) {
            const Vertex& from = path.v[(n - j) % n];
            const Vertex& seg = path.v[n - 1 - j];
            out.v[j] = vertexOf(from.p, -seg.bulge, seg.tag);
        }
    } else {
        // New vertex j is old vertex n - 1 - j, and new segment j is old segment n - 2 - j.
        for (std::size_t j = 0; j + 1 < n; ++j) {
            const Vertex& from = path.v[n - 1 - j];
            const Vertex& seg = path.v[n - 2 - j];
            out.v[j] = vertexOf(from.p, -seg.bulge, seg.tag);
        }
        out.v[n - 1] = vertexOf(path.v[0].p, 0.0, Tag());
    }
    return out;
}

} // namespace detail

Path reversed(const Path& path)
{
    return inDomain(path) ? detail::reversedPath(path) : Path();
}

Path stamped(const Path& path, std::int32_t pathId)
{
    if (!inDomain(path))
        return Path();
    Path out = path;
    for (std::size_t i = 0; i < out.v.size(); ++i) {
        out.v[i].tag.path = pathId;
        out.v[i].tag.seg = static_cast<std::int32_t>(i);
    }
    return out;
}

// --------------------------------------------------------------------------- splitArcs

Path splitArcs(const Path& path, double maxSweep)
{
    if (!std::isfinite(maxSweep) || !inDomain(path))       // NaN and the infinities
        return Path();
    if (!(maxSweep > 0.0))
        return path;
    Path out;
    out.closed = path.closed;
    const std::size_t n = path.v.size();
    const std::size_t count = path.segmentCount();
    // The whole output is counted and reserved first: a count that cannot be stored
    // fails at once, before any arc is split, rather than after the vertices that fit.
    double total = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const Vertex& vx = path.v[i];
        const double sweep = i < count ? std::fabs(detail::sweepOfBulge(vx.bulge)) : 0.0;
        if (i >= count || vx.bulge == 0.0 || same(vx.p, path.end(i)) || !(sweep > maxSweep))
            total += 1.0;
        else
            total += std::fmax(2.0, std::ceil(sweep / maxSweep));
    }
    if (!(total < static_cast<double>(out.v.max_size() / 2)))
        throw std::bad_alloc();
    out.v.reserve(static_cast<std::size_t>(total));
    for (std::size_t i = 0; i < n; ++i) {
        const Vertex& vx = path.v[i];
        if (i >= count) {
            out.v.push_back(vx);                 // the last vertex of an open path
            continue;
        }
        const Point b = path.end(i);
        const double sweep = std::fabs(detail::sweepOfBulge(vx.bulge));
        if (vx.bulge == 0.0 || same(vx.p, b) || !(sweep > maxSweep)) {
            out.v.push_back(vx);
            continue;
        }
        // The promise is "no arc over maxSweep", so the count is not capped: a count that
        // cannot be stored is an allocation failure (7.1: the only reason to throw), raised
        // before anything is allocated.
        const double quotient = std::ceil(sweep / maxSweep);
        if (!(quotient < static_cast<double>(out.v.max_size() / 2)))
            throw std::bad_alloc();
        std::size_t parts = static_cast<std::size_t>(quotient);
        if (parts < 2)
            parts = 2;
        double part = detail::partBulge(vx.bulge, 1.0 / static_cast<double>(parts));
        while (std::fabs(detail::sweepOfBulge(part)) > maxSweep) {
            // The sweep of the part, measured back through atan, is over maxSweep: the rounding
            // of the quotient, or of tan and atan (each within a few units: an exact quotient,
            // a half circle in quarters, measured one unit over in Apple's libm). The bulge one
            // unit toward 0 at a time, at most 4 (each about a unit of the sweep for a bulge of
            // at most 1): a part within 4 units of the exact one, so its points and the parts'
            // sum stay within the rounding; else one part more.
            double nudged = part;
            for (int k = 0; k < 4 && std::fabs(detail::sweepOfBulge(nudged)) > maxSweep; ++k)
                nudged = std::nextafter(nudged, 0.0);
            if (!(std::fabs(detail::sweepOfBulge(nudged)) > maxSweep)) {
                part = nudged;
                break;
            }
            ++parts;                             // the rounding of the quotient
            part = detail::partBulge(vx.bulge, 1.0 / static_cast<double>(parts));
        }
        for (std::size_t k = 0; k < parts; ++k) {
            const Point q = k == 0 ? vx.p
                                   : detail::pointOnSeg(vx.p, b, vx.bulge,
                                                        static_cast<double>(k) /
                                                            static_cast<double>(parts));
            out.v.push_back(vertexOf(q, part, vx.tag));
        }
    }
    return out;
}

// -------------------------------------------------------------------------- normalized

namespace detail {

bool sameTag(const Tag& a, const Tag& b)
{
    return a.path == b.path && a.seg == b.seg && a.user == b.user && a.kind == b.kind &&
           a.flags == b.flags && a.reserved == b.reserved;
}

bool aboveRadiusCap(Point a, Point b, double bulge, double eps, double tol, std::size_t& chords)
{
    double radius = arcRadius(a, b, bulge);
    int shift = 0;
    // A radius beyond the doubles: the chord over the curvature, with the chord of a and b
    // finite (at most 2^1025) and the bulge at least 2^-1074, is below 2^2100. Scaling the ends
    // by a power of two is exact (a coordinate that becomes subnormal loses only what is far
    // below the chord, which is at least 2^-50 here), and the radius scales with them.
    while (!(radius < HUGE_VAL) && shift < 2240) {
        shift += 64;
        radius = arcRadius(pt(std::ldexp(a.x, -shift), std::ldexp(a.y, -shift)),
                           pt(std::ldexp(b.x, -shift), std::ldexp(b.y, -shift)), bulge);
    }
    // At shift 0 this is radiusCap(eps) bit for bit (a product by 2^44); beyond, a cap of 0
    // (eps 2^(44 - s) under the doubles) is rightly below every radius.
    const double cap = shift == 0 ? radiusCap(eps) : std::ldexp(eps, 44 - shift);
    if (!(radius > cap))
        return false;
    chords = insideChordCount(radius, std::fabs(sweepOfBulge(bulge)), shift == 0 ? tol : std::ldexp(tol, -shift));
    return true;
}

Status normalizePath(const Path& in, double eps, Path& out, int* chordedArcs, double* epsUsed)
{
    std::vector<camclip::Vertex> w, k;
    return normalizePath(in, eps, out, chordedArcs, epsUsed, w, k);
}

Status normalizePath(const Path& in, double eps, Path& out, int* chordedArcs, double* epsUsed,
                     std::vector<camclip::Vertex>& w, std::vector<camclip::Vertex>& k)
{
    w.clear();
    k.clear();
    out.v.clear();
    out.closed = in.closed;
    if (chordedArcs)
        *chordedArcs = 0;
    if (epsUsed)
        *epsUsed = eps > 0.0 ? eps : 0.0;
    const std::size_t n = in.v.size();
    const std::size_t count = segCount(in);
    for (std::size_t i = 0; i < n; ++i) {
        if (!finite(in.v[i].p))
            return Status::InvalidInput;
        if (i < count && !std::isfinite(in.v[i].bulge))
            return Status::InvalidInput;
    }
    if (n == 0)
        return Status::Ok;
    // 4.1: an eps under the floor M 2^-36 of the work box is raised to it. Below it rounding
    // is no longer small against eps, and the radius cap eps 2^44 would fall under ordinary
    // radii, chording every arc into of the order of sqrt(r / eps) pieces.
    const Box box = pathBounds(in);
    if (!(eps > 0.0))
        eps = tolerance(box);
    else {
        const double floor = minTolerance(box);
        if (eps < floor)
            eps = floor;
    }
    if (epsUsed)
        *epsUsed = eps;
    const double weld = 0.5 * eps;

    // Arcs over half a turn become two equal arcs. Their common point is the apex; where it is
    // beyond the doubles (finite ends and bulge, the sagitta |bulge| c / 2 above DBL_MAX) the
    // arc has no strict form of finite coordinates, and the input is refused as a non-finite
    // one is. Going on would hand an infinite vertex to the cap and
    // the chord count below.
    w.reserve(n + 4);
    for (std::size_t i = 0; i < n; ++i) {
        camclip::Vertex vx = in.v[i];
        if (i >= count) {
            vx.bulge = 0.0;                      // the last vertex of an open path
            w.push_back(vx);
            continue;
        }
        const Point b = in.v[i + 1 < n ? i + 1 : 0].p;
        if (std::fabs(vx.bulge) > 1.0 && !same(vx.p, b)) {
            const Point apex = arcApex(vx.p, b, vx.bulge);
            if (!finite(apex)) {
                w.clear();
                return Status::InvalidInput;
            }
            vx.bulge = halfBulge(vx.bulge);
            w.push_back(vx);
            vx.p = apex;
            w.push_back(vx);
        } else {
            w.push_back(vx);
        }
    }

    // Segments with a chord of eps / 2 or less are removed. Each vertex is compared with
    // the last vertex kept, so a run of short steps cannot drag a point along.
    k.reserve(w.size());
    k.push_back(w[0]);
    for (std::size_t i = 1; i < w.size(); ++i) {
        if (dist(k.back().p, w[i].p) <= weld) {
            k.back().bulge = w[i].bulge;         // the kept vertex starts the next segment
            k.back().tag = w[i].tag;
        } else {
            k.push_back(w[i]);
        }
    }
    if (in.closed) {
        while (k.size() > 1 && dist(k.back().p, k.front().p) <= weld)
            k.pop_back();                        // the segment before it now ends at the start
    }
    if (k.size() < 2) {
        out.v.clear();
        return Status::Ok;                       // no segment is left
    }

    // Flat arcs become lines; arcs above the radius cap become chords.
    const std::size_t m = k.size();
    const std::size_t segs = in.closed ? m : m - 1;
    out.v.reserve(m);
    for (std::size_t i = 0; i < m; ++i) {
        camclip::Vertex vx = k[i];
        if (i >= segs) {
            out.v.push_back(vx);
            continue;
        }
        const Point b = k[i + 1 < m ? i + 1 : 0].p;
        if (vx.bulge != 0.0 && arcSagitta(vx.p, b, vx.bulge) < eps)
            vx.bulge = 0.0;
        if (vx.bulge != 0.0 && eps > 0.0) {
            std::size_t parts = 0;
            if (aboveRadiusCap(vx.p, b, vx.bulge, eps, weld, parts)) {
                const Point a = vx.p;
                const double bulge = vx.bulge;
                vx.bulge = 0.0;
                for (std::size_t j = 0; j < parts; ++j) {
                    if (j > 0)
                        vx.p = pointOnSeg(a, b, bulge, static_cast<double>(j) /
                                                           static_cast<double>(parts));
                    out.v.push_back(vx);
                }
                if (chordedArcs)
                    ++*chordedArcs;
                continue;
            }
        }
        out.v.push_back(vx);
    }
    return Status::Ok;
}

Path rotatedToVertex(const Path& closedPath, std::size_t first)
{
    Path out;
    out.closed = closedPath.closed;
    const std::size_t n = closedPath.v.size();
    out.v.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        out.v.push_back(closedPath.v[(first + i) % n]);
    return out;
}

bool isUnsplitCircle(const Path& closedPath)
{
    if (closedPath.v.size() != 2)
        return false;
    const camclip::Vertex& v0 = closedPath.v[0];
    const camclip::Vertex& v1 = closedPath.v[1];
    return std::fabs(v0.bulge) == 1.0 && v0.bulge == v1.bulge && sameTag(v0.tag, v1.tag) && v0.p.y != v1.p.y;
}

void circlesTouchingOthers(const Path* const* loops, std::size_t count, std::vector<std::uint8_t>& touching)
{
    touching.assign(count, 0);
    // The vertices of the circles that canonicalLoop would split again, with their loop.
    std::vector<std::pair<Point, std::size_t>> cand;
    for (std::size_t i = 0; i < count; ++i)
        if (isUnsplitCircle(*loops[i]))
            for (const camclip::Vertex& v : loops[i]->v)
                cand.emplace_back(v.p, i);
    if (cand.empty())
        return;
    auto less = [](const std::pair<Point, std::size_t>& a, const std::pair<Point, std::size_t>& b) {
        return lexLess(a.first, b.first);
    };
    std::sort(cand.begin(), cand.end(), less);
    // Every vertex of every loop against them: equal points of two different loops.
    for (std::size_t j = 0; j < count; ++j)
        for (const camclip::Vertex& v : loops[j]->v) {
            const std::pair<Point, std::size_t> key(v.p, 0);
            for (auto it = std::lower_bound(cand.begin(), cand.end(), key, less);
                 it != cand.end() && same(it->first, v.p); ++it)
                if (it->second != j)
                    touching[it->second] = 1;
        }
}

Path canonicalLoop(const Path& closedPath, bool splitCircle)
{
    const std::size_t n = closedPath.v.size();
    if (n == 0)
        return closedPath;
    if (splitCircle && isUnsplitCircle(closedPath)) {
        // A full circle whose halves do not meet at its leftmost and rightmost points.
        const camclip::Vertex& v0 = closedPath.v[0];
        const camclip::Vertex& v1 = closedPath.v[1];
        const double cx = 0.5 * (v0.p.x + v1.p.x), cy = 0.5 * (v0.p.y + v1.p.y);
        const double r = 0.5 * dist(v0.p, v1.p);
        Path out = closedPath;
        out.v[0].p = pt(cx - r, cy);
        out.v[1].p = pt(cx + r, cy);
        return out;
    }
    std::size_t first = 0;
    for (std::size_t i = 1; i < n; ++i)
        if (lexLess(closedPath.v[i].p, closedPath.v[first].p))
            first = i;
    return first == 0 ? closedPath : rotatedToVertex(closedPath, first);
}

} // namespace detail

Path normalized(const Path& path, double eps)
{
    Path out;
    Options opt;
    opt.eps = eps;
    if (!inDomain(path) || !inDomain(opt))
        return out;
    if (detail::normalizePath(path, eps, out) != Status::Ok)
        out.v.clear();
    return out;
}

} // namespace camclip
