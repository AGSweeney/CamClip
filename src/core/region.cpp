// CamClip v1. SPDX-License-Identifier: MIT
//
// Region: the stored tree of loops, its accessors, and the operations
// that keep its invariants without an arrangement (similarity transforms, dropSmall).

#include "camclip/region.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "core/pathops.h"
#include "core/region_access.h"
#include "geom/arcmath.h"

namespace camclip {

// ------------------------------------------------------------------------------ Region

// One exact sum of the area terms of every loop, rounded once: an outer
// loop and a hole that nearly cancel keep the digits that the rounded Contour::area of each
// has already lost.
double Region::area() const
{
    std::vector<const Path*> loops;
    loops.reserve(m_contours.size());
    for (const Contour& c : m_contours)
        loops.push_back(&c.path);
    return detail::loopsArea(loops.data(), loops.size());
}

Box Region::bounds() const
{
    Box box;
    for (const Contour& c : m_contours)
        detail::extendBox(box, c.bounds);
    return box;
}

Paths Region::paths() const
{
    Paths out;
    out.reserve(m_contours.size());
    for (const Contour& c : m_contours)
        out.push_back(c.path);
    return out;
}

std::size_t Region::segmentCount() const
{
    std::size_t total = 0;
    for (const Contour& c : m_contours)
        total += c.path.segmentCount();
    return total;
}

std::vector<int> Region::children(int contour) const
{
    std::vector<int> out;
    for (std::size_t i = 0; i < m_contours.size(); ++i)
        if (m_contours[i].parent == contour)
            out.push_back(static_cast<int>(i));
    return out;
}

std::vector<int> Region::outerContours() const
{
    std::vector<int> out;
    for (std::size_t i = 0; i < m_contours.size(); ++i)
        if (!m_contours[i].isHole())
            out.push_back(static_cast<int>(i));
    return out;
}

Region Region::component(int outerContour) const
{
    Region out;
    out.m_eps = m_eps;
    out.m_ownEps = m_ownEps;
    out.m_status = m_status;
    if (outerContour < 0 || static_cast<std::size_t>(outerContour) >= m_contours.size() ||
        m_contours[static_cast<std::size_t>(outerContour)].isHole())
        return out;
    Contour root = m_contours[static_cast<std::size_t>(outerContour)];
    root.parent = -1;
    root.depth = 0;
    out.m_contours.push_back(root);
    for (const Contour& c : m_contours) {
        if (c.parent != outerContour)
            continue;
        Contour hole = c;
        hole.parent = 0;
        hole.depth = 1;
        out.m_contours.push_back(hole);
    }
    return out;
}

// The contours are in pre-order, so a subtree is the run that starts at its root and ends
// before the next contour that is not deeper than the root. A subtree whose root is a hole is
// returned as the space of that hole: every loop reversed, so that the invariants hold.
Region Region::subtree(int contour) const
{
    Region out;
    out.m_eps = m_eps;
    out.m_ownEps = m_ownEps;
    out.m_status = m_status;
    if (contour < 0 || static_cast<std::size_t>(contour) >= m_contours.size())
        return out;
    const std::size_t first = static_cast<std::size_t>(contour);
    const int rootDepth = m_contours[first].depth;
    const bool flip = (rootDepth & 1) != 0;
    for (std::size_t i = first; i < m_contours.size(); ++i) {
        if (i > first && m_contours[i].depth <= rootDepth)
            break;
        Contour c = m_contours[i];
        c.parent = i == first ? -1 : c.parent - contour;
        c.depth -= rootDepth;
        if (flip) {
            c.path = detail::reversedPath(c.path);
            c.area = detail::pathArea(c.path);   // measured again, so that it is that of the path
            c.bounds = detail::pathBoundsExact(c.path);
        }
        out.m_contours.push_back(c);
    }
    return out;
}

// ------------------------------------------------------------------------ RegionAccess

Region RegionAccess::adopt(std::vector<Contour> contours, double eps, Status status)
{
    Region out;
    out.m_contours = std::move(contours);
    out.m_eps = eps;
    out.m_ownEps = eps;
    out.m_status = status;
    return out;
}

namespace {

// Depth of every contour from its parent; false if the parents do not form a forest.
bool depthsFromParents(std::vector<Contour>& contours)
{
    const std::size_t n = contours.size();
    for (std::size_t i = 0; i < n; ++i) {
        const int p = contours[i].parent;
        if (p < -1 || p >= static_cast<int>(n) || p == static_cast<int>(i))
            return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        int depth = 0;
        int at = contours[i].parent;
        while (at >= 0) {
            ++depth;
            if (static_cast<std::size_t>(depth) > n)
                return false;                    // a cycle
            at = contours[static_cast<std::size_t>(at)].parent;
        }
        contours[i].depth = depth;
    }
    return true;
}

bool finishContours(std::vector<Contour>& contours, const std::vector<std::uint8_t>* known = nullptr)
{
    if (!depthsFromParents(contours))
        return false;
    const std::size_t n = contours.size();
    // A full circle that another loop touches at one of its two vertices keeps them: split at its
    // leftmost and rightmost points it would no longer hold the touching point, and its new halves
    // through rounded points could cross the other loop beside it (I1). The
    // touching is decided on the loops as given, before any is split.
    std::vector<const Path*> loops(n);
    for (std::size_t i = 0; i < n; ++i)
        loops[i] = &contours[i].path;
    std::vector<std::uint8_t> touching;
    detail::circlesTouchingOthers(loops.data(), n, touching);
    for (std::size_t i = 0; i < n; ++i) {
        Contour& c = contours[i];
        if (!c.path.closed || c.path.v.size() < 2)
            return false;
        // The orientation is the sign of the exact area (pathOrientation): the area itself
        // can be below the doubles (a loop under about 2^-540 across, or 1e-30 by 1e-300) and
        // would turn such an outer loop clockwise.
        const bool wantCcw = (c.depth & 1) == 0;
        if (known && (*known)[i] != RegionAccess::Nothing) {
            if ((*known)[i] == RegionAccess::Measured)
                c.path = detail::canonicalLoop(c.path, touching[i] == 0);
            continue;
        }
        // The sum is exact but for the arcs' terms, each a function of its arc as it runs: started
        // elsewhere, the loop has the same area. One that is turned, or a circle that is split
        // elsewhere, is measured again (the term of an arc the other way can differ in its last bit).
        int orientation = 0;
        bool turned = false;
        c.area = detail::pathAreaSigned(c.path, orientation);
        if ((orientation > 0) != wantCcw) {
            c.path = detail::reversedPath(c.path);
            turned = true;
        }
        c.path = detail::canonicalLoop(c.path, touching[i] == 0);
        if (turned || c.path.v.size() == 2)
            c.area = detail::pathArea(c.path);
        c.bounds = detail::pathBoundsExact(c.path);
    }

    // Pre-order; siblings by start vertex, then by the order they came in.
    std::vector<std::vector<int>> kids(n + 1);   // kids[0] is the top level
    for (std::size_t i = 0; i < n; ++i)
        kids[static_cast<std::size_t>(contours[i].parent + 1)].push_back(static_cast<int>(i));
    for (std::vector<int>& list : kids) {
        std::stable_sort(list.begin(), list.end(), [&](int a, int b) {
            return detail::lexLess(contours[static_cast<std::size_t>(a)].path.v[0].p,
                                   contours[static_cast<std::size_t>(b)].path.v[0].p);
        });
    }
    std::vector<int> order;
    order.reserve(n);
    std::vector<int> stack(kids[0].rbegin(), kids[0].rend());
    while (!stack.empty()) {
        const int at = stack.back();
        stack.pop_back();
        order.push_back(at);
        const std::vector<int>& list = kids[static_cast<std::size_t>(at + 1)];
        stack.insert(stack.end(), list.rbegin(), list.rend());
    }
    std::vector<int> place(n, -1);
    for (std::size_t i = 0; i < n; ++i)
        place[static_cast<std::size_t>(order[i])] = static_cast<int>(i);
    std::vector<Contour> sorted;
    sorted.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        Contour c = std::move(contours[static_cast<std::size_t>(order[i])]);
        if (c.parent >= 0)
            c.parent = place[static_cast<std::size_t>(c.parent)];
        sorted.push_back(std::move(c));
    }
    contours.swap(sorted);
    return true;
}

} // namespace

// assemble() and finish() are the library's own way into a region and do not apply the input
// domain: an operation may build a region a little beyond it from its own computed points (the
// padded window of boundsInWindow). The public functions refuse such a region on input, and the
// public transforms refuse a result outside the domain (transformed below).
void RegionAccess::finish(Region& region, const std::vector<std::uint8_t>* known)
{
    if (!finishContours(region.m_contours, known)) {
        region.m_contours.clear();
        region.m_status = Status::InvalidInput;
    }
}

Region RegionAccess::assemble(const Paths& loops, const std::vector<int>& parent, double eps,
                              Status status)
{
    Region out;
    out.m_eps = eps;
    out.m_ownEps = eps;
    out.m_status = status;
    if (parent.size() != loops.size()) {
        out.m_status = Status::InvalidInput;
        return out;
    }
    out.m_contours.resize(loops.size());
    for (std::size_t i = 0; i < loops.size(); ++i) {
        out.m_contours[i].path = loops[i];
        out.m_contours[i].parent = parent[i];
    }
    finish(out);
    return out;
}

// -------------------------------------------------------------------- free functions

namespace {

// The scale |a + i b| of a similarity. The a and b of a rotation are the rounded cosine and
// sine, so the scale comes out as 1 - 2^-53 or 1 + 2^-52 for most angles, and a tolerance
// that is a power of two (4.1) would stop being one. A scale within 2^-50 of a power of two
// is taken as that power of two: the difference is far below anything a tolerance decides,
// and a power-of-two tolerance stays one under every rotation and power-of-two scaling.
double similarityScale(const Transform& t)
{
    // |a + i b| as norm() forms it: sqrt(a^2 + b^2) bit for bit while the squares are normal,
    // scaled by a power of two beyond, so that a scale of 2^+-600 is not infinite or 0
    // (G14 for regions over the whole range).
    const double factor = detail::norm(detail::pt(t.a, t.b));
    if (!(factor > 0.0) || !std::isfinite(factor))
        return factor;
    int e = 0;
    const double m = std::frexp(factor, &e);    // factor = m 2^e, m in [1/2, 1)
    if (std::fabs(m - 0.5) <= 0x1p-51)
        return std::ldexp(0.5, e);
    if (1.0 - m <= 0x1p-50)
        return std::ldexp(1.0, e);
    return factor;
}

} // namespace

Region transformed(const Region& region, const Transform& t)
{
    Region out;
    const double factor = similarityScale(t);
    // From the region's own tolerance, not the one raised by an earlier move (below): a region
    // moved far and back has the tolerance it had (G14).
    RegionAccess::setTolerance(out, RegionAccess::ownTolerance(region) * factor);
    if (!(factor > 0.0) || !std::isfinite(factor) || !std::isfinite(t.tx) ||
        !std::isfinite(t.ty) || !inDomain(region)) {
        RegionAccess::setStatus(out, Status::InvalidInput);
        return out;
    }
    RegionAccess::setStatus(out, region.status());
    std::vector<Contour>& contours = RegionAccess::contours(out);
    contours = region.contours();
    for (Contour& c : contours) {
        c.path = detail::transformedPath(c.path, t);
        if (t.mirror)
            c.path = detail::reversedPath(c.path);           // a mirror image runs the other way
    }
    RegionAccess::finish(out);
    // A result outside the input domain is refused. The stored loops are checked: the
    // split of a full circle at its leftmost and rightmost points adds vertices at the edge of
    // the box, which can lie beyond 2^250 where the given ones do not.
    if (!detail::contoursInDomain(RegionAccess::contours(out), true)) {
        RegionAccess::contours(out).clear();
        RegionAccess::setStatus(out, Status::InvalidInput);
        return out;
    }
    // A region moved far from the origin keeps no tolerance under the floor of its new place
    // (options.h): the doubles there hold no finer position. Power-of-two scaling scales the
    // floor exactly, so it commutes with this (G14); near the origin the floor is eps / 16 and
    // changes nothing. The own tolerance is kept for the next transform.
    const double floor = minTolerance(out.bounds());
    if (out.tolerance() > 0.0 && out.tolerance() < floor)
        RegionAccess::raiseTolerance(out, floor);
    return out;
}

Region translated(const Region& region, double dx, double dy)
{
    return transformed(region, Transform::translate(dx, dy));
}

Region dropSmall(const Region& region, double minArea)
{
    if (!std::isfinite(minArea) || !inDomain(region)) {
        Region refused;
        RegionAccess::setStatus(refused, Status::InvalidInput);
        return refused;
    }
    const std::vector<Contour>& in = region.contours();
    const std::size_t n = in.size();
    // A contour goes if it is under minArea or if its parent goes; parents come first.
    std::vector<int> place(n, -1);
    std::vector<Contour> kept;
    for (std::size_t i = 0; i < n; ++i) {
        const Contour& c = in[i];
        if (std::fabs(c.area) < minArea)
            continue;
        if (c.parent >= 0 && place[static_cast<std::size_t>(c.parent)] < 0)
            continue;
        Contour copy = c;
        if (c.parent >= 0)
            copy.parent = place[static_cast<std::size_t>(c.parent)];
        place[i] = static_cast<int>(kept.size());
        kept.push_back(copy);
    }
    // What is kept can be smaller than the floor of the domain (a small loop kept, a large one
    // of less area dropped): then refused as a transform out of the domain is.
    if (!detail::contoursInDomain(kept, true)) {
        Region refused;
        RegionAccess::setStatus(refused, Status::InvalidInput);
        return refused;
    }
    Region out = RegionAccess::adopt(std::move(kept), RegionAccess::ownTolerance(region), region.status());
    RegionAccess::raiseTolerance(out, region.tolerance());
    return out;
}

} // namespace camclip
