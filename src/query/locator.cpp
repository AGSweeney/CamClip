// CamClip v1. SPDX-License-Identifier: MIT
//
// Locator: the point queries of query.h on a box tree over the segments
// of a region or a path set, built once. Every answer equals the answer of the plain function
// bit for bit (locator_impl.h says why). The clip forms (sides, within, avoids, clipOpen) are
// the clip module's.

#include <algorithm>
#include <cmath>

#include "core/pathops.h"
#include "query/locator_impl.h"
#include "core/fpenv.h"

namespace camclip {

// A region or path set outside the domain (options.h) gives the Locator of nothing; a
// query point or path outside it gives the answer for nothing, and so does a distance (tol,
// dist, radius) outside [0, 2^250] or a cutoff outside [-2^250, 2^250].
Locator::Locator(const Region& region) : m_impl(new Impl)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    m_impl->isRegion = true;
    if (!inDomain(region)) {
        m_impl->refused = true;
        m_impl->table.build(m_impl->paths);
        return;
    }
    m_impl->region = region;
    m_impl->paths = region.paths();
    m_impl->table.build(m_impl->paths);
}

Locator::Locator(const Paths& paths) : m_impl(new Impl)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(paths)) {
        m_impl->refused = true;
        m_impl->table.build(m_impl->paths);
        return;
    }
    m_impl->paths = paths;
    m_impl->table.build(m_impl->paths);
}

Locator::~Locator()
{
    delete m_impl;
}

Locator::Locator(Locator&& other) noexcept : m_impl(other.m_impl)
{
    other.m_impl = nullptr;
}

Locator& Locator::operator=(Locator&& other) noexcept
{
    if (this != &other) {
        delete m_impl;
        m_impl = other.m_impl;
        other.m_impl = nullptr;
    }
    return *this;
}

Nearest Locator::nearest(Point p, double cutoff) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Nearest none;
    none.distance = HUGE_VAL;
    none.path = -1;
    none.seg = -1;
    if (m_impl == nullptr || !detail::signedScalarInDomain(cutoff) || !inDomain(p))
        return none;
    const detail::SegTable& t = m_impl->table;
    const detail::BoxTree::Hit hit = t.tree.nearest(p, cutoff, [&](std::int32_t item) {
        return detail::distanceTo(t.seg[static_cast<std::size_t>(item)], p);
    });
    if (hit.item < 0)
        return none;
    return detail::nearestOn(t.seg[static_cast<std::size_t>(hit.item)], p);
}

bool Locator::anyCloser(Point p, double dist) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (m_impl == nullptr || !detail::distanceInDomain(dist) || !inDomain(p))
        return false;
    const detail::SegTable& t = m_impl->table;
    return t.tree.anyCloser(p, dist, -1, [&](std::int32_t item) {
        return detail::distanceTo(t.seg[static_cast<std::size_t>(item)], p);
    });
}

double Locator::distance(const Path& path) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (m_impl == nullptr || !inDomain(path))
        return HUGE_VAL;
    return detail::gapToPath(m_impl->table, path);
}

std::vector<int> Locator::pathsWithin(Point p, double radius) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::vector<int> out;
    if (m_impl == nullptr || !detail::distanceInDomain(radius) || !inDomain(p))
        return out;
    const detail::SegTable& t = m_impl->table;
    std::vector<char> hit(m_impl->paths.size(), 0);
    t.tree.overlaps(detail::nearBox(p, radius), [&](std::int32_t item) {
        const detail::QuerySeg& s = t.seg[static_cast<std::size_t>(item)];
        const std::size_t path = static_cast<std::size_t>(s.path);
        if (hit[path] == 0 && detail::distanceTo(s, p) <= radius)
            hit[path] = 1;
    });
    for (std::size_t i = 0; i < hit.size(); ++i)
        if (hit[i] != 0)
            out.push_back(static_cast<int>(i));
    return out;
}

Location Locator::locate(Point p, double tol) const
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (m_impl == nullptr || !detail::distanceInDomain(tol) || !inDomain(p))
        return Location::Outside;
    const detail::SegTable& t = m_impl->table;
    const bool near = !t.tree.overlaps(detail::nearBox(p, tol), [&](std::int32_t item) {
        return !(detail::distanceTo(t.seg[static_cast<std::size_t>(item)], p) <= tol);
    });
    if (near)
        return Location::OnBoundary;
    int winding = 0;
    t.tree.column(p.x, [&](std::int32_t item) {
        const std::size_t i = static_cast<std::size_t>(item);
        if (t.seg[i].closed)
            winding += detail::windingOf(t.seg[i], t.box[i], p);
    });
    // A region holds the points of winding number 1 (I3); a path set,
    // those of any winding number but 0.
    if (m_impl->isRegion)
        return winding == 1 ? Location::Inside : Location::Outside;
    return winding != 0 ? Location::Inside : Location::Outside;
}

} // namespace camclip
