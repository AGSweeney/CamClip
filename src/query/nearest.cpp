// CamClip v1. SPDX-License-Identifier: MIT
//
// Nearest point and distance from a point to a path or to the boundary of a region (design
// section 6.9), exact per segment (geom/primdist.h). Ties go to the smallest (path,
// segment), the rule of the box tree, so a Locator gives the same answer bit for bit.

#include <cmath>

#include "query/locator_impl.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

Nearest nothing()
{
    Nearest n;
    n.distance = HUGE_VAL;
    n.path = -1;
    n.seg = -1;
    return n;
}

// The nearest segment of one path, the first of equal ones.
void nearestOnPath(const Path& path, int index, Point p, Nearest& best,
                   std::vector<detail::QuerySeg>& scratch)
{
    scratch.clear();
    detail::collectSegments(path, index, scratch);
    for (const detail::QuerySeg& s : scratch) {
        const Nearest n = detail::nearestOn(s, p);
        if (n.distance < best.distance)
            best = n;
    }
}

} // namespace

// Input outside the domain (options.h): the answer for no geometry, path -1 at an
// infinite distance.
Nearest nearest(const Path& path, Point p)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Nearest best = nothing();
    if (!inDomain(p) || !inDomain(path))
        return best;
    std::vector<detail::QuerySeg> scratch;
    nearestOnPath(path, 0, p, best, scratch);
    return best;
}

Nearest nearest(const Region& region, Point p)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Nearest best = nothing();
    if (!inDomain(p) || !inDomain(region))
        return best;
    std::vector<detail::QuerySeg> scratch;
    const std::vector<Contour>& c = region.contours();
    for (std::size_t i = 0; i < c.size(); ++i)
        nearestOnPath(c[i].path, static_cast<int>(i), p, best, scratch);
    return best;
}

double distance(const Path& path, Point p)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return nearest(path, p).distance;
}

double distance(const Region& region, Point p)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return nearest(region, p).distance;
}

} // namespace camclip
