// CamClip v1. SPDX-License-Identifier: MIT
//
// The smallest gap between two paths: the closed forms of
// geom/primdist.h for every pair of segments that can matter, found through a box tree.
//
// The search keeps best, the smallest gap found so far, from the first pair on (segment 0 of
// the path against the segment of the table nearest its first vertex). A segment of the path
// is compared with every table segment whose box meets its own box grown by best and a
// margin; a pair outside that box has a gap above best, so it can neither be the minimum nor
// tie with it. The result is therefore the minimum over all pairs, the same value bit for bit.
// The margin, 2^-30 of the coordinates and of best, covers the rounding of the gaps of
// geom/primdist.h (a few units in the last place of the coordinates, or of the radius for two
// arcs) and of the grown box.

#include <cmath>

#include "geom/primdist.h"
#include "query/locator_impl.h"
#include "core/fpenv.h"

namespace camclip {
namespace detail {

namespace {

Seg asSeg(const QuerySeg& s)
{
    Seg g;
    g.a = s.a;
    g.b = s.b;
    g.bulge = s.bulge;
    return g;
}

double largestCoordinate(const Box& b)
{
    double m = std::fabs(b.xmin);
    if (std::fabs(b.xmax) > m) m = std::fabs(b.xmax);
    if (std::fabs(b.ymin) > m) m = std::fabs(b.ymin);
    if (std::fabs(b.ymax) > m) m = std::fabs(b.ymax);
    return m;
}

} // namespace

void SegTable::build(const Paths& paths)
{
    seg.clear();
    box.clear();
    collectSegments(paths, seg);
    box.reserve(seg.size());
    for (const QuerySeg& s : seg)
        box.push_back(queryBox(s));
    tree.build(box);
}

double gapToPath(const SegTable& table, const Path& path)
{
    std::vector<QuerySeg> mine;
    collectSegments(path, 0, mine);
    if (mine.empty() || table.seg.empty())
        return HUGE_VAL;

    // The first pair: segment 0 against the table segment nearest its start.
    const Point start = mine[0].a;
    const BoxTree::Hit seed = table.tree.nearest(start, -1.0, [&](std::int32_t item) {
        return distanceTo(table.seg[static_cast<std::size_t>(item)], start);
    });
    double best = HUGE_VAL;
    if (seed.item >= 0)
        best = distSegSeg(asSeg(mine[0]), asSeg(table.seg[static_cast<std::size_t>(seed.item)]));

    for (const QuerySeg& s : mine) {
        if (best == 0.0)
            break;
        const Seg g = asSeg(s);
        const Box own = queryBox(s);
        Box query;
        if (best < HUGE_VAL) {
            const double margin = 0x1p-30 * (largestCoordinate(own) + best);
            query = BoxTree::grown(own, best + margin);
        } else {
            query.xmin = query.ymin = -HUGE_VAL;
            query.xmax = query.ymax = HUGE_VAL;
        }
        table.tree.overlaps(query, [&](std::int32_t item) {
            const double d = distSegSeg(g, asSeg(table.seg[static_cast<std::size_t>(item)]));
            if (d < best)
                best = d;
            return best != 0.0;
        });
    }
    return best;
}

} // namespace detail

// Input outside the domain (options.h): the gap to nothing, +inf.
double distance(const Path& a, const Path& b)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(a) || !inDomain(b))
        return HUGE_VAL;
    detail::SegTable table;
    Paths one(1, b);
    table.build(one);
    return detail::gapToPath(table, a);
}

} // namespace camclip
