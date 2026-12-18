// CamClip v1. SPDX-License-Identifier: MIT
//
// flatten: arcs to chords within a tolerance, on a chosen side. The
// counts and deviations are those of geom/chords.h. End points of every arc are the stored
// vertices, bit for bit; the points between them are placed from the chord of the arc, so a
// flat arc of any radius is flattened as exactly as a short one.
//
//   Inside    n = insideChordCount; vertices on the arc.
//   Centred   the same n; the vertices between the ends are moved outwards by r tan^2(x / 2)
//             (to the radius 2 r / (1 + cos x)), x half the chord angle. A chord between two
//             moved vertices is as far inside the circle as its ends are outside.
//   Outside   n = outsideChordCount; n corners, at the middles of the n steps, moved outwards
//             by r (1 / cos x - 1): every chord is tangent to the arc, the first and the last
//             at the two ends.
//
// A chord tolerance that is not positive asks for nothing that can be met: the arcs are then
// replaced by their chords.

#include "camclip/polyline.h"

#include <cmath>

#include "core/pathops.h"
#include "geom/arcmath.h"
#include "geom/chords.h"

namespace camclip {

namespace {

using detail::pt;

void flattenArc(Point a, Point b, double bulge, double tol, ChordSide side,
                std::vector<Point>& out)
{
    if (!(tol > 0.0))
        return;
    const Box box = detail::segBounds(a, b, bulge);
    const double maxCoord = std::fmax(std::fmax(std::fabs(box.xmin), std::fabs(box.xmax)),
                                      std::fmax(std::fabs(box.ymin), std::fabs(box.ymax)));
    tol = detail::gridTolerance(tol, maxCoord);
    const double radius = detail::arcRadius(a, b, bulge);
    const double sweep = std::fabs(detail::sweepOfBulge(bulge));
    if (!std::isfinite(radius) || !(radius > 0.0))
        return;
    // Away from the centre: to the right of a counter-clockwise arc.
    const double outward = bulge > 0.0 ? 1.0 : -1.0;
    if (side == ChordSide::Outside) {
        const std::size_t n = detail::outsideChordCount(radius, sweep, tol);
        // r (1 / cos x - 1), x half the chord angle; finite, as n gives chord angles under
        // half a turn. Formed without 2 r, which overflows above DBL_MAX / 2.
        const double lift = detail::outsideDeviation(radius, sweep, n);
        for (std::size_t i = 0; i < n; ++i) {
            Point tangent;
            const Point p = detail::pointOnSeg(a, b, bulge,
                                               (static_cast<double>(i) + 0.5) /
                                                   static_cast<double>(n),
                                               &tangent);
            out.push_back(pt(p.x + outward * lift * tangent.y, p.y - outward * lift * tangent.x));
        }
        return;
    }
    const std::size_t n = detail::insideChordCount(radius, sweep, tol);
    double lift = 0.0;
    if (side == ChordSide::Centred)
        lift = detail::centredDeviation(radius, sweep, n);
    for (std::size_t i = 1; i < n; ++i) {
        Point tangent;
        const Point p = detail::pointOnSeg(a, b, bulge,
                                           static_cast<double>(i) / static_cast<double>(n),
                                           &tangent);
        out.push_back(pt(p.x + outward * lift * tangent.y, p.y - outward * lift * tangent.x));
    }
}

std::vector<Point> flattenPath(const Path& path, double chordTol, ChordSide side)
{
    std::vector<Point> out;
    const std::size_t n = path.v.size();
    if (n == 0)
        return out;
    const std::size_t count = detail::segCount(path);
    out.reserve(n + 1);
    out.push_back(path.v[0].p);
    for (std::size_t i = 0; i < count; ++i) {
        const detail::Seg s = detail::segOf(path, i);
        if (s.bulge != 0.0 && std::isfinite(s.bulge) && !detail::same(s.a, s.b))
            flattenArc(s.a, s.b, s.bulge, chordTol, side, out);
        if (i + 1 < n)
            out.push_back(s.b);                  // not the closing point of a closed path
    }
    return out;
}

} // namespace

// A path or region outside the domain (options.h) gives the result of the empty one, and
// so does a chord tolerance that is NaN or beyond 2^250 either way. The loops of a region
// are not checked one by one: a small hole of a region in the domain may be below its floor.
// A tolerance under the grid of an arc is worked to at the grid (gridTolerance): at most 2^28
// chords per arc (X7.1), whatever the tolerance asked for.
std::vector<Point> flatten(const Path& path, double chordTol, ChordSide side)
{
    if (!detail::signedScalarInDomain(chordTol) || !inDomain(path))
        return std::vector<Point>();
    return flattenPath(path, chordTol, side);
}

std::vector<std::vector<Point>> flatten(const Region& region, double chordTol, ChordSide side)
{
    std::vector<std::vector<Point>> out;
    if (!detail::signedScalarInDomain(chordTol) || !inDomain(region))
        return out;
    out.reserve(region.size());
    for (const Contour& c : region.contours())
        out.push_back(flattenPath(c.path, chordTol, side));
    return out;
}

} // namespace camclip
