// CamClip v1. SPDX-License-Identifier: MIT
//
// The input domain (options.h): the one decision every public entry point
// makes before it works. Inside the domain every length the formulas meet is within
// [2^-250, 2^250] of the size of the work, so a product of up to four of them is a normal double
// (2^-1000 to 2^1000), and every guarantee holds as stated. Outside it the entry
// point refuses: Status::InvalidInput where the result carries a status, and the result of the
// empty input.

#include "camclip/options.h"

#include <cmath>

#include "camclip/region.h"
#include "core/pathops.h"
#include "geom/arcmath.h"

namespace camclip {

namespace {

inline bool coordinateInDomain(double x)
{
    return std::fabs(x) <= kDomainLimit;          // false for NaN; infinities are beyond it
}

inline bool pointInDomain(Point p)
{
    return coordinateInDomain(p.x) && coordinateInDomain(p.y);
}

// Half the diagonal of a box with an extent within [2^-250, 2^250], decided exactly. A box of
// one point, or an empty one, has no extent and passes.
bool extentInDomain(const Box& box)
{
    if (box.empty() || (box.xmin == box.xmax && box.ymin == box.ymax))
        return true;
    if (!std::isfinite(box.xmin) || !std::isfinite(box.xmax) || !std::isfinite(box.ymin) ||
        !std::isfinite(box.ymax))
        return false;
    return detail::compareHalfDiagonal(box, kDomainExponent) <= 0 &&
           detail::compareHalfDiagonal(box, -kDomainExponent) >= 0;
}

// The vertices and bulges of a path; whether it has an arc.
bool verticesInDomain(const Path& path, bool& anyArc)
{
    const std::size_t n = path.v.size();
    const std::size_t count = detail::segCount(path);
    anyArc = false;
    for (std::size_t i = 0; i < n; ++i) {
        if (!pointInDomain(path.v[i].p))
            return false;
        if (i < count) {
            const double b = path.v[i].bulge;
            if (!std::isfinite(b))
                return false;
            if (b != 0.0)
                anyArc = true;
        }
    }
    return true;
}

} // namespace

bool inDomain(Point p)
{
    return pointInDomain(p);
}

bool inDomain(const Path& path)
{
    bool anyArc = false;
    if (!verticesInDomain(path, anyArc))
        return false;
    if (path.v.size() < 2)
        return true;
    if (!anyArc) {
        // The box of a polygon is the box of its vertices.
        Box box;
        for (const Vertex& vx : path.v)
            detail::extendBox(box, vx.p);
        return extentInDomain(box);
    }
    return extentInDomain(detail::pathBounds(path));
}

bool inDomain(const Paths& paths)
{
    for (const Path& p : paths)
        if (!inDomain(p))
            return false;
    return true;
}

bool inDomain(const Region& region)
{
    // The stored boxes are exact (arc extremes included); their union is the box of the region.
    return detail::contoursInDomain(region.contours(), true);
}

bool inDomain(const Options& opt)
{
    return opt.eps == 0.0 || (opt.eps >= kDomainFloor && opt.eps <= kDomainLimit);
}

namespace detail {

bool contoursInDomain(const std::vector<Contour>& contours, bool boundsStored)
{
    Box box;
    for (const Contour& c : contours) {
        bool anyArc = false;
        if (!verticesInDomain(c.path, anyArc))
            return false;
        extendBox(box, boundsStored ? c.bounds : pathBounds(c.path));
    }
    return extentInDomain(box);
}

bool segmentInDomain(Point a, Point b, double bulge)
{
    if (!pointInDomain(a) || !pointInDomain(b) || !std::isfinite(bulge))
        return false;
    if (bulge == 0.0 || same(a, b))
        return true;
    const Box box = segBounds(a, b, bulge);
    if (!std::isfinite(box.xmin) || !std::isfinite(box.xmax) || !std::isfinite(box.ymin) ||
        !std::isfinite(box.ymax))
        return false;
    return compareHalfDiagonal(box, kDomainExponent) <= 0;
}

bool distanceInDomain(double d)
{
    return d >= 0.0 && d <= kDomainLimit;         // false for NaN
}

bool signedScalarInDomain(double s)
{
    return std::fabs(s) <= kDomainLimit;          // false for NaN and the infinities
}

} // namespace detail

} // namespace camclip
