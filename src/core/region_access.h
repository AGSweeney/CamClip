// CamClip v1. SPDX-License-Identifier: MIT
//
// The library's way into a Region. Only library code and tests that
// need a region before makeRegion exists include this header.
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/region.h"

namespace camclip {

struct RegionAccess {
    static std::vector<Contour>& contours(Region& region) { return region.m_contours; }
    static void setStatus(Region& region, Status status) { region.m_status = status; }
    static void setTolerance(Region& region, double eps)
    {
        region.m_eps = eps;
        region.m_ownEps = eps;
    }
    // The tolerance of the operation that made the region, before transformed() raised it to
    // the floor of where the region was moved.
    static double ownTolerance(const Region& region) { return region.m_ownEps; }
    // tolerance() raised to eps; ownTolerance() is kept.
    static void raiseTolerance(Region& region, double eps) { region.m_eps = eps; }

    // A region from contours that already satisfy every invariant of 3.4, order included.
    // Nothing is checked or changed.
    static Region adopt(std::vector<Contour> contours, double eps, Status status = Status::Ok);

    // A region from loops known to be simple and not to cross or overlap one another, with
    // their nesting: parent[i] is the index of the loop that directly encloses loop i, -1 at
    // the top. The loops may run either way and start anywhere. Each is turned
    // counter-clockwise at even depth and clockwise at odd depth, started at its smallest
    // vertex (a full circle at its leftmost point), measured (exact bounds and area) and
    // stored in the order of 3.4. Simplicity and nesting are the caller's word and are not
    // checked. An empty region with Status::InvalidInput is returned if parent does not
    // describe a forest or a loop has fewer than 2 vertices or is not closed.
    static Region assemble(const Paths& loops, const std::vector<int>& parent, double eps,
                           Status status = Status::Ok);

    // Recomputes bounds, area and depth of every contour from its path and parent and puts
    // the contours into the order of 3.4. Paths are put into their canonical form first.
    // known[i], where given, says what of contour i need not be done again: Measured, its area
    // and exact bounds are those of its path, which has more than two vertices and runs the right
    // way; AsItIs, the path is in its canonical form besides.
    enum Known : std::uint8_t { Nothing, Measured, AsItIs };
    static void finish(Region& region, const std::vector<std::uint8_t>* known = nullptr);
};

} // namespace camclip
