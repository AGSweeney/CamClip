// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "options.h"

namespace camclip {

struct Contour {
    Path   path;          // closed, simple; outer loops counter-clockwise, holes clockwise
    int    parent = -1;   // index of the enclosing contour, -1 for a top-level outer loop
    int    depth = 0;     // 0 outer, 1 hole, 2 island in a hole, ...
    Box    bounds;        // exact, arc extremes included
    double area = 0.0;    // signed: area(path), the exact area rounded once (G11 and its
                          // allowance, options.h); > 0 for outer loops, < 0 for holes, except
                          // that below the doubles it rounds to 0 (an area under 2^-1075: a loop
                          // under about 2^-537 across, or 1e-30 by 1e-300). The orientation is
                          // that of the path, the sign of the exact area, at every scale of the
                          // domain
    bool   isHole() const noexcept { return (depth & 1) != 0; }
};

// A normalised set of loops: pre-order tree, start vertex = smallest
// (x, y). Only the library creates non-empty regions.
class Region {
public:
    Region() = default;

    bool   empty() const noexcept { return m_contours.empty(); }
    std::size_t size() const noexcept { return m_contours.size(); }
    const std::vector<Contour>& contours() const noexcept { return m_contours; }
    const Contour& operator[](std::size_t i) const noexcept { return m_contours[i]; }   // i < size()

    double area() const;                       // net of holes: the exact sum of the area terms of
                                               // all loops, rounded once (G11, options.h)
    Box    bounds() const;
    Paths  paths() const;                      // all loops, in contour order
    std::size_t segmentCount() const;
    std::vector<int> children(int contour) const;
    std::vector<int> outerContours() const;    // depth 0, 2, 4, ...
    Region component(int outerContour) const;  // one outer loop with its holes (not the islands)
    Region subtree(int contour) const;         // a contour with everything nested in it

    // The status and the eps of the operation that made this region (Report::status and
    // Report::eps of that call). A default-constructed region is empty, Ok, with tolerance 0.
    Status status() const noexcept { return m_status; }
    double tolerance() const noexcept { return m_eps; }

private:
    friend struct RegionAccess;
    std::vector<Contour> m_contours;
    double m_eps = 0.0;
    double m_ownEps = 0.0;  // m_eps before the floor of where the region sits (transformed)
    Status m_status = Status::Ok;
};

// The region moved, or transformed by a similarity (types.h). Its tolerance is its own, scaled
// with it and raised where needed to the floor at the new coordinates. A mirroring transform reverses every loop so that the invariants hold. A result that
// would leave the domain is refused: an empty region with Status::InvalidInput.
Region translated(const Region& region, double dx, double dy);
Region transformed(const Region& region, const Transform& t);
// Every loop whose |area| is under minArea removed with everything inside it (an outer loop
// with its holes and islands, a hole with its islands). minArea is any finite number; 0 or
// less keeps everything. NaN or an infinity: Status::InvalidInput.
Region dropSmall(const Region& region, double minArea);
} // namespace camclip
