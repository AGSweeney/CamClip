// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "region.h"
#include "clip.h"

namespace camclip {

enum class Location { Outside, Inside, OnBoundary };

// OnBoundary if p is within tol (a distance, user units, in [0, 2^250]) of the boundary;
// otherwise by winding number over the whole region, in doubles, everywhere in the input domain
// (options.h).
Location locate(const Region& region, Point p, double tol);
Location locate(const Contour& contour, Point p, double tol);   // one loop on its own
// The winding number of the closed paths about p (open paths are ignored), exact. A point on a
// path is counted as if moved an infinitesimal step right and a far smaller one up (one symbolic
// perturbation), so the answer is defined there too.
int      windingNumber(const Paths& closedPaths, Point p);

struct Nearest {
    Point  point;
    double distance = 0.0;
    int    path = -1;              // contour or path index
    int    seg = -1;
    double t = 0.0;                // 0..1 along the segment, by arc length
};
Nearest nearest(const Path& path, Point p);
Nearest nearest(const Region& region, Point p);
double  distance(const Path& path, Point p);
double  distance(const Region& region, Point p);     // to the boundary
double  distance(const Path& a, const Path& b);      // smallest gap, 0 where they meet

// Containment tree of closed loops as given: nothing is resolved, duplicates are kept, loops
// may touch.
struct Nesting {
    std::vector<int>  parent;       // -1 for a top-level loop
    std::vector<int>  depth;
    std::vector<int>  duplicateOf;  // index of an identical earlier loop, else -1
    std::vector<bool> crossing;     // the loop properly crosses another one
};
// tol 0: the automatic eps of the loops; a tol under minTolerance() of their box is raised to it.
Nesting nest(const Paths& closedPaths, double tol = 0.0);       // 0: the automatic eps

// Repeated queries on one region or path set (a packed R-tree over its segments).
class Locator {
public:
    explicit Locator(const Region& region);
    explicit Locator(const Paths& paths);
    ~Locator();
    Locator(Locator&&) noexcept;
    Locator& operator=(Locator&&) noexcept;
    Locator(const Locator&) = delete;
    Locator& operator=(const Locator&) = delete;

    // The scalars are in the domain (options.h): dist, radius and tol in [0, 2^250], cutoff in
    // [-2^250, 2^250] (negative: no cutoff).
    Nearest  nearest(Point p, double cutoff = -1.0) const;   // beyond cutoff: path = -1
    bool     anyCloser(Point p, double dist) const;          // is any segment closer than dist
    double   distance(const Path& path) const;               // smallest gap to the path
    std::vector<int> pathsWithin(Point p, double radius) const;

    // Region form only.
    Location  locate(Point p, double tol) const;
    PathSides sides(const Path& path) const;
    bool      within(const Path& path) const;
    bool      avoids(const Path& path) const;
    std::vector<ClipPiece> clipOpen(const Paths& paths) const;

private:
    struct Impl;
    Impl* m_impl;
};

} // namespace camclip
