// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "region.h"

namespace camclip {

enum class Side { Inside, Outside, Boundary };

struct ClipPiece {
    Path   path;                   // open, in the direction of its source
    Side   side = Side::Outside;
    int    source = 0;             // index into the paths given
    double s0 = 0.0, s1 = 0.0;     // arc length along the source path
};

// Every piece of every path, in order along each path. Closed paths are accepted. Each path is
// clipped with the tolerance of its own box joined with the region's: its pieces are those of
// clipOpen of that path alone, whatever else is in the call. Input outside the input domain
// (options.h) is refused: a path outside it has no piece, and a region or an Options eps
// outside it gives no piece at all; the predicates below are then false.
std::vector<ClipPiece> clipOpen(const Paths& paths, const Region& region,
                                const Options& opt = Options());
Paths clipInside(const Paths& paths, const Region& region,      // Inside and Boundary
                 const Options& opt = Options());
Paths clipOutside(const Paths& paths, const Region& region,     // Outside only
                  const Options& opt = Options());

// Which kinds of piece clipOpen would return, without building them.
struct PathSides {
    bool inside = false, outside = false, boundary = false;
};
PathSides sides(const Path& path, const Region& region, const Options& opt = Options());
bool within(const Path& path, const Region& region, const Options& opt = Options());  // no Outside
bool avoids(const Path& path, const Region& region, const Options& opt = Options());  // no Inside
bool crosses(const Path& path, const Region& region, const Options& opt = Options()); // both

// Parts of the line y = level (x = level) inside the region, ascending, shorter ones dropped.
std::vector<Interval> levelIntervalsY(const Region& region, double level, double minLength = 0.0);
std::vector<Interval> levelIntervalsX(const Region& region, double level, double minLength = 0.0);

// Exact bounding box of the part of the region inside window: of the regularised intersection
// (the closure of the common interior), as bounds(intersect(region, makeRegion(rect))) gives.
// Empty if they share no area: a region that only touches the window along an edge or at a
// point, and a window of no width or no height, give the empty box. Window edges may be
// infinite ({5, -inf, +inf, +inf} is the half-plane x >= 5); a NaN edge gives the empty box.
Box boundsInWindow(const Region& region, const Box& window);

} // namespace camclip
