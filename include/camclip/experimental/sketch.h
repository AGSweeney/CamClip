// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: the faces of a loose sketch. Not part of the supported API: camclip/camclip.h does not include this
// header, and its names and results may change.
//
// A sketch is a set of lines and arcs drawn in any order and direction: open or closed paths that cross each other,
// end on another path (a T), run past a corner, or stop short. sketchFaces nodes them exactly as makeRegion does (every
// crossing is a vertex, ends within eps are one point) and returns every bounded face of the drawing: each closed area
// that the strokes enclose, as a Region of one outer loop and its holes. Two overlapping rectangles give three faces,
// a grid of crossing lines one face for each cell. A stroke inside a face that encloses nothing (a dangling end, an
// overshoot, a line that joins two loops) is not a boundary: the face goes round it. A gap wider than eps is not
// closed unless SketchOptions::snap reaches over it; freeEnds lists the ends left free, so that a caller can show where
// the sketch is open.
//
// An outline drawn inside a face is a hole of it, and its inside is a face of its own: a ring and its island are two
// faces. The faces do not overlap; their union is the region that the strokes enclose.
#pragma once

#include <cstddef>
#include <vector>

#include "camclip/options.h"
#include "camclip/region.h"
#include "camclip/types.h"

namespace camclip {
namespace experimental {

struct SketchFaces {
    std::vector<Region> faces;      // each bounded face; ordered by the left side of its box, then the bottom
    std::vector<Point>  freeEnds;   // ends of strokes that meet nothing (the vertices of the noded sketch of one edge),
                                    // in the caller's frame, ordered by x, then y: where the sketch is open
    Paths               closures;   // the lines that SketchOptions::snap added, each from a free end
    Status status = Status::Ok;     // as makeRegion: Ok, Repaired, InvalidInput (outside the domain) or Fallback (none)
    double eps = 0.0;
};

struct SketchOptions {
    double eps = 0.0;    // as Options::eps: 0 automatic
    double snap = 0.0;   // gaps up to this distance are closed by a line (0: none). First each pair of free ends, the
                         // nearest pairs first, each end once; then each end left free to the nearest point of a stroke,
                         // its own stroke too except the segment it ends. In [0, 2^250]
};

// The faces of the sketch. Closed paths are strokes like open ones (their fill and direction do not count). A face
// below eps across is dropped, as makeRegion drops slivers (G12).
SketchFaces sketchFaces(const Paths& sketch, const SketchOptions& opt = SketchOptions(), Report* report = nullptr);

// The index of the face that holds p inside (locate, tol 0), or -1: p is on a stroke or in no closed area. A point
// within eps of a stroke may be found in either face beside it.
int faceAt(const SketchFaces& sketch, Point p);

// ---- Trim and extend: edits of the strokes, as a modeller makes them before it takes the faces.

struct SketchEdit {
    Paths  sketch;                // the strokes after the edit; as given when nothing was done
    bool   done = false;          // false: no stroke, a closed stroke to extend, or nothing met by the extension
    int    path = -1;             // the stroke edited (its index in the sketch given)
    Point  point;                 // trim: the point of the stroke nearest the pick; extend: the new end
    Status status = Status::Ok;   // InvalidInput for a pick, a length or an eps outside the domain
    double eps = 0.0;
};

// Trim: the stroke nearest pick is cut where it meets the other strokes and itself (crossings, touches within eps, the
// ends of overlaps, the end of a stroke on it), and the stretch between the cuts on either side of the pick is removed;
// without a cut on one side, the stretch reaches the stroke's end there. An open stroke becomes the parts before and
// after the stretch (none, one or two, in its place in the sketch); a closed stroke becomes the open path round the rest
// of the loop, or is removed when it has fewer than two cuts. A part not longer than eps is dropped.
SketchEdit trimStroke(const Paths& sketch, Point pick, const SketchOptions& opt = SketchOptions());

// Extend: the end of the stroke nearest pick that is nearer along the stroke grows along its own curve (a line along
// its line, an arc round its circle) to the first point where it meets a stroke, its own too; maxLength bounds the
// growth (0: none). An arc grows no farther than where its circle first leaves the box of the sketch, and stops more
// than 4 eps short of a full turn, counting with its end segment the segments next to it on the same circle (an arc
// given in pieces), so that an arc alone meets nothing. The end moves to the point met, and an arc keeps
// its centre and radius.
SketchEdit extendStroke(const Paths& sketch, Point pick, double maxLength = 0.0,
                        const SketchOptions& opt = SketchOptions());

} // namespace experimental
} // namespace camclip
