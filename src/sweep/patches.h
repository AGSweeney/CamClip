// CamClip v1. SPDX-License-Identifier: MIT
//
// The patches of a sweep. For a segment s of the
// shape's boundary and a segment g of the path, patch(s, g) is the set of sums x + y, x on s and
// y on g: the image of the parameter rectangle of the two segments under
//
//     F(p, q) = s(p) + g(q).
//
// Its Jacobian is cross(s'(p), g'(q)): zero exactly where the tangents of s and g are parallel.
// The rectangle is cut along those lines; on each part the sign of the Jacobian is fixed, and the
// map is one-to-one there (the proofs are with the cases in patches.cpp), so the image of each
// part is a simple region bounded by the images of the part's sides. Each image goes out as one
// closed loop, counter-clockwise.
//
// Parameters. A line runs from a to b, p in [0, 1]. An arc is parametrised by the angle of its
// radius, increasing (counter-clockwise whatever the direction of the segment): angle lo at the
// stored point plo, hi = lo + |sweep| at the stored point phi, |sweep| <= pi (|bulge| <= 1).
//
// The sides of a part are, by kind (the tag of the loop segment):
//   p fixed on s's parameter, q moving   a translated copy of (part of) g   SweepPath, g's tag
//   q fixed, p moving                    a translated copy of (part of) s   SweepShape, s's tag
//   p and q moving together (arc, arc)   an envelope arc about cs + cg       SweepEnvelope, g's tag
//                                        of radius rs + rg or |rs - rg|
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/region.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

struct SweepSeg {
    Point  a, b;             // the stored ends, in the segment's own direction
    double bulge = 0.0;      // as stored, |bulge| <= 1
    Tag    tag;              // the tag the copies carry (kind set by the caller)
    bool   arc = false;
    // Arcs only.
    Point  c;                // centre
    double r = 0.0;          // radius
    double lo = 0.0, hi = 0.0;   // angles of the radius at plo and phi, hi - lo = |sweep|
    Point  plo, phi;         // the stored points at lo and hi
    double ccwBulge = 0.0;   // |bulge|: the bulge of the arc from plo to phi
};

// The segment from a to b with this bulge (|bulge| <= 1, a != b).
SweepSeg makeSweepSeg(Point a, Point b, double bulge, const Tag& tag);

// The point of an arc at the angle theta in [lo, hi]: the stored points at lo and hi bit for bit.
Point arcPointAt(const SweepSeg& s, double theta);

// Counts of one sweep, for the tests and bench (per thread).
struct SweepStats {
    bool shortcut = false;        // the circle shortcut (offsetOpen) was taken
    int  shapeSegments = 0;
    int  pathSegments = 0;
    int  patches = 0;             // pairs (s, g) that gave at least one piece
    int  pieces = 0;              // loops of the patches
    int  parallel = 0;            // line-line pairs skipped as parallel (no area)
    int  cancelled = 0;           // segments of the loops that cancelled (cancelSharedSides)
    int  loopSegments = 0;        // segments of all loops put into the arrangement
};
SweepStats& sweepStats();

// The cuts of patch(s, g) on its copies of s and of g. A copy of s sits
// at each end of g (a path vertex) and a copy of g at each end of s (a shape vertex); every patch
// that has the copy cuts it where its own parts end. All patches split a shared copy at the union
// of their cuts, so that the copy is the same sub-arcs, bit for bit, in each of them.
//   cutsOnShape: the angles of s at which patch(s, g) cuts its copy of s at g's start
//                (atStart) or end; empty for a line s.
//   cutsOnPath:  the angles of g at which patch(s, g) cuts its copy of g at s's start or end;
//                empty for a line g.
// Angles are appended; the caller sorts and merges them.
void cutsOnShape(const SweepSeg& s, const SweepSeg& g, bool atStart, std::vector<double>& out);
void cutsOnPath(const SweepSeg& s, const SweepSeg& g, bool atStart, std::vector<double>& out);

// The split angles of the four copies of one patch: of s at g's start and end, of g at s's start
// and end (each sorted ascending, without repeats; null for none).
struct PatchSplits {
    const std::vector<double>* sAtGStart = nullptr;
    const std::vector<double>* sAtGEnd = nullptr;
    const std::vector<double>* gAtSStart = nullptr;
    const std::vector<double>* gAtSEnd = nullptr;
};

// Appends the pieces of patch(s, g) to out as closed counter-clockwise loops, every copy of s or
// g split at the angles of sp that lie inside it. sTag and gTag are the tags of s and g with the
// kind of a shape and of a path copy already set; envTag that of an envelope arc. Returns the
// number of loops added.
int addPatch(const SweepSeg& s, const SweepSeg& g, const Tag& sTag, const Tag& gTag, const Tag& envTag,
             const PatchSplits& sp, Paths& out);

// Appends to path the arc s from angle t0 to t1 (either order) moved by v, split at the angles
// of splits strictly between them: vertex points add(arcPointAt(s, t), v).
void putArc(Path& path, const SweepSeg& s, Point v, double t0, double t1, const Tag& tag,
            const std::vector<double>* splits);

// Takes out of closed loops every segment together with one that is its exact reverse (the same two
// points and the opposite bulge, bit for bit), and joins the others into closed loops again. The
// winding number of the loops about every point off their segments stays as it is: it is the sum over the
// segments of the angle each one turns through about the point, and the two of a pair cancel. A
// point still has as many segments that end at it as begin there, so the rest are closed walks.
// Of equal segments the first ones of the call stay (their tags win). Returns the number taken out.
int cancelSharedSides(Paths& loops);

// For the tests only (per thread): cancelSharedSides in sweep() on (default) or off.
void setSweepCancelForTest(bool on);
bool sweepCancelEnabled();

// For the tests only (per thread): the circle shortcut on (default) or off.
void setSweepShortcutForTest(bool on);
bool sweepShortcutEnabled();

} // namespace detail
} // namespace camclip
