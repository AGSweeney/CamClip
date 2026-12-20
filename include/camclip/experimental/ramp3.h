// CamClip 1.1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: moves whose tip level changes (ramps, helices with rise) and cutters with a
// curved end (ball, bull nose, drill point). Not part of the supported API: camclip/camclip3d.h
// does not include this header, and its names and results may change.
//
// The swept volume of such a move or cutter has sloped or curved faces. A layered solid cannot
// hold them with finitely many slabs, so these functions bound the swept volume from both sides,
// slab by slab:
//
//   inner: points the cutter removes at every level of the slab (removed for certain);
//   outer: points the cutter reaches at some level of the slab (nothing outside is removed).
//
// cutRamp and cutPathBounded subtract only the inner bounds, so the stock they leave holds
// every point the exact cut would leave, plus a staircase near the sloped and curved faces. The
// report gives the width of the unresolved band and its volume: the sum over the slabs of the
// outer minus the inner area times the thickness.
//
// ---- The tool (Tool3). A vertical tool along +z of the stock's frame. Its tip is the lowest
// point on its axis; at height u above the tip (0 <= u < length) it cuts the disc of radius
// rho(u):
//
//   FlatEnd   rho(u) = r
//   BallEnd   rho(u) = sqrt(u (2 r - u))           for u < r, then r      (corner = r)
//   BullNose  rho(u) = r - c + sqrt(u (2 c - u))   for u < c, then r      (0 < c <= r)
//   Drill     rho(u) = u tan(angle / 2)            for u < r / tan(angle / 2), then r
//
// with c = corner and angle the full point angle (0 < angle < pi; 118 degrees is 2.0595 rad).
// hc, the height of the curved part (0, r, c, r / tan(angle / 2)), must be below the length.
// At u = 0 a ball or drill cuts one point (radius 0) and a bull nose the disc of r - c.
//
// ---- The slabs. Slabs crossed by the floor, by the curved part of the tool or by the top of
// the cutting length are made thin enough that the unresolved band is at most the width budget
// W (RampOptions3::width) wide: along the path, (h + 2 zm) s / |w'| for a sloped move (s, w' the
// XY and vertical speed of the tip, h the slab thickness, zm the tip-level margin), plus across
// it rho(2 h + zm) - rho(0) for a curved tool, plus 2 delta, plus 2 q for a curved tool along
// an arc or helix: q is a quarter of W - 2 delta (without a width budget min(r / 4,
// step r / (2 hc)), so it shrinks with the step), the error allowed to its quantised radii (a
// level arc) or to the chords and their straight edges (a rising arc or helix). Other levels
// are one slab. RampOptions3::step caps h directly (the height of a step
// of the staircase): for a ball the width at the bottom is about sqrt(2 r h), so a small width
// costs many slabs there, and a step budget is the cheaper measure. RampOptions3::volume, if
// given, halves the width or the step until the unresolved volume is within it. The cutter at tip
// level z cuts up to z + length rounded up to a double, as in cutStock.
//
// ---- Construction. A line move: hulls of discs along it. A rising arc or helix with a curved
// tool: the tips that cut at the full radius, one sweep; the tips in the curved band, hulls of
// discs along chords of the helix (a chord of angle D lies within R (D^2 / 8 + D^3 / 48) of
// it), their arcs replaced by inscribed (inner) or circumscribed (outer) edges. Other arcs and
// helices: one sweep per run of tips of equal radius; a piece of a full turn or more is the
// annulus about the axis.
//
// An arc or helix about x or y (a move in a vertical plane, RS274 G18 and G19), with any tool: its
// chords, as line moves of one chain, with the radii and the tip levels of the bounds taken e to the
// safe side. e, the most that the curve is off its chords, is r / 512, at most 1/16 of the step budget;
// with a width budget W r / 2048, at most 1/64 of the step, W / 1024 and about W^2 / (64 max(r, R)), R
// the radius of the arc. ResourceLimit above 2^17 chords. Its reported delta and zMargin include e.
//
// ---- Numerical margins. The inner footprint uses discs of radius rho - delta and the outer
// ones of radius rho + delta, delta = 16 eps (eps the length tolerance of the XY box of the move
// grown by 2 r, or the caller's Options3::eps; cutPathBounded uses one eps for the call, of the
// box of the stock and of every cutting move so grown); a piece of the move cut at a tip level is
// narrowed (inner) or widened (outer) by zm = 2 eps in its tip level (0 for a plunge).
//
// ---- Moves. A line (any direction, a plunge included), an arc or a helix about the local x, y or
// z axis (any rise, any turns), in the local coordinates of the stock's frame. A descending move is processed as its reverse (the same
// point set).
//
// No function throws except std::bad_alloc.
#pragma once

#include <cstddef>
#include <vector>

#include "../geometry3.h"
#include "../layered_solid.h"
#include "../path3.h"
#include "../region.h"
#include "../sweep3.h"

namespace camclip {
namespace experimental {

struct Tool3 {
    CutterProfile3 profile = CutterProfile3::FlatEnd;
    double  radius = 0.0;     // r: finite, > 0, at most 2^250
    double  length = 0.0;     // the cutting length above the tip: finite, > hc, at most 2^250
    double  corner = 0.0;     // BullNose: c in (0, r]; ignored otherwise
    double  angle = 0.0;      // Drill: the point angle in (0, pi); ignored otherwise
    Vector3 axis{0.0, 0.0, 1.0};   // only +z
};

// The flat-end tool of a Cutter3 (its profile kept: a Cutter3 has no corner or angle, so a
// BallEnd cutter becomes a ball of its radius, and BullNose or Drill are refused as BadParameter).
Tool3 toolOf(const Cutter3& cutter) noexcept;

// rho(u) of the tool (0 outside [0, length)); the tool is not checked.
double toolRadiusAt(const Tool3& tool, double u) noexcept;
// hc: the height of the curved part (0 for a flat end).
double toolCurvedHeight(const Tool3& tool) noexcept;

struct RampOptions3 {
    // The width budget W, larger than 2 delta plus the band terms at a vanishing slab thickness
    // (BadParameter otherwise). 0: no refinement (the slabs of the band ends only; the width
    // is reported).
    double width = 0.0;
    // The budget of the unresolved volume, >= 0 (0: none). The width (W, or the band size when
    // W is 0) is halved until the unresolved volume is at most this; ResourceLimit, with the
    // last report, when the slab cap is reached first.
    double volume = 0.0;
    // The budget of the slab thickness in the bands (the height of a step of the staircase),
    // >= 0 (0: none). With a width budget the thinner of the two is used. A curved tool along
    // an arc without a width budget allows its radii (or its chords) an error of
    // min(r / 4, step r / (2 hc)).
    double step = 0.0;
};

// The bounds of the removal volume over one slab [low, high).
struct RampSlab3 {
    double low = 0.0, high = 0.0;
    Region inner;    // removed for certain (may be empty)
    Region outer;    // nothing outside it is removed
};

struct RampReport3 {
    std::size_t slabs = 0;           // slabs of the bounds
    double width = 0.0;              // the unresolved width (bound)
    double unresolvedVolume = 0.0;   // sum of (area(outer) - area(inner)) (high - low)
    double delta = 0.0;              // the XY margin
    double zMargin = 0.0;            // the tip-level margin at a cut piece
    double budgetWidth = 0.0;        // the width budget the slabs were made for (0: none)
    double budgetStep = 0.0;         // the step budget the slabs were made for (0: none)
    double step = 0.0;               // the thickest slab in a band (the largest step)
    // cutRamp and cutPathBounded: the stock the cut keeps that the outer bounds cover, the
    // material that may or may not remain: volume(stock - inner) - volume(stock - outer), the
    // bounds of all cutting moves united first (so a later pass that clears a band resolves it).
    double uncertainVolume = 0.0;
};

// The slab bounds of the removal volume of tool along move. ResourceLimit before any planar
// work when the slabs would exceed limits.slabs (or 2^20 when no cap is given). Ok with reason
// CutterBelowTolerance when r <= 2 delta. report, if given, receives the report of the last
// attempt, also when it fails on the volume budget.
Result3<std::vector<RampSlab3>> rampBounds(const Segment3& move, const Tool3& tool, const RampOptions3& ramp,
                                           const Options3& opt = Options3(), const Limits3& limits = Limits3(),
                                           RampReport3* report = nullptr);
Result3<std::vector<RampSlab3>> rampBounds(const Segment3& move, const Cutter3& cutter, const RampOptions3& ramp,
                                           const Options3& opt = Options3(), const Limits3& limits = Limits3(),
                                           RampReport3* report = nullptr);

// stock minus the inner bounds of rampBounds, as one transaction (stock unchanged bit for bit
// on any failure, std::bad_alloc included). The value is the report.
Result3<RampReport3> cutRamp(LayeredSolid& stock, const Segment3& move, const Tool3& tool,
                             const RampOptions3& ramp, const Options3& opt = Options3(),
                             const Limits3& limits = Limits3());
Result3<RampReport3> cutRamp(LayeredSolid& stock, const Segment3& move, const Cutter3& cutter,
                             const RampOptions3& ramp, const Options3& opt = Options3(),
                             const Limits3& limits = Limits3());

// Every move i of path with cutting[i] true, as one transaction: the union of their inner bounds
// is subtracted once (and the union of their outer bounds measures the uncertain volume).
// path.frame() must equal stock.frame() (FrameMismatch) and cutting.size() path.size()
// (BadParameter). Moves that follow one another may be bounded together, as a run
// (with a curved tool, level moves at one tip level, or line moves at any levels). With a curved tool
// the moves share their slab levels, and the bounds of line moves are simplified within a small part of
// the radius (counted in the width), so they differ from those of one call per move, within the same
// budgets.
// A failure names the move (of a run, its first) in segment and operation. The value sums the
// slabs and the unresolved volume of the runs and single moves, without a volume budget only at
// the heights of the stock, and gives the largest width and step.
// outerBounds, if given and another object than stock, receives the union of the outer bounds at the
// heights of the stock (nothing outside it is removed); unchanged on a failure.
Result3<RampReport3> cutPathBounded(LayeredSolid& stock, const Path3& path, const std::vector<bool>& cutting,
                                    const Tool3& tool, const RampOptions3& ramp,
                                    const Options3& opt = Options3(), const Limits3& limits = Limits3(),
                                    LayeredSolid* outerBounds = nullptr);

} // namespace experimental
} // namespace camclip
