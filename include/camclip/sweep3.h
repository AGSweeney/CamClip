// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Constant-depth cutter sweeps and stock updates (docs/geometry3d.md: cuts section 2.5,
// guarantees V20 to V23).
//
// Opt-in: camclip/camclip.h does not include this header; camclip/camclip3d.h does.
//
// Two layers:
//
//   removePrism is the general primitive and knows no tool: stock minus the prism of a planar
//   footprint over the half-open levels [low, high), in place, with the strong guarantee.
//
//   The cutter layer gives the removal volume of a vertical flat-ended cutter (Cutter3) moving
//   along the segments of a Path3 in the stock's frame, and cutStock applies the cutting moves
//   of a path to the stock as one transaction. The caller says which moves cut; a move is never
//   classified from its geometry, and tool selection is the caller's.
//
// A cutting move is supported when the cutter's tip stays at one local level along it, or
// moves straight along the cutter axis:
//
//   a line with start.z == end.z (bit for bit);
//   an arc about the local z axis (Axis3::Z, either direction) with start.z == end.z, any
//     number of whole turns;
//   a line with start.x == end.x and start.y == end.y (a plunge or a retract).
//
// Every other cutting move (a ramp, a helix with rise, an arc about the local x or y axis) is
// Unsupported (NotConstantLevel) with its segment index: no move is flattened to a level it does
// not keep. Non-cutting moves are neither checked nor swept.
//
// The removal volume of a move whose tip levels are zmin <= zmax is the footprint extruded over
// [zmin, top): the footprint is the planar sweep (camclip/sweep.h) of the cutter disc (a circle
// of two half arcs) along the projected centreline (a point for a plunge: the disc there), and
// top is the smallest double not below the exact zmax + length (rounded upward, never to
// nearest). The footprint of an arc with whole turns is the band of one full turn (the same
// point set).
//
// Every planar operation of one call is given one length tolerance: the rule of section 4.1 of
// the contracts for the XY box of the stock and of every cutting move's box grown by the radius
// (levels do not enter), or the caller's Options3::eps honoured down to its minimum. Below
// 2^-250 (the automatic tolerance of work whose box has a half diagonal under 2^-218) each
// planar operation takes its own automatic tolerance, at most that one. The call reports the
// largest length tolerance any of its operations used (a footprint reaching past its grown box
// across a power of two can raise it).
//
// A cutter whose radius is at most twice the reported length tolerance is accepted: its
// footprint may be coarsened or empty (a disc of radius r <= 2 eps is a planar sliver), and a
// successful result says so with reason CutterBelowTolerance. One large cutter or one move far
// from the origin sets the tolerance of the whole call; a caller cutting small features beside
// them reads tolerance.length, or splits the batch.
//
// No function throws except std::bad_alloc; every function is re-entrant and safe to call
// from several threads on shared const inputs.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "geometry3.h"
#include "layered_solid.h"
#include "path3.h"
#include "region.h"

namespace camclip {

// The cutting end of a tool. Only FlatEnd is supported; the others are refused explicitly
// (Unsupported, UnsupportedProfile).
enum class CutterProfile3 : std::uint8_t { FlatEnd, BallEnd, BullNose, Drill };

// A vertical cutter: the tip is the centre of its flat end; it cuts the cylinder of radius
// radius from the tip up to length above it. axis is the direction from the tip toward the
// shank in the local coordinates of the stock's frame, of any positive length: only +z is
// supported (Unsupported, TiltedAxis, for any other direction).
struct Cutter3 {
    CutterProfile3 profile = CutterProfile3::FlatEnd;
    double  radius = 0.0;      // finite, > 0, at most 2^250
    double  length = 0.0;      // the cutting length; finite, > 0, at most 2^250
    Vector3 axis{0.0, 0.0, 1.0};
};

// A removal volume: footprint over the levels [low, high) of the stock's frame.
struct Removal3 {
    Region footprint;
    double low = 0.0, high = 0.0;
};

// ---- The tool-free primitive.

// stock = stock minus (footprint over [low, high)), with the strong guarantee: on any failure
// (std::bad_alloc included) stock is unchanged bit for bit. footprint is in the local (x, y) of
// stock's frame. The value is the slab count of the published stock. InvalidInput: a level not
// finite or beyond 2^250, low >= high (BadParameter), a footprint outside the planar domain
// (OutsideDomain) or whose status is Fallback or InvalidInput (UnusableRegion). Failures of the
// difference as subtract() of layered_solid.h (the interval named in slab); caps as there.
Result3<std::size_t> removePrism(LayeredSolid& stock, const Region& footprint, double low, double high,
                                 const Options3& opt = Options3(), const Limits3& limits = Limits3());

// ---- The cutter layer.

// The removal volume of cutter along one move (local coordinates of its path's frame), with
// the tolerance of the move's box grown by the radius (or opt.eps). Refusals as cutStock, with
// segment 0.
Result3<Removal3> removal(const Segment3& move, const Cutter3& cutter, const Options3& opt = Options3());
// The removal volume of cutter standing with its tip at tip: the disc about tip's (x, y) over
// [tip.z, top).
Result3<Removal3> removal(Point3 tip, const Cutter3& cutter, const Options3& opt = Options3());

// Removes from stock the removal volume of every move i of path with cutting[i] true, in order,
// as one transaction: the whole batch is applied, or (on any failure, std::bad_alloc included)
// stock is unchanged bit for bit and no move is applied. The value is the slab count of the
// published stock.
//
// Checked before any planar work: the cutter (profile, radius, length, axis), the frame
// (path.frame() == stock.frame(), else InvalidInput, FrameMismatch), cutting.size() ==
// path.size() (InvalidInput, BadParameter), every cutting move supported (Unsupported,
// NotConstantLevel, with segment and operation the move's index) with its grown box and top
// level inside the domain (InvalidInput, OutsideDomain, with the index).
//
// Then each cutting move: the footprint (one planar sweep, or the disc for a plunge) and one
// subtract() of its prism. Every planar report is kept in nested with operation the move's index
// (slab: the interval of the subtraction, -1 for the sweep); a failure keeps segment and
// operation the move's index, and for a failure of the subtraction its interval in slab. A
// nested Fallback or InvalidInput is refused before its geometry is used (NumericFailure). The
// caps of limits apply to the stock after each move (as subtract()).
Result3<std::size_t> cutStock(LayeredSolid& stock, const Path3& path, const std::vector<bool>& cutting,
                              const Cutter3& cutter, const Options3& opt = Options3(),
                              const Limits3& limits = Limits3());

} // namespace camclip
