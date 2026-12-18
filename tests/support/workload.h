// CamClip v1. SPDX-License-Identifier: MIT
//
// The public benchmark workload: deterministic, seeded inputs of the kind a CAM program gives
// the library, built from plain numbers (no file from outside the repository). tools/bench_workload
// times the library on them; t_workload runs a small part of it in the default suite.
//
// Units are mm. Like gen.h, nothing here calls the library under test: paths are built by
// filling Path::v directly, so that the same inputs can be given to two builds of the library
// (the A/B runs of tools/bench_workload) and an error in a path builder cannot change them.
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace test {
namespace workload {

// ---- Tools (closed, counter-clockwise, the origin at the tool's reference point).

// A round tool: a disc of radius r about the origin, as two half arcs.
Path roundTool(double r);
// A small polygonal tool: an 80 degree rhombic insert of side `side`, its two sharp corners
// rounded by `chords` chords each of a nose radius rn, the nose centre at the origin (lines only;
// 4 + 2 (chords + 1) vertices). Convex.
Path polygonTool(double side, double rn, int chords);

// ---- Single moves (open paths of one segment).

// A line move of the given length from the origin at the given direction (radians).
Path lineMove(double length, double direction);
// An arc move of the given radius and signed sweep (radians, > 0 counter-clockwise) about the
// origin, from the angle `start`.
Path arcMove(double radius, double sweep, double start);

// ---- Toolpaths (open paths of `moves` segments, lines and arcs, inside about 240 x 160 mm).

enum class Pattern { ContourParallel, Zigzag, Trochoidal };
const char* patternName(Pattern p);   // "contour", "zigzag", "trochoidal"

// Contour-parallel: rings of rounded rectangles stepping inwards (four lines, four quarter arcs
// and a step line a ring), a new pocket when a ring would vanish. Zigzag: rows of lines joined by
// half-turn arcs, the row length varying like a pocket wall. Trochoidal: loops of two half arcs
// and a short link line advancing along a slot, turning back at its end. The stepover, sizes and
// positions come from the seed. Exactly `moves` segments (moves >= 1).
Path toolpath(Pattern pattern, int moves, std::uint64_t seed);

// The segments of an open path as one-segment open paths, in order.
Paths movesOf(const Path& path);

// ---- Regions that follow a sweep.

// Stock: a rectangle of the toolpath area, with its right side a staircase of small steps and
// arcs left by earlier passes (about `segments` segments). Closed, counter-clockwise.
Path stock(int segments);
// A part inside the stock: a star loop of lines and arcs (counter-clockwise) with holes
// (clockwise). paths[0] is the outer loop.
Paths part(std::uint64_t seed);

// ---- The drawing stand-in: a dense drawing of many small arcs.

// An outline r(theta) = 100 + 8 sin(7 theta) + 3 sin(23 theta) with seeded radial noise of
// 0.005, at n vertices, every segment an arc with probability 1/2 (a small bulge that keeps it in
// the wedge of its vertices: the loop is simple), and holes on a grid of pitch 14 inside radius
// 72: circles, slots, rounded rectangles and small star loops of lines and arcs (clockwise).
// paths[0] is the outline (counter-clockwise).
Paths denseDrawing(std::uint64_t seed, int n);
// A polygonal part for the joins: a star loop of n lines (radii 30 to 60, sharp corners).
Path polygonPart(std::uint64_t seed, int n);
// The pocket of the ladder: a rounded rectangle 80 x 50 with three islands (31 segments).
Paths pocket();

// ---- The closed pencil: n lines through points at most 3 gap apart near the origin, of
// half length 7, joined into one closed polygon (every long edge is a line of the pencil).
// With gap = the automatic eps of [-7, 7]^2 (pencilGap()) the lines meet within eps.
Path   closedPencil(int n, double gap);
double pencilGap();   // tolerance() of the box [-7, 7]^2: calls the library (the eps rule).

} // namespace workload
} // namespace test
} // namespace camclip
