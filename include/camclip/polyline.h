// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "region.h"

namespace camclip {

enum class ChordSide {
    Inside,      // vertices on the arc: chords inside the circle
    Outside,     // chords tangent to the arc: polygon outside the circle
    Centred      // error split between the two sides
};

// Arcs to chords no farther than chordTol from the arc. A closed path does not repeat its
// first point. chordTol is in [-2^250, 2^250] (options.h); not positive: the chords.
std::vector<Point> flatten(const Path& path, double chordTol, ChordSide side = ChordSide::Inside);
std::vector<std::vector<Point>> flatten(const Region& region, double chordTol,
                                        ChordSide side = ChordSide::Inside);

// Lines and arcs within tol of the polyline; every input vertex within tol of the result. Arc
// ends are input points (a closed loop stays exactly closed), every arc at most half a turn.
// tol (and the tol of simplify, the minLength and minSagitta of tidy) is a distance in
// [0, 2^250] (options.h); outside it, or for input outside the domain, the result is empty.
// A tolerance of 0 is exact: only exactly collinear vertices go.
Path fitArcs(const std::vector<Point>& points, bool closed, double tol);

enum class KeepOff { Neither, Left, Right };
// Fewer segments, Hausdorff distance to the input at most tol. Arcs stay arcs (without a side,
// neighbouring arcs of one circle are merged). With Left or Right the result never passes on
// that side of the input, seen along the path: with Left every chord has the stretch it
// replaces in the closed half-plane to its left (it passes to the right of it); Right the
// mirror. Output vertices are input vertices (G15).
Path simplify(const Path& path, double tol, KeepOff keepOff = KeepOff::Neither);

enum class Bias { Either, Shrink, Grow };
// Shrink: the result lies inside the input region. Grow: it contains it (both up to the G3
// bound of the booleans, 4 eps). Every point farther than tol from the input boundary keeps its
// membership; the result boundary is within tol + 4 eps of the input boundary. A loop is never
// lost by its own simplification (one that would collapse is kept as it is), so no hole is
// filled and no island dropped on its own; loops nearer each other than tol may merge, and then
// the input boundary between them is not within tol of the result.
Region simplify(const Region& region, double tol, Bias bias = Bias::Either,
                const Options& opt = Options(), Report* report = nullptr);

// Segments shorter than minLength absorbed by their neighbours, arcs flatter than minSagitta
// made lines. Hausdorff distance to the input at most minLength + minSagitta.
Path tidy(const Path& path, double minLength, double minSagitta);

} // namespace camclip
