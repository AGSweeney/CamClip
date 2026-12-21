// CamClip v1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: free-form curves to lines and arcs. Not part of the supported API: camclip/camclip.h does not include this
// header, and its names and results may change.
//
// A curve is a rational B-spline in the plane: Bezier curves, the B-splines and NURBS of DXF and STEP, the quadratic
// outlines of fonts, and exact arcs of ellipses (ellipseArc). fitCurve replaces it by lines and arcs in pairs (biarcs)
// that meet the curve, and each other, with the curve's own tangent; the path is tangent continuous wherever the curve is.
//
// The distance is proved, not sampled: every point of the curve is within tol of the path and every point of the path
// within tol of the curve (their Hausdorff distance). For each arc the curve's distance to its centre, and the direction
// of its turn about it, are polynomials whose Bernstein coefficients bound them over the whole stretch; for each line the
// control points do (the curve lies in their convex hull). The bounds are computed in doubles, with a margin of 1e-6 tol.
#pragma once

#include <vector>

#include "camclip/options.h"
#include "camclip/types.h"

namespace camclip {
namespace experimental {

// The curve C(u) = sum N_i(u) w_i P_i / sum N_i(u) w_i over [knots[degree], knots[points.size()]].
struct Spline {
    int                 degree = 3;   // 1 to 25
    std::vector<Point>  points;       // the control points
    std::vector<double> weights;      // empty: all 1 (not rational). Else one for each point, each over 0
    std::vector<double> knots;        // empty: a single Bezier, points.size() == degree + 1. Else points.size() + degree
                                      // + 1 values, not decreasing, with knots[degree] < knots[points.size()], and none
                                      // between those two repeated more than `degree` times (the curve would jump)
};

// The arc of the ellipse with this centre, the major half axis (a vector), and the minor half axis `ratio` times its
// length (DXF ELLIPSE), from the parameter `start` to `end` in radians, counter-clockwise; end <= start goes once
// round past 2 pi. Exact: rational quadratic pieces of at most a quarter turn. A major axis of length 0, a ratio not
// over 0, or a value that is not finite gives a Spline without points (fitCurve: BadSpline).
Spline ellipseArc(Point centre, Point majorAxis, double ratio, double start, double end);

// How the fit points of splineThrough are spaced in the parameter: by the distance between them, its square root, or
// evenly (DXF SPLINE flags: chord, square root, uniform).
enum class FitKnots { Chord, SqrtChord, Uniform };

// The cubic B-spline through the points in order (a DXF SPLINE given by fit points), clamped, with a knot at each point
// (global interpolation). The ends leave along startTangent and arrive along endTangent (directions; length 0: none, then
// the tangent of the parabola through the first or last three points); the speed at each end is that of the chord next
// to it. Two points and no tangents: the line. Points that repeat the one before are dropped. Fewer than two distinct
// points, or a value that is not finite: a Spline without points.
Spline splineThrough(const std::vector<Point>& points, Point startTangent = Point(), Point endTangent = Point(),
                     FitKnots knots = FitKnots::Chord);

enum class CurveReason {
    None,
    OutsideDomain,   // a coordinate, a weight or the tolerance is not finite, or outside its range (options.h)
    BadSpline,       // the degree, the number of points, weights or knots, or their order; or every point the same
    WorkLimit        // CurveOptions::maxSegments reached, or a piece too short to fit
};
const char* reasonText(CurveReason reason);

struct CurveOptions {
    double tol = 0.0;              // the largest distance between the curve and the path, over 0
    long   maxSegments = 1000000;
    // true: the path is tangent continuous wherever the curve is (biarcs). false: fewer segments; a single line or arc
    // may span a stretch, and consecutive segments may meet at a corner (each vertex lies on the curve).
    bool smooth = true;
};

struct CurveFit {
    Status      status = Status::Ok;   // Ok, or InvalidInput with an empty path
    CurveReason reason = CurveReason::None;
    Path        path;                  // from C(start) to C(end); closed where they are the same point
    long        lines = 0, arcs = 0;
};

CurveFit fitCurve(const Spline& curve, const CurveOptions& options);

} // namespace experimental
} // namespace camclip
