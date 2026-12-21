# Curves to lines and arcs (experimental)

`camclip/experimental/curves.h` is not part of the supported API. No guarantee of `docs/guarantees.md` covers it, and
its names and results can change in any version.

## 1. What it makes

`fitCurve(curve, options)` replaces a free-form curve by lines and arcs within `options.tol`, as a `Path`. The curve is a
`Spline`: a rational B-spline in the plane, given by its degree (1 to 25), control points, weights (none: all 1) and
knots (none: one Bezier curve). That covers:

| Source | As a `Spline` |
|---|---|
| a Bezier curve, quadratic or cubic (font outlines, SVG) | degree 2 or 3, its control points, no knots |
| a DXF SPLINE, a STEP B-spline or NURBS curve | as given: degree, control points, weights, knots |
| a DXF ELLIPSE, or any arc of an ellipse | `ellipseArc(centre, majorAxis, ratio, start, end)`: exact rational quadratic pieces of at most a quarter turn; a zero axis or a ratio not over 0 gives a Spline without points |
| a DXF SPLINE given by fit points | `splineThrough(points, startTangent, endTangent, FitKnots)`: the cubic B-spline through them (below) |

The path:

- starts at the start of the curve and ends at its end, and is closed where the two are the same point;
- is within `tol` of the curve, and the curve within `tol` of it: their Hausdorff distance is at most `tol`;
- is made of biarcs, pairs of arcs that leave and reach the curve along its own tangent, so it is tangent continuous
  wherever the curve is. Where a stretch of the curve is straight, with its end tangents along the chord, a line
  replaces the biarc, and an arc of negligible bulge (at most 1e-9) is written as a line;
- has arcs of at most a little under half a turn each.

With `options.smooth = false` the path is not held to the curve's tangents: a stretch may also be one line or one arc
from the curve's point at its start to that at its end, and the segments may meet at a corner. Every vertex still lies on
the curve and the distance bound is the same; there are fewer segments (section 5). The arc is the one with the least
largest distance to 32 points along the stretch, found by golden section, then proved like the arcs of a biarc.

`CurveFit` gives the status, the reason when there is no path, the path, and the numbers of lines and arcs.

| Reason | When |
|---|---|
| `OutsideDomain` | a coordinate, a weight or the tolerance is not finite, not positive where it must be, or beyond 2^250 |
| `BadSpline` | the degree, the number of points, weights or knots, knots out of order, an empty domain, an inner knot repeated more than the degree (the curve would jump), or every control point the same |
| `WorkLimit` | more than `maxSegments` segments (default 1,000,000), or a stretch too short to fit |

**Fit points.** `splineThrough` makes the clamped cubic B-spline with a knot at each fit point (global interpolation): the
parameters of the points spaced by the distance between them, its square root, or evenly (`FitKnots`, the DXF flags), and
end derivatives along the tangents given at the speed of the chord beside each end, or without a tangent the derivative of
the parabola through the three points at that end. The control points solve a tridiagonal system (a B-spline collocation
matrix needs no pivoting). Points that repeat the one before are dropped. This is the common reading of a fit-point
spline; a CAD program can draw a slightly different curve through the same points.

## 2. How

Knot insertion cuts the spline into rational Bezier pieces. From the start of the curve, the longest stretch that one
line or one biarc covers within `tol` is found by search (doubling, then halving down to 2 % of the stretch), and the
fit goes on from its end. A stretch can run over several pieces.

A biarc is fixed by its two ends, the curve's tangents there, and the ratio of its two tangent lengths; five ratios
(1, 0.6, 1 / 0.6, 0.35, 1 / 0.35) are tried in turn. Both centres lie on the common normal at the joint, so the stretch
is split where the curve crosses that normal, and each arc is proved against its half.

**The proof.** In homogeneous coordinates (P, W) the curve's pieces are polynomials, and so are these, of degree 2p
and 2p - 1 for a curve of degree p:

- the squared distance to the centre against the tolerance, (r - t)^2 W^2 <= |P - c W|^2 <= (r + t)^2 W^2;
- the turn about the centre, (P - c W) x (P - c W)', which must have the sign of the arc's sweep.

A polynomial in Bernstein form lies between its smallest and largest coefficient, so the signs of the coefficients
prove each condition over a whole piece; where they do not decide, the polynomial is halved, up to 10 times. The
control points must also lie in the open half plane beyond the centre towards the middle of the arc, so that the
angle about the centre stays within half a turn and cannot wrap round. Then every point of the curve is within t of
the arc's circle at an angle inside the arc, and, the angle being monotone from one end of the arc to the other,
every point of the arc has a point of the curve within t of it. A line is proved by the convex hull of the control
points (the weights are positive): all within t of the chord, and between its ends.

The bounds are computed in doubles. t is `tol` less a margin of 1e-6 `tol`, less twice the distance by which the found
crossing of the normal misses it.

## 3. Tests

`t_curves`: fixed curves (an S, a loop, a cusp, nearly straight and straight cubics, a quadratic, a rational circle,
ellipses of ratio 0.01 to 0.9 in part and whole at two tolerances, a corner at a knot of full multiplicity), the
outcomes without a path, scaling by powers of two, and 150 random B-splines of degree 1 to 5, clamped or not, half of
them rational, at tolerances from 1e-4 to 0.1. The test evaluates the curves by de Boor's algorithm, not the library's
knot insertion, and measures:

| Check | Bound | Worst |
|---|---|---|
| CV2 curve to path, 20,001 points of each curve | `tol` | 0.99992 `tol` |
| CV3 path to curve, 17 points on each segment, the nearest point of the curve by a scan and golden section | `tol` | 0.99947 `tol` |
| CV4 turn at a vertex where the curve is smooth | 1e-6 rad | 1.7e-10 rad |

With `smooth = false` (CV10) the random curves and those through fit points run again, with CV1 to CV3, and have fewer
segments in all than smooth (87 %); a polyline of 1001 points along an arc is one arc.

40 splines through 2 to 13 fit points (CV9: through every point, along the tangents given, each spacing, with and
without tangents; then the same distance checks), the degenerate inputs (`BadSpline`), and that a rational circle gives
arcs of its own radius and centre, a straight cubic one line, scaled curves the
same path scaled bit for bit, and a repeated call the same path. The search uses the whole tolerance, so the
distances sit just under it.

## 4. Length and cost

Segments, and the time of one call on an AMD EPYC 7282, against the curve cut into chords within `tol / 3` and then
`fitArcs` at `tol / 2` (lines and arcs with no tangent continuity between them, checked at the chord points):

| Curve | `tol` | `fitCurve` | ms | `smooth = false` | ms | chords + `fitArcs` |
|---|---|---|---|---|---|---|
| cubic S, 100 long | 0.01 | 26 | 1.0 | 25 | 1.9 | 20 |
| ellipse 30 × 15 | 0.01 | 32 | 1.1 | 29 | 1.9 | 28 |
| ellipse 30 × 3 | 0.01 | 34 | 1.2 | 26 | 1.9 | 25 |
| cubic B-spline, 40 points | 0.01 | 210 | 9.2 | 183 | 16.0 | 148 |
| cubic S, 100 long | 0.001 | 56 | 2.4 | 51 | 3.8 | 51 |
| ellipse 30 × 15 | 0.001 | 68 | 2.3 | 63 | 4.2 | 52 |
| ellipse 30 × 3 | 0.001 | 64 | 2.4 | 61 | 4.3 | 50 |
| cubic B-spline, 40 points | 0.001 | 452 | 18.8 | 409 | 32.1 | 325 |

Tangent continuity costs 1.1 to 1.4 times the segments: every joint between biarcs lies on the curve, with its tangent.
`smooth = false` saves 4 to 24 % of them on smooth curves, at 1.6 to 1.9 times the time. Most of the remaining
difference from chords and `fitArcs` is that every vertex lies on the curve, so that the distance is 0 at each end of
each segment. The proof is not what limits it: the arcs it rejects are over the tolerance at points sampled along the
curve. Where the curve's own tangents are noisy, as in a dense polyline, the option saves more: a polyline of 1001
points along a gentle curve, 80 long, takes 8 segments smooth and 4 not at 0.01.
Segment counts and times differ a little between platforms, whose sine and cosine round differently.

## 5. Open

- Fewer segments: vertices off the curve (within the tolerance, each stretch split where the curve crosses the radius
  through the vertex, as at the joint of a biarc) would let each arc use the tolerance on both sides at its ends too.
- No offset of the curve: offset the path (an offset of the fit within `tol` is within `tol` of the offset curve).
