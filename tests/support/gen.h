// CamClip v1. SPDX-License-Identifier: MIT
//
// Test input: a deterministic random generator, shapes, random loops, exact orientations and
// scalings, the fixed families of the degenerate catalogue, the centre
// form with its 6-decimal encoding, and the stand-in for the digitised outline.
//
// Nothing here calls the library under test: paths are built by filling Path::v directly, so
// that an error in a path builder cannot hide in the test input.
#pragma once

#include <cstdint>
#include <vector>

#include "camclip/types.h"

namespace camclip {
namespace test {

// xoshiro256** seeded through splitmix64. The sequence is the same on every platform and
// compiler, which the standard distributions do not promise.
class Rng {
public:
    explicit Rng(std::uint64_t seed);
    std::uint64_t next();
    double uniform();                          // [0, 1), 53 bits
    double uniform(double lo, double hi);      // [lo, hi)
    int    range(int lo, int hi);              // lo .. hi, both included
    bool   coin(double probability = 0.5);
    Rng    fork(std::uint64_t stream) const;   // an independent generator for one case
private:
    std::uint64_t m_s[4];
};

// ---- Arc mathematics of the data model, independent of the library.

double bulgeOfSweep(double sweep);             // tan(sweep / 4)
double sweepOfBulge(double bulge);             // 4 atan(bulge)
// Centre and radius of the arc from a to b with the given bulge (not 0).
void   arcCentre(Point a, Point b, double bulge, Point& centre, double& radius);
// Bulge of the arc from a to b about centre in the given direction, by the bulge rule for
// inconsistent input: the ends are kept, the radius is the mean of the two centre distances,
// the side of the chord is that of the given centre. a == b is not an arc of this kind.
double bulgeOfCentre(Point a, Point b, Point centre, bool clockwise);

// ---- Shapes. Closed, counter-clockwise, tags default.

Path genPolygon(const std::vector<Point>& points);
Path genOpen(const std::vector<Point>& points);
Path genRect(double xmin, double ymin, double xmax, double ymax);     // starts at (xmin, ymin)
Path genCircle(Point centre, double radius);          // two half arcs, starts leftmost
Path genRegularPolygon(int n, Point centre, double radius, double phase = 0.0);
// Corner arcs of exactly a quarter turn. cornerRadius <= min(halfX, halfY). A side whose half
// extent equals the corner radius has no line: its two arcs share one vertex (4 arcs and 2
// lines for a stadium, 4 arcs for a circle), wherever the centre is.
Path genRoundedRect(Point centre, double halfX, double halfY, double cornerRadius);
// A slot along x: two lines of the given length and two half-turn ends of radius width / 2.
Path genSlot(Point centre, double length, double width);
// The part of the disc with x >= centre.x + cut: a chord and an arc (|cut| < radius).
Path genDShape(Point centre, double radius, double cut);
// The lens common to two circles of equal radius whose centres are distance apart
// (0 < distance < 2 radius) on the x axis about centre: two arcs sharing both end vertices.
// Under about 1e-8 radius the two vertices are those of a full circle and the distance is
// carried by the bulges alone (1 - distance / (2 radius) to first order); under about
// 1e-15 radius a bulge cannot show it either and the path is the circle.
Path genLens(Point centre, double radius, double distance);
// An open path of one arc with the given radius and sagitta, chord on the x axis from the
// origin, bulging to +y.
Path genFlatArc(double radius, double sagitta);

// ---- Random loops.

// A simple loop: vertex i lies at an increasing angle about centre and at a radius in
// [rMin, rMax]; a segment is an arc with the given probability and its bulge is limited so
// that the arc stays inside the wedge of its two vertices. Segments in different wedges
// cannot meet, so the loop is simple by construction. n >= 3, 0 < rMin <= rMax.
Path randomStarLoop(Rng& rng, int n, Point centre, double rMin, double rMax,
                    double arcProbability);
// A star loop with up to maxHoles disjoint star-shaped holes (clockwise) inside the disc of
// radius rMin. The outer loop is paths[0].
Paths randomLoopWithHoles(Rng& rng, int n, Point centre, double rMin, double rMax,
                          double arcProbability, int maxHoles);
// Any closed loop: n vertices uniform in the box, bulges uniform in [-maxBulge, maxBulge]
// with the given probability. It crosses itself freely (fill rule tests).
Path randomCrossingLoop(Rng& rng, int n, const Box& box, double arcProbability,
                        double maxBulge = 1.0);
// An open path of the same kind.
Path randomOpenPath(Rng& rng, int n, const Box& box, double arcProbability,
                    double maxBulge = 1.0);

// ---- Exact transformations (8 orientations, scales 2^-10 .. 2^10).

// k = 0..7: a rotation by (k mod 4) quarter turns, after a mirror in the x axis if k >= 4.
// Coordinates are only swapped and negated, so the image is exact.
Point orient8(Point p, int k);
Path  orient8(const Path& path, int k);
Paths orient8(const Paths& paths, int k);
// Coordinates times 2^exponent, exact unless they overflow or underflow.
Path  scalePow2(const Path& path, int exponent);
Paths scalePow2(const Paths& paths, int exponent);
Path  shifted(const Path& path, double dx, double dy);    // rounded, as any translation is
Path  reversedCopy(const Path& path);                     // same curve, opposite direction
Path  rotatedStart(const Path& closedPath, std::size_t first);   // vertex first becomes vertex 0

// ---- Families of the degenerate catalogue.

// n lines of length 2 halfLength, at equally spaced directions. Line i passes through
// centre + (i mod 4) * gap * (1, 0): gap = 0 gives one common point.
Paths genPencil(int n, Point centre, double halfLength, double gap);
Paths genConcentricCircles(int n, Point centre, double firstRadius, double step);
// n circles through one point, all tangent there, radius firstRadius * ratio^i, centres on
// the +x side of the point.
Paths genTangentCircles(int n, Point point, double firstRadius, double ratio);
// Two circles tangent from outside at point, which is a stored vertex of both: paths[0] of
// leftRadius with its centre on the -x side, paths[1] of rightRadius on the +x side.
Paths genKissingCircles(Point point, double leftRadius, double rightRadius);
// Three circles, each tangent to the other two from outside (three mutually tangent curves):
// centres (0, 0), (ra + rb, 0) and the third above the x axis. The first two meet in the
// stored vertex (ra, 0); the third touches them within the rounding of its centre.
Paths genThreeKissingCircles(double ra, double rb, double rc);
// A disc about the origin with a round hole that touches its rim from inside at
// (plateRadius, 0), a stored vertex of both loops: paths[0] the disc, paths[1] the hole
// (clockwise). holeRadius < plateRadius.
Paths genPlateWithTouchingHole(double plateRadius, double holeRadius);
// Two squares of the given size that meet without overlapping: paths[0] is [0, size]^2 and
// paths[1] lies to its right, raised by shift. shift = 0: they share one whole edge;
// 0 < shift < size: part of an edge; shift = size: one vertex. Both counter-clockwise.
Paths genTouchingSquares(double size, double shift);
// n parallel lines of slope 1 from x = 0 to x = length, line i raised by i * pitch: every
// pair of boxes overlaps and no two lines meet.
Paths genDiagonalLines(int n, double length, double pitch);
// An L-shaped region (counter-clockwise) with one concave fillet of radius filletRadius at
// its inner corner. kink = 0: the fillet is tangent to both walls. Otherwise the fillet arc
// is turned by kink radians about its first end, so that both joints are off tangent by
// about kink (P15). outer > inner + filletRadius.
Path genKinkedFillet(double outer, double inner, double filletRadius, double kink);
// A plate with one square hole: paths[0] the plate, paths[1] the hole (clockwise).
Paths genPlateWithSquareHole(double plateHalf, double holeHalf);
// A 4-point polygon of the kind reported in Clipper2 issue 873: about 5.2 wide, with one
// nearly flat joint (cosine of the turn 0.996268). Rebuilt from the description of the
// report, not its coordinates. To be shrunk by 29.75: the result must be empty.
Path genIssue873Like();
// The stand-in for bird1: the closed curve
// r(theta) = 100 + 8 sin(7 theta) + 3 sin(23 theta) plus seeded radial noise of 0.02,
// sampled at n vertices. Lines only.
Path genDigitisedOutline(std::uint64_t seed, int n = 18688);
// A lathe profile (offsetSide): an open path in the plane of the axis (x along the axis,
// y the radius, in mm before scaling), from the centre of the face up the face and along -x at
// radii of 4 to 40, with the given number of features (shoulders up and down, grooves 1 to 5
// wide and 1 to 4 deep, tapers), its interior corners left sharp, chamfered (0.2 to 2) or
// rounded by tangent arcs (radius 0.2 to 2), each at most 0.4 of its shorter leg. Lines and arcs;
// the material is on the left of the direction (towards the axis), the tool on the right.
Path genLatheProfile(Rng& rng, int features, double scale = 1.0);

// ---- Centre form (what CAM programs store) and its decimal encoding.

struct CentreSeg {
    bool  arc = false;
    Point end;
    Point centre;
    bool  clockwise = false;
};
struct CentrePath {
    Point                  start;
    std::vector<CentreSeg> seg;
    bool                   closed = false;    // the last segment ends at start
};
// A full circle (two half arcs) stays two segments.
CentrePath toCentreForm(const Path& path);
// Every coordinate rounded to the given number of decimals, half away from zero: with 6 this
// is a fixed 6-decimal block encoding, after which the two radii of an arc differ by ~1e-6.
CentrePath roundedDecimals(const CentrePath& path, int decimals);
// Back to bulges by bulgeOfCentre(). An arc whose end equals its start becomes a full circle
// as two half arcs. This is the rule Path::arcTo documents, written independently.
Path fromCentreForm(const CentrePath& path);

// ---- Test configuration (CMake cache variables).

const char* dxfDir();        // CAMCLIP_DXF_DIR
const char* sampleDir();     // CAMCLIP_SAMPLE_DIR
const char* sourceDir();     // the CamClip source tree
bool        paranoid();      // CAMCLIP_PARANOID
bool        timingGates();   // CAMCLIP_TIMING_GATES: a time over its budget fails (the reference PC, an Intel Core i9-14900T)
// One run of the reference loop of timing.h, in ms. Compiled once here, so that every test runs
// the same machine code. It reads 2.5 times slower on an efficiency core of the reference PC
// than on a performance core (measured pinned to each).
double      referenceLoopMs();
bool        fileExists(const char* path);

} // namespace test
} // namespace camclip
