// CamClip 1.1. SPDX-License-Identifier: MIT
//
// 3D paths of lines, circular arcs and constant-pitch helices (docs/geometry3d.md: segments
// section 2.3, guarantees V6 to V14).
//
// Opt-in: camclip/camclip.h does not include this header; camclip/camclip3d.h does.
//
// A Segment3 holds doubles in the local coordinates of the frame of its path. An arc or helix
// turns about one local axis (Axis3); below its coordinates are written (u, v, w) with w along
// the axis: (x, y, z) for Z, (y, z, x) for X, (z, x, y) for Y (cyclic, so right-handed). Its
// data are the start S and end E, the centre c and the radius point a in the (u, v) plane, the
// direction (+1 counter-clockwise seen from +axis, -1 clockwise) and k whole extra turns. Its
// exact curve, the reference of every bound, is defined by those doubles alone:
//
//   r = |a - c|, X = (S - c) / |S - c| and Y = N x X in the (u, v) plane, N the axis;
//   beta in [0, 2 pi): the angle from S - c to E - c turning in the direction;
//   theta = direction (beta + 2 pi k), h = E.w - S.w, origin = (c, S.w);
//   P(t) = origin + r cos(theta t) X + r sin(theta t) Y + h t N, t in [0, 1];
//   length = hypot(r theta, h).
//
// The curve starts at S and ends at E when both are at distance r from c (the builders take
// a = S); otherwise its ends are the points of the circle in the directions of S and E, and the
// radial differences are the mismatch the builder reports. Turns are explicit: equal end points
// never imply a turn. Canonical forms are decided on the stored doubles: S.w == E.w is an arc,
// a sweep of 0 (k = 0 and E - c a positive multiple of S - c) is a line from S to E, anything
// else a helix. A segment of zero length (a line with S == E) is refused by the builders and by
// every operation that returns a Result3 (reversed() checks nothing).
//
// Every function that can refuse its input returns a Result3 (geometry3.h). No function throws
// except std::bad_alloc; every function is re-entrant and safe to call from several threads.
#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "geometry3.h"
#include "types.h"

namespace camclip {

enum class SegmentKind3 : std::uint8_t { Line, Arc, Helix };
enum class Axis3 : std::uint8_t { X, Y, Z };

// Whole extra turns of one segment: 0 to kMaxTurns3 - 1.
inline constexpr std::int32_t kMaxTurns3 = 16384;

class Segment3 {
public:
    Segment3() noexcept;                              // a line of zero length at the origin
    SegmentKind3 kind() const noexcept { return m_kind; }
    Point3 start() const noexcept { return m_s; }
    Point3 end() const noexcept { return m_e; }
    Axis3  axis() const noexcept { return m_axis; }   // Z for a line
    // The centre and the radius point on the start plane (w = start's); a line: its start.
    Point3 centre() const noexcept;
    Point3 anchor() const noexcept;
    int    direction() const noexcept { return m_dir; }   // +1, -1; 0 for a line
    std::int32_t turns() const noexcept { return m_turns; }
    const Tag& tag() const noexcept { return m_tag; }
    // A segment lifted from a planar arc or line keeps its planar bulge, which planarPath
    // returns unchanged when the segment comes back to its plane in the same frame.
    bool   hasPlanarBulge() const noexcept { return m_hasBulge; }
    double planarBulge() const noexcept { return m_bulge; }
    // Equal stored data, bit for bit (the tag included).
    friend bool operator==(const Segment3& a, const Segment3& b) noexcept;
    friend bool operator!=(const Segment3& a, const Segment3& b) noexcept { return !(a == b); }

private:
    friend struct Segment3Access;
    Point3 m_s, m_e;
    double m_cu = 0.0, m_cv = 0.0, m_au = 0.0, m_av = 0.0;
    double m_bulge = 0.0;
    Tag    m_tag;
    std::int32_t m_turns = 0;
    SegmentKind3 m_kind = SegmentKind3::Line;
    Axis3  m_axis = Axis3::Z;
    std::int8_t m_dir = 0;
    bool   m_hasBulge = false;
};

// ---- Builders.

// The line from start to end. InvalidInput for start == end (ZeroLength), a coordinate that is
// not finite or beyond 2^250.
Result3<Segment3> line3(Point3 start, Point3 end, Tag tag = Tag());

// An arc or helix about axis through centre (its coordinates along the axis are ignored), from
// start to end, clockwise or not, with turns whole extra turns; the radius point is start
// (Path::arcTo keeps the end point and takes the mean radius; here the curve is the circle
// through start and ends in the direction of end). mismatch, if given, receives
// | |end - centre| - |start - centre| | in the plane of the circle, also when refused (NaN when
// a coordinate is refused as not finite or beyond 2^250). Canonical forms as above (an arc, a
// line or a helix). InvalidInput: a coordinate not finite or beyond 2^250 (the centre's
// axial coordinate is not read); turns outside [0, kMaxTurns3)
// (TooManyTurns); centre at start or end in the plane (ZeroRadius); a line of zero length.
// The RS274 turn word P counts turns: turns = P - 1 when the planar ends differ, P when they
// are equal (P absent means 1).
Result3<Segment3> arc3(Point3 start, Point3 end, Point3 centre, bool clockwise,
                       std::int32_t turns = 0, Axis3 axis = Axis3::Z, Tag tag = Tag(),
                       double* mismatch = nullptr);

// The plan form of an arc or helix, every member rounded from the exact values (local
// coordinates): origin on the axis in the start plane, x toward the start, n along the axis,
// y = n x x, radius r > 0, signed sweep theta (positive counter-clockwise about n), signed rise
// h. InvalidInput for a line.
struct HelixForm3 {
    Point3  origin;
    Vector3 x, y, n;
    double  radius = 0.0, sweep = 0.0, rise = 0.0;
};
Result3<HelixForm3> helixForm(const Segment3& s);

// ---- One segment. Points, tangents and boxes are given in the world of frame (the identity
// by default: the local coordinates themselves); planes are in the local coordinates.

// The point at parameter t in [0, 1] (V6). t = 0 is S and t = 1 is E bit for bit wherever the
// curve passes through them.
Result3<Point3>  pointAt(const Segment3& s, double t, const Frame3& frame = Frame3());
// The unit tangent at t, in the direction of travel (V6.3).
Result3<Vector3> tangentAt(const Segment3& s, double t, const Frame3& frame = Frame3());
// hypot(r theta, h) (V7.1).
Result3<double>  length(const Segment3& s);
// The parameter at arc length d from the start, d in [0, length(s)] (constant speed: d / L).
Result3<double>  parameterAt(const Segment3& s, double d);
// The tight box of the exact curve, rounded outward (V9).
Result3<Box3>    bounds3(const Segment3& s, const Frame3& frame = Frame3());

// The same curve traversed backward: (S, E, direction) -> (E, S, -direction), c, a, k and the
// tag kept, a planar bulge negated. Exact: reversed(reversed(s)) == s. It does not validate s.
Segment3 reversed(const Segment3& s) noexcept;

// The pieces [0, t] and [t, 1], t in (0, 1), sharing the computed point at t bit for bit (V8).
// An arc or helix keeps its centre, radius point, axis, direction and tag in both pieces (both
// are arcs or helices, never lines), whose turn counts are exact: join() gives the original
// back bit for bit (without its planar bulge, which the pieces do not carry). InvalidInput for
// t so close to an end in turning angle that the point rounds onto it (a line: ZeroLength) or
// onto its ray, or beyond it (BadParameter): the shorter piece is then shorter than
// pi E (1 + |h| / (r theta)), E the evaluation bound (V6). A small radius far from the origin
// turns coarsely: E / r can reach a large angle; for r below E the point can round onto the
// axis (NumericFailure, ZeroRadius).
Result3<std::pair<Segment3, Segment3>> split(const Segment3& s, double t);
// The split where the axial coordinate (local w of a helix or of a line along any axis: the
// coordinate of axis) equals level, strictly between the ends: the split point has that
// coordinate bit for bit. BadParameter when the level is not strictly between them; refused as
// split() within rounding of an end, with 2 E in place of E (the level replaces a coordinate).
Result3<std::pair<Segment3, Segment3>> splitAtLevel(const Segment3& s, double level,
                                                    Axis3 axis = Axis3::Z);
// The piece [t0, t1], 0 <= t0 < t1 <= 1; its ends are pointAt(t0) and pointAt(t1) (S and E at
// 0 and 1). ZeroLength when the piece would be one point, BadParameter when an end rounds onto
// the other's ray or beyond it in turning angle (as split).
Result3<Segment3> trim(const Segment3& s, double t0, double t1);
// The segment of which a and b are consecutive pieces: a ends where b starts (bit for bit);
// arcs and helices with the same axis, direction, centre, radius point and tag, lines with the
// same tag. The joined segment is a's start, b's end and the exact sum of the turns. The joint
// must lie on it within eps + 8 E (eps the length tolerance of the two pieces' boxes, E the
// joined segment's evaluation bound at the joint, V6): for a helix its axial misfit at its own
// turning angle times r theta / length (the distance across the pitch), for lines its distance
// from the line segment from a's start to b's end; otherwise NotJoinable. Every split() or
// splitAtLevel() joins back.
Result3<Segment3> join(const Segment3& a, const Segment3& b, const Options3& opt = Options3());

// ---- Contacts with a plane (V10 to V12). The plane is in the local coordinates of the segment.

enum class ContactKind3 : std::uint8_t {
    Crossing,      // the curve meets the plane at one parameter (it changes side, or an end is on it)
    Tangent,       // the curve touches the plane and stays on one side
    Coincident     // the curve lies in the plane over [tLow, tHigh]
};

struct Contact3 {
    std::int64_t segment = -1;     // index in the path (-1 for one segment)
    ContactKind3 kind = ContactKind3::Crossing;
    // The parameter reported: 0 or 1 only for an exact contact at that end (then tLow == tHigh ==
    // t); any other contact reports t strictly inside (0, 1), within [tLow, tHigh].
    double t = 0.0;
    double tLow = 0.0, tHigh = 0.0;   // the exact contact lies in [tLow, tHigh] (V11, V12)
    Point3 point;                  // pointAt(t) in the world of the frame
};

// Every contact of the segment with the plane, in nondecreasing t. Lines, arcs (against any
// plane) and helices against a plane perpendicular or parallel to their axis are decided
// exactly (V10); a helix against an oblique plane by bracketing (V12): a contact the error
// bound cannot decide is NumericFailure (UnresolvedContact) with tLow, tHigh. ResourceLimit
// when the contacts could exceed limits.contacts (checked before allocation, against the most
// the case can have: 1 for a line or a plane perpendicular to the axis, 2 (k + 1) for an arc or
// a plane parallel to the axis, 2 (k + 3) + 1 for an oblique plane).
Result3<std::vector<Contact3>> intersect(const Segment3& s, const Plane3& localPlane,
                                         const Frame3& frame = Frame3(),
                                         const Options3& opt = Options3(),
                                         const Limits3& limits = Limits3());

// ---- Paths.

class Path3 {
public:
    Path3() = default;                                // empty, open, in the world frame
    const Frame3& frame() const noexcept { return m_frame; }
    bool closed() const noexcept { return m_closed; }
    const std::vector<Segment3>& segments() const noexcept { return m_segments; }
    std::size_t size() const noexcept { return m_segments.size(); }

private:
    friend struct Path3Access;
    Frame3 m_frame;
    std::vector<Segment3> m_segments;
    bool m_closed = false;
};

// A path in frame: each segment starts where the one before ends, bit for bit (closed: the
// first starts where the last ends); no link is inserted. InvalidInput: a gap (Discontinuous,
// segment index), a segment of zero length, a box of work outside the domain. ResourceLimit:
// more segments than limits.segments or a turn count above limits.turns.
Result3<Path3> makePath3(const Frame3& frame, const std::vector<Segment3>& segments,
                         bool closed = false, const Limits3& limits = Limits3());

Result3<double> length(const Path3& path);
Result3<Box3>   bounds3(const Path3& path);                      // world, tight (V9)
Result3<Point3> pointAt(const Path3& path, std::size_t segment, double t);       // world
// The path in frame compose(t, frame): every segment's stored data unchanged bit for bit.
Result3<Path3>  transformed(const Path3& path, const RigidTransform3& t);
Result3<Path3>  reversed(const Path3& path);
// The contacts of every segment, in order of segment and parameter; a contact at a joint is
// reported by each segment that has it (segment i at t = 1, segment i + 1 at t = 0). Points in
// world coordinates. ResourceLimit (with the segment) when a segment could exceed
// limits.contacts alone, or the contacts so far with its own would.
Result3<std::vector<Contact3>> intersect(const Path3& path, const Plane3& localPlane,
                                         const Options3& opt = Options3(),
                                         const Limits3& limits = Limits3());
// A world plane in the local coordinates of frame (its point projected, its normal rotated;
// within V1 of the exact plane).
Result3<Plane3> project(const Frame3& frame, const Plane3& worldPlane);

// ---- Planar paths (V13).

// The planar path as a Path3 in frame at local z = level: lines and arcs about +z (counter-
// clockwise for a positive bulge), each keeping its bulge and tag, and the closed flag. The
// last vertex of an open path starts no segment: only its point is used (its bulge and tag are
// not carried), and a path of one vertex has no segment. InvalidInput: a planar path outside
// the planar domain, a segment of zero length; Unsupported (NotRepresentable, with the
// segment): an arc whose rounded centre is beyond the domain or on an end of its chord.
Result3<Path3> liftPath(const Path& planar, const Frame3& frame, double level = 0.0);
// The planar path of a Path3 lying in the plane z = level of frame: every end (carried over
// from another frame, V1) within the length tolerance of the plane, every arc's axis parallel
// to z within the angular tolerance (in the path's own frame: about z), else NotCoplanar. A
// segment in the path's own frame with both ends at the level exactly keeps its planar bulge
// bit for bit; others get bulge tan(sweep / 4); a whole turn (k = 1, beta = 0) becomes two half
// arcs. Unsupported (NotRepresentable): more than one whole turn, a turn and a partial one.
Result3<Path> planarPath(const Path3& path, const Frame3& frame, double level = 0.0,
                         const Options3& opt = Options3());

// ---- Tessellation (opt-in, V14).

// Points of a polyline within deviation of the exact curve and the curve within deviation of
// it (Hausdorff), the ends kept: one chord per line, ceil(|theta| / D) chords per arc or helix
// with D = min(pi / 2, sqrt(8 (deviation - E) / r)) (1 - 2^-40), E the segment's evaluation
// bound (V6, at most epsL / 2). InvalidInput (BadParameter) for a deviation outside
// [epsL, 2^250] or not above 2 E. ResourceLimit when the chords would exceed limits.segments
// or 2^30 (checked before allocation).
Result3<std::vector<Point3>> tessellate(const Segment3& s, double deviation,
                                        const Frame3& frame = Frame3(),
                                        const Limits3& limits = Limits3());
// The whole path in world coordinates, a closed path without its first point repeated. Its
// chords are its consecutive points (and for a closed path the closing chord, back to the
// first); a joint whose two ends differ adds the chord between them. ResourceLimit (with the
// segment) when they would exceed limits.segments (each segment checked before allocation).
Result3<std::vector<Point3>> tessellate(const Path3& path, double deviation,
                                        const Limits3& limits = Limits3());

} // namespace camclip
