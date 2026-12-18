// CamClip 1.1. SPDX-License-Identifier: MIT
//
// 3D frames, primitives and the 3D result type (docs/geometry3d.md: conventions section 2, the
// result section 3, tolerances and domain section 4, guarantees V1 to V5).
//
// Opt-in: camclip/camclip.h does not include this header; camclip/camclip3d.h does.
//
// Conventions:
//
//   Doubles in caller units, radians, right-handed frames, positive rotation by the right-hand
//   rule. A translation moves points only: vectors are rotated, never translated.
//   compose(A, B) is A after B: compose(A, B)(p) = A(B(p)). inverse(T)(p) = R^T (p - t).
//   A Frame3 is its local-to-world transform: lift (local to world) p = o + (px x + py y + pz z),
//   the offset vector summed first and added to the origin once; project (world to local)
//   pl = (x . (p - o), y . (p - o), z . (p - o)).
//
//   The 3D domain: every stored coordinate (a point, a frame origin, a translation) is finite
//   with |x| <= 2^250; a direction (a normal, an axis, a hint) is finite and not zero, of any
//   size (it is scaled by a power of two before any product); a caller tolerance is 0 or in
//   [2^-250, 2^250]. A function that can refuse its input returns a Result3 and answers input
//   outside the domain with Status3::InvalidInput and no value, never with an empty value. The
//   vector arithmetic below (operators, dot, cross, norm, distance) returns bare values: defined
//   for all finite input, with the bounds of V4 inside the domain. A bound of V1 to V4 holds for
//   every point of the domain, subnormal coordinates included: where products can underflow it
//   carries an absolute term in 2^-1074.
//
//   Exact decisions (sideOf, relation, parallel, handedness, the refusal of a collinear hint)
//   are signs of polynomials in the caller's doubles, never of rounded unit vectors.
//
// No function throws except std::bad_alloc; every function is re-entrant and safe to call
// from several threads on shared const inputs.
#pragma once

#include <cstdint>
#include <optional>
#include <vector>

#include "options.h"

namespace camclip {

// ---- Points and vectors.

struct Vector3 {
    double x = 0.0, y = 0.0, z = 0.0;
};

struct Point3 {
    double x = 0.0, y = 0.0, z = 0.0;
};

inline bool operator==(Vector3 a, Vector3 b) noexcept { return a.x == b.x && a.y == b.y && a.z == b.z; }
inline bool operator!=(Vector3 a, Vector3 b) noexcept { return !(a == b); }
inline bool operator==(Point3 a, Point3 b) noexcept { return a.x == b.x && a.y == b.y && a.z == b.z; }
inline bool operator!=(Point3 a, Point3 b) noexcept { return !(a == b); }

// One IEEE operation per component.
inline Vector3 operator-(Point3 a, Point3 b) noexcept { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Point3  operator+(Point3 p, Vector3 v) noexcept { return {p.x + v.x, p.y + v.y, p.z + v.z}; }
inline Point3  operator-(Point3 p, Vector3 v) noexcept { return {p.x - v.x, p.y - v.y, p.z - v.z}; }
inline Vector3 operator+(Vector3 a, Vector3 b) noexcept { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vector3 operator-(Vector3 a, Vector3 b) noexcept { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vector3 operator-(Vector3 a) noexcept { return {-a.x, -a.y, -a.z}; }
inline Vector3 operator*(double s, Vector3 v) noexcept { return {s * v.x, s * v.y, s * v.z}; }
inline Vector3 operator*(Vector3 v, double s) noexcept { return {v.x * s, v.y * s, v.z * s}; }

// (a.x b.x + a.y b.y) + a.z b.z, and the cross product, each component as written.
inline double dot(Vector3 a, Vector3 b) noexcept { return (a.x * b.x + a.y * b.y) + a.z * b.z; }
inline Vector3 cross(Vector3 a, Vector3 b) noexcept
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

// |v| without overflow or underflow of the squares: the vector is scaled by a power of two to
// its largest component first (V4.1). Infinite only if |v| is beyond the doubles.
double norm(Vector3 v) noexcept;
// norm(a - b): the difference rounded once per component (V4.4).
double distance(Point3 a, Point3 b) noexcept;

// ---- Boxes, lines and planes (plain data; functions check what they use).

struct Box3 {                         // empty when a max is below its min
    double xmin = 0.0, ymin = 0.0, zmin = 0.0, xmax = -1.0, ymax = -1.0, zmax = -1.0;
    bool empty() const noexcept { return xmax < xmin || ymax < ymin || zmax < zmin; }
};

struct Line3 {                        // the finite segment from a to b
    Point3 a, b;
};

struct Plane3 {                       // the points q with normal . (q - point) = 0; the normal
    Point3  point;                    // need not be a unit vector, and is not normalised for
    Vector3 normal;                   // any exact decision
};

// ---- The 3D result (docs/geometry3d.md section 3).

enum class Status3 : std::uint8_t {
    Ok,              // every check passed; value present
    Repaired,        // value present and holds its guarantees; a nested operation repaired
    Unsupported,     // valid input the representation cannot hold
    InvalidInput,    // outside the domain, or violating a stated precondition
    NumericFailure,  // a decision could not be made within its bound, or a nested operation fell back
    ResourceLimit    // a caller's cap (Limits3)
};

enum class Reason3 : std::uint8_t {
    None,
    NonFinite,             // a NaN or an infinity
    OutsideDomain,         // a coordinate, extent or tolerance outside the 3D domain, or a result
                           // that would leave it
    ZeroVector,            // a direction (normal, axis, hint) that is zero
    CollinearAxes,         // a hint collinear with the normal, or three axes of determinant 0
    LeftHanded,            // three axes, or a matrix, of negative determinant
    NotOrthonormal,        // three axes or a matrix not orthonormal within the angular tolerance
    PlanarDomain,          // a planar input formed by a 3D operation is outside the planar domain
    NestedFallback,        // a nested planar operation returned Fallback
    NestedInvalidInput,    // a nested planar operation refused input that passed the planar
                           // domain check (a library defect)
    // Paths (camclip/path3.h).
    ZeroLength,            // a segment whose exact curve is one point
    ZeroRadius,            // an arc or helix whose centre is at its start, end or radius point
    TooManyTurns,          // a turn count outside [0, 2^14)
    Discontinuous,         // a segment that does not start where the one before it ends
    BadParameter,          // a parameter, length or level outside its range
    NotCoplanar,           // a segment off the plane of a planar path, or turning about another axis
    NotRepresentable,      // a curve the target form cannot hold (repeated turns, a centre
                           // beyond the domain)
    NotJoinable,           // two segments that are not pieces of one segment
    UnresolvedContact,     // a contact with a plane that the error bound cannot decide
    // Layered solids (camclip/layered_solid.h).
    FrameMismatch,         // operands in different frames
    NotSorted,             // slabs not sorted by level, or overlapping
    UnusableRegion,        // a region whose status is Fallback or InvalidInput
    // Cutter sweeps (camclip/sweep3.h).
    NotConstantLevel,      // a cutting move whose tip level changes along it (a ramp, a helix
                           // with rise, an arc about another axis) and is not a plunge
    UnsupportedProfile,    // a cutter profile other than a flat end
    TiltedAxis,            // a cutter axis other than the +z axis of the stock's frame
    CutterBelowTolerance   // with Ok or Repaired: the cutter radius is at most twice the reported
                           // length tolerance, so its footprint may be coarsened or empty
};

const char* statusText(Status3 s) noexcept;
const char* reasonText(Reason3 r) noexcept;

// The tolerances an operation used (section 4): length (caller units), angle (radians),
// parameter (dimensionless; 0 where no segment is involved).
struct Tolerance3 {
    double length = 0.0, angle = 0.0, parameter = 0.0;
};

// A planar Report of a nested operation, with the slab and the operation of a batch it
// belongs to (-1: none).
struct NestedReport {
    Report       report;
    std::int64_t slab = -1;
    std::int64_t operation = -1;
};

// Everything of a Result3 except its value.
struct Result3Info {
    Status3      status = Status3::InvalidInput;   // a default Result3 holds no value
    Reason3      reason = Reason3::None;
    Tolerance3   tolerance;
    std::int64_t segment = -1;      // the failing segment of a path, or -1
    std::int64_t slab = -1;         // the failing slab of a solid, or -1
    std::int64_t operation = -1;    // the failing operation of a batch, or -1
    double       tLow = 0.0, tHigh = 0.0;   // an unresolved contact: its parameter interval
    Report       totals;            // every nested Report summed; status the worst of them
    std::vector<NestedReport> nested;   // every nested Report, in order
};

// value is present if and only if status is Ok or Repaired. A valid empty answer is Ok with an
// empty value (an empty box, an empty list); an invalid request is InvalidInput with none.
template <class T>
struct Result3 : Result3Info {
    std::optional<T> value;
    bool hasValue() const noexcept { return value.has_value(); }
};

struct Options3 {
    double eps = 0.0;               // 0: automatic. In [2^-250, 2^250]: honoured down to
                                    // minTolerance3() of the box of work
};

// Caps of the caller (0: no cap). Exceeding one gives Status3::ResourceLimit; count caps are
// checked before allocation.
struct Limits3 {
    std::int64_t segments = 0;
    std::int64_t turns = 0;
    std::int64_t contacts = 0;
    std::int64_t slabs = 0;
    std::int64_t bytes = 0;
};

// ---- Tolerances (section 4). For a box with an extent let M be half its 3D diagonal rounded up
// to a power of two (exactly) and X its largest coordinate size:
//
//   tolerance3(box)    = max(M 2^-32, 32 ulp(X), 2^-1018)
//   minTolerance3(box) = max(M 2^-36, 32 ulp(X), 2^-1022)
//
// both powers of two. A box without an extent (an empty box, a box of one point) gives Ok with
// 0. InvalidInput, with no value, for a box with a coordinate that is not finite (NonFinite) or
// beyond 2^250 (OutsideDomain), an empty box included, and for a box whose half diagonal is
// outside [2^-250, 2^250] (OutsideDomain).
// tolerances3 gives the effective tolerances for a caller's Options3: length eps (automatic,
// or the caller's honoured down to minTolerance3), angle min(e / M, 2^-16) with e = M 2^-32
// (automatic) or max(caller eps, M 2^-36), parameter 0. The box is checked as above, and an eps
// outside the domain is InvalidInput. A box without an extent gives Ok with the length the
// caller's eps (0 when automatic) and the angle and parameter 0.
Result3<double> tolerance3(const Box3& box);
Result3<double> minTolerance3(const Box3& box);
Result3<Tolerance3> tolerances3(const Box3& box, const Options3& opt = Options3());

// The box of the points (Ok and empty for no points); InvalidInput for a point outside the domain.
Result3<Box3> bounds3(const std::vector<Point3>& points);
Result3<Box3> bounds3(const Line3& line);

// ---- Directions (V4).

// v / |v| through the scaled vector: InvalidInput for a zero or non-finite v.
Result3<Vector3> unitVector(Vector3 v);

// ---- Exact predicates on caller doubles (V3).

// Whether a and b are parallel or anti-parallel (a x b = 0 exactly). InvalidInput for a zero or
// non-finite vector.
Result3<bool> parallel(Vector3 a, Vector3 b);
// The sign of det[x y z] (1: right-handed, -1: left-handed, 0: coplanar). InvalidInput for a
// non-finite vector.
Result3<int> handedness(Vector3 x, Vector3 y, Vector3 z);
// The side of q against the plane: the sign of normal . (q - point), exact.
Result3<int> sideOf(const Plane3& plane, Point3 q);

enum class PlaneRelation3 : std::uint8_t {
    Crossing,             // the planes meet in a line
    Parallel,             // distinct, normals in the same direction
    AntiParallel,         // distinct, normals in opposite directions
    Coincident,           // the same plane, normals in the same direction
    CoincidentOpposite    // the same plane, normals in opposite directions
};
Result3<PlaneRelation3> relation(const Plane3& a, const Plane3& b);

enum class LineRelation3 : std::uint8_t {
    Crossing,             // the segment meets the plane in one point (an end included)
    Missing,              // not parallel, both ends strictly on one side
    Parallel,             // parallel to the plane and off it (a zero-length line: its one point
                          // off the plane)
    InPlane               // the whole segment lies in the plane
};
Result3<LineRelation3> relation(const Line3& line, const Plane3& plane);

// ---- Signed distance (V4.5): normal / |normal| . (q - point), within 11 u |q - point| + 2^-1070.
Result3<double> signedDistance(const Plane3& plane, Point3 q);

// ---- Rigid transforms (section 2.2, V2): T(p) = R p + t, R a rotation (orthonormal,
// determinant +1), stored row-major.

class RigidTransform3 {
public:
    RigidTransform3() noexcept;                     // the identity
    double  rotation(int row, int col) const noexcept { return m_r[3 * row + col]; }
    Vector3 translation() const noexcept { return m_t; }
    friend bool operator==(const RigidTransform3& a, const RigidTransform3& b) noexcept;
    friend bool operator!=(const RigidTransform3& a, const RigidTransform3& b) noexcept { return !(a == b); }

private:
    friend struct RigidTransform3Access;
    double  m_r[9];
    Vector3 m_t;
};

// p -> p + t.
Result3<RigidTransform3> translation3(Vector3 t);
// The rotation by angle radians about the line through about with direction axis (right-hand
// rule). |angle| <= 8 pi is realised within V2.6; a larger angle is reduced by std::sin and
// std::cos, which bound nothing there.
Result3<RigidTransform3> rotation3(Vector3 axis, double angle, Point3 about = Point3());
// A caller matrix (row-major) and translation: accepted when det > 0 (exact sign) and
// max |R^T R - I| <= 2^-32; the matrix is orthonormalised and used. deviation, if given,
// receives max |R^T R - I| of the caller's matrix, also when refused: within
// 4 u + 5 u dev + 2^-1072 of the exact deviation dev (V2.5), +infinity where the exact deviation
// is beyond the doubles, NaN only for a matrix or translation that is not finite.
Result3<RigidTransform3> rigidTransform3(const double rowMajor[9], Vector3 t,
                                         double* deviation = nullptr);
// A after B; the rotation re-orthonormalised (two Gram-Schmidt passes on its columns).
Result3<RigidTransform3> compose(const RigidTransform3& a, const RigidTransform3& b);
// p -> R^T p - R^T t.
Result3<RigidTransform3> inverse(const RigidTransform3& t);
Result3<Point3>  apply(const RigidTransform3& t, Point3 p);
Result3<Vector3> apply(const RigidTransform3& t, Vector3 v);   // rotation only

// ---- Frames (section 2.1, V1).

class Frame3 {
public:
    Frame3() noexcept;                              // the world: origin 0, axes x, y, z
    Point3  origin() const noexcept { return m_o; }
    Vector3 xAxis() const noexcept { return m_x; }
    Vector3 yAxis() const noexcept { return m_y; }
    Vector3 zAxis() const noexcept { return m_z; }
    RigidTransform3 toWorld() const noexcept;       // R = [x y z], t = origin (stored data)
    // Its inverse: R^T, -R^T origin rounded. InvalidInput (OutsideDomain) when that translation
    // leaves the domain (an origin near 2^250 off the axes).
    Result3<RigidTransform3> toLocal() const;
    // Equal origins and derived axes, bit for bit.
    friend bool operator==(const Frame3& a, const Frame3& b) noexcept;
    friend bool operator!=(const Frame3& a, const Frame3& b) noexcept { return !(a == b); }

private:
    friend struct Frame3Access;
    Point3  m_o;
    Vector3 m_x, m_y, m_z;
};

// The frame with z along normal and x along the component of xHint perpendicular to the normal
// (formed exactly from the caller's doubles, then rounded), y = z x x. InvalidInput for a
// zero or non-finite normal or hint, a hint collinear with the normal (exact), or an origin
// outside the domain.
Result3<Frame3> makeFrame(Point3 origin, Vector3 normal, Vector3 xHint);
// Three caller axes: refused when not right-handed (exact sign of det; 0 is CollinearAxes) or
// when a pairwise cosine exceeds 2^-32; accepted axes give makeFrame(origin, z, x).
Result3<Frame3> makeFrame(Point3 origin, Vector3 x, Vector3 y, Vector3 z);

// Local to world and world to local (V1). Points translate, vectors only rotate.
Result3<Point3>  lift(const Frame3& frame, Point3 local);
Result3<Vector3> lift(const Frame3& frame, Vector3 local);
Result3<Point3>  project(const Frame3& frame, Point3 world);
Result3<Vector3> project(const Frame3& frame, Vector3 world);

} // namespace camclip
