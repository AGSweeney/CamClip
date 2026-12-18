// CamClip 1.1. SPDX-License-Identifier: MIT
//
// The arithmetic of one Segment3 (camclip/path3.h; docs/geometry3d.md section 2.3, V6 to V9):
// its derived values, evaluation with its error bound, lifting, boxes and the tolerances of the
// work. Shared by the sources of src/path3.
#pragma once

#include <cstdint>

#include "camclip/path3.h"

namespace camclip {

struct Segment3Access {
    static Segment3 line(Point3 s, Point3 e, const Tag& tag)
    {
        Segment3 x;
        x.m_s = s;
        x.m_e = e;
        x.m_tag = tag;
        return x;
    }
    static Segment3 circular(Point3 s, Point3 e, double cu, double cv, double au, double av, int dir,
                             std::int32_t k, Axis3 axis, const Tag& tag, SegmentKind3 kind)
    {
        Segment3 x;
        x.m_s = s;
        x.m_e = e;
        x.m_cu = cu;
        x.m_cv = cv;
        x.m_au = au;
        x.m_av = av;
        x.m_dir = static_cast<std::int8_t>(dir);
        x.m_turns = k;
        x.m_axis = axis;
        x.m_tag = tag;
        x.m_kind = kind;
        return x;
    }
    static void setBulge(Segment3& x, bool has, double b)
    {
        x.m_hasBulge = has;
        x.m_bulge = has ? b : 0.0;
    }
    static double cu(const Segment3& x) { return x.m_cu; }
    static double cv(const Segment3& x) { return x.m_cv; }
    static double au(const Segment3& x) { return x.m_au; }
    static double av(const Segment3& x) { return x.m_av; }
};

struct Path3Access {
    static Path3 make(const Frame3& f, std::vector<Segment3> segs, bool closed)
    {
        Path3 p;
        p.m_frame = f;
        p.m_segments = std::move(segs);
        p.m_closed = closed;
        return p;
    }
};

namespace detail3 {

constexpr double kU = 0x1p-53;
constexpr double kTwoPi = 6.283185307179586;      // 2 pi rounded (error below 2.5e-16)
constexpr double kPi = 3.141592653589793;

// Coordinates of the plane of an axis: (u, v, w), w along the axis, cyclic (right-handed).
struct UVW {
    double u = 0.0, v = 0.0, w = 0.0;
};
inline UVW toUVW(Point3 p, Axis3 a)
{
    switch (a) {
    case Axis3::X: return {p.y, p.z, p.x};
    case Axis3::Y: return {p.z, p.x, p.y};
    case Axis3::Z: break;
    }
    return {p.x, p.y, p.z};
}
inline UVW toUVW(Vector3 p, Axis3 a) { return toUVW(Point3{p.x, p.y, p.z}, a); }
inline Point3 fromUVW(UVW q, Axis3 a)
{
    switch (a) {
    case Axis3::X: return {q.w, q.u, q.v};
    case Axis3::Y: return {q.v, q.w, q.u};
    case Axis3::Z: break;
    }
    return {q.u, q.v, q.w};
}
inline Vector3 vecFromUVW(UVW q, Axis3 a)
{
    const Point3 p = fromUVW(q, a);
    return {p.x, p.y, p.z};
}

// |(x, y)| (V4.1).
double planeNorm(double x, double y);
// |p - c|^2 - |q - c|^2 in the plane, exact, rounded once.
double squaresDifference(double cu, double cv, double pu, double pv, double qu, double qv);

// Exact signs and correctly rounded values in the plane (u, v) about the centre c.
int crossSign(double cu, double cv, double pu, double pv, double qu, double qv);   // (p - c) x (q - c)
int dotSign(double cu, double cv, double pu, double pv, double qu, double qv);     // (p - c) . (q - c)
double crossRounded(double cu, double cv, double pu, double pv, double qu, double qv);
double dotRounded(double cu, double cv, double pu, double pv, double qu, double qv);
// The class of the angle from p - c to q - c turning in dir: 0 (zero), 1 (0, pi), 2 (pi),
// 3 (pi, 2 pi). Exact.
int angleClass(int dir, double cu, double cv, double pu, double pv, double qu, double qv);
// The angle from p - c to q - c turning in dir, in [0, 2 pi), with its exact class.
double turnAngle(int dir, double cu, double cv, double pu, double pv, double qu, double qv, int& cls);
// Whether the angle of q1 exceeds the angle of q2, both measured from p about c in dir. Exact.
bool angleGreater(int dir, double cu, double cv, double pu, double pv, double q1u, double q1v, double q2u,
                  double q2v);

// The derived values of a valid segment.
struct Geom {
    bool line = true;
    Axis3 axis = Axis3::Z;
    int dir = 0;
    int k = 0;
    UVW S, E;
    // A line: E - S rounded and its length.
    UVW d;
    double len = 0.0;
    // An arc or helix.
    double cu = 0.0, cv = 0.0, au = 0.0, av = 0.0;
    double dSu = 0.0, dSv = 0.0, rS = 0.0;   // S - c rounded, |S - c|
    double dEu = 0.0, dEv = 0.0, rE = 0.0;
    double Xu = 0.0, Xv = 0.0;               // unit toward S
    double Yu = 0.0, Yv = 0.0;               // dir J X: the direction of travel at the start
    double R = 0.0;                          // |a - c|
    double muS = 0.0, muE = 0.0;             // R - |S - c|, R - |E - c|
    int qE = 0;                              // class of the end from the start
    double beta = 0.0, Theta = 0.0, h = 0.0; // the turn to the end, the whole turn, the rise
};

// Validates s (finite, inside the domain, not of zero length, radius and turn count) and
// forms its derived values. False with the reason otherwise.
bool makeGeom(const Segment3& s, Geom& g, Reason3& why);

// The reduced angle (theta t mod 2 pi, up to 4 pi) of a parameter.
double reducedAngle(const Geom& g, double t);

// The local point at t and the bound of its error against the exact curve (V6).
UVW evalLocal(const Geom& g, double t);
double evalBoundLocal(const Geom& g, const UVW& p);
// The local tangent (not normalised) at t.
UVW tangentLocal(const Geom& g, double t);

// Lifting a local point through a frame (as lift() of geometry3.h, bit for bit) and the bound
// of V1.4 for it.
Point3 liftPoint(const Frame3& f, Point3 q);
double liftBound(const Frame3& f, Point3 local, Point3 world);
Vector3 liftVector(const Frame3& f, Vector3 v);

// The world point at t with its error bound against the exact lift of the exact curve.
Point3 evalWorld(const Geom& g, const Frame3& f, double t, double& bound);

// The tight box of the exact curve in the world of f, rounded outward (V9). False when a value
// is not finite.
bool segmentBox(const Geom& g, const Frame3& f, Box3& box);

Box3 unite(const Box3& a, const Box3& b);

// The tolerances of the work on a segment (its local box and its box in the world of f):
// tolerances3 of their union; parameter epsL / length rounded down to a power of two. False
// with the refusal in info otherwise.
bool segmentTolerance(const Geom& g, const Frame3& f, const Options3& opt, Result3Info& info, Box3* box = nullptr);

// The length of the exact curve, rounded (V7).
double segmentLength(const Geom& g);

// A circular segment from its data, in canonical form: a line when the sweep is 0 (k = 0 and
// the end in the direction of the start from c), otherwise an arc (equal w) or a helix.
// ZeroLength when it would be a line of zero length.
bool canonical(Point3 s, Point3 e, double cu, double cv, double au, double av, int dir, std::int32_t k, Axis3 axis,
               const Tag& tag, Segment3& out, Reason3& why);

// ---- Planes (V10 to V12).

// The plane in the coordinates (u, v, w) of an axis, its normal scaled by a power of two
// (largest component in [1, 2); exact, signs unchanged).
struct LocalPlane {
    double mu = 0.0, mv = 0.0, nw = 0.0;
    double pu = 0.0, pv = 0.0, pw = 0.0;
};
LocalPlane localPlaneOf(const Plane3& plane, Axis3 axis);

// The plane function of a helix against an oblique plane (V12), in the scaled normal's units:
// f(t) = D0 + a cos(psi) + b sin(psi) + lin t, psi the reduced angle of t, computed within Ef of
// the exact f(t) of the stored doubles; Fmax bounds |f'|, F2max |f''|, dq the error of the
// stationary points' q = -lin / (Theta hypot(a, b)).
struct ObliqueFunction {
    const Geom* g = nullptr;
    double D0 = 0.0, a = 0.0, b = 0.0, lin = 0.0;
    double Ef = 0.0, Fmax = 0.0, F2max = 0.0, dq = 0.0;
    double value(double t) const;
    // The sign of f at t when Ef proves it, else 0.
    int proven(double t) const;
};
ObliqueFunction obliqueFunction(const Geom& g, const LocalPlane& plane);

template <class T>
Result3<T> refused3(Status3 st, Reason3 why)
{
    Result3<T> r;
    r.status = st;
    r.reason = why;
    return r;
}

} // namespace detail3
} // namespace camclip
