// CamClip 1.1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: ramps, helices and curved cutters (camclip/experimental/ramp3.h).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <utility>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/experimental/ramp3.h"
#include "camclip/sweep.h"
#include "geometry3/nested3.h"
#include "ramp3/bounds3.h"
#include "sweep3/cut3.h"

namespace camclip {

namespace detail3 {
namespace {
thread_local PathBoundsForTest* t_pathBounds = nullptr;
}
void setPathBoundsForTest(PathBoundsForTest* sink) noexcept { t_pathBounds = sink; }
} // namespace detail3

namespace experimental {

Tool3 toolOf(const Cutter3& cutter) noexcept
{
    Tool3 t;
    t.profile = cutter.profile;
    t.radius = cutter.radius;
    t.length = cutter.length;
    t.axis = cutter.axis;
    if (cutter.profile == CutterProfile3::BallEnd)
        t.corner = cutter.radius;
    return t;
}

double toolCurvedHeight(const Tool3& tool) noexcept
{
    switch (tool.profile) {
    case CutterProfile3::FlatEnd:
        return 0.0;
    case CutterProfile3::BallEnd:
        return tool.radius;
    case CutterProfile3::BullNose:
        return tool.corner;
    case CutterProfile3::Drill:
        return tool.radius / std::tan(0.5 * tool.angle);
    }
    return 0.0;
}

double toolRadiusAt(const Tool3& tool, double u) noexcept
{
    if (!(u >= 0.0) || !(u < tool.length))
        return 0.0;
    const double r = tool.radius;
    switch (tool.profile) {
    case CutterProfile3::FlatEnd:
        return r;
    case CutterProfile3::BallEnd:
        return u >= r ? r : std::min(r, std::sqrt(u * (2.0 * r - u)));
    case CutterProfile3::BullNose: {
        const double c = tool.corner;
        return u >= c ? r : std::min(r, (r - c) + std::sqrt(u * (2.0 * c - u)));
    }
    case CutterProfile3::Drill: {
        const double k = std::tan(0.5 * tool.angle);
        return std::min(r, u * k);
    }
    }
    return 0.0;
}

namespace {

constexpr std::int64_t kDefaultSlabCap = std::int64_t(1) << 20;
constexpr double kRhoDown = 1.0 - 0x1p-44;   // rho rounded toward the inner bound
constexpr double kRhoUp = 1.0 + 0x1p-44;     // and toward the outer one

// The smallest double not below the exact a + b, and the largest not above it (TwoSum).
double sumUp(double a, double b)
{
    const double s = a + b;
    const double bb = s - a;
    const double err = (a - (s - bb)) + (b - bb);
    return err > 0.0 ? std::nextafter(s, HUGE_VAL) : s;
}

double sumDown(double a, double b)
{
    const double s = a + b;
    const double bb = s - a;
    const double err = (a - (s - bb)) + (b - bb);
    return err < 0.0 ? std::nextafter(s, -HUGE_VAL) : s;
}

void refuse(Result3Info& r, Status3 st, Reason3 why, std::int64_t slab = -1)
{
    r.status = st;
    r.reason = why;
    r.slab = slab;
}

bool positiveFinite(double v) { return std::isfinite(v) && v > 0.0 && v <= 0x1p250; }

// The tool: InvalidInput for its numbers, Unsupported for its axis.
bool checkTool(const Tool3& t, Result3Info& res)
{
    if (!positiveFinite(t.radius) || !positiveFinite(t.length)) {
        refuse(res, Status3::InvalidInput, Reason3::BadParameter);
        return false;
    }
    const Vector3 a = t.axis;
    if (!std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(a.z)) {
        refuse(res, Status3::InvalidInput, Reason3::NonFinite);
        return false;
    }
    if (!(a.x == 0.0 && a.y == 0.0 && a.z > 0.0)) {
        refuse(res, Status3::Unsupported, Reason3::TiltedAxis);
        return false;
    }
    switch (t.profile) {
    case CutterProfile3::FlatEnd:
        break;
    case CutterProfile3::BallEnd:
        if (t.corner != t.radius && t.corner != 0.0) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
        break;
    case CutterProfile3::BullNose:
        if (!(t.corner > 0.0 && t.corner <= t.radius)) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
        break;
    case CutterProfile3::Drill:
        if (!(t.angle > 0.0 && t.angle < 3.14159265358979)) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
        break;
    default:
        refuse(res, Status3::Unsupported, Reason3::UnsupportedProfile);
        return false;
    }
    const double hc = toolCurvedHeight(t);
    if (!(hc < t.length) || !std::isfinite(hc)) {
        refuse(res, Status3::InvalidInput, Reason3::BadParameter);
        return false;
    }
    return true;
}

// A piece of the move: nothing, one point, or a segment.
struct Piece {
    enum Kind { None, Point, Curve } kind = None;
    Point3 at;
    Segment3 seg;
};

// The piece of seg (ascending: start.z <= end.z) whose tip level lies in [lo, hi]. A split that
// the path layer refuses as within rounding of an end keeps that end (the tip-level margin
// covers it) or, for a piece within rounding of one end, gives that end's point.
Piece pieceBetween(const Segment3& seg, double lo, double hi)
{
    Piece p;
    const double z0 = seg.start().z, z1 = seg.end().z;
    lo = std::max(lo, z0);
    hi = std::min(hi, z1);
    if (lo > hi)
        return p;
    if (z0 == z1) {
        p.kind = Piece::Curve;
        p.seg = seg;
        return p;
    }
    if (lo == hi) {
        const Result3<Point3> q = pointAt(seg, (lo - z0) / (z1 - z0));
        if (q.hasValue()) {
            p.kind = Piece::Point;
            p.at = *q.value;
        }
        return p;
    }
    Segment3 s = seg;
    if (lo > z0) {
        const auto r = splitAtLevel(s, lo, Axis3::Z);
        if (r.hasValue()) {
            s = r.value->second;
        } else if (z1 - lo < lo - z0) {
            p.kind = Piece::Point;
            p.at = seg.end();
            return p;
        }
    }
    if (hi < s.end().z) {
        const auto r = splitAtLevel(s, hi, Axis3::Z);
        if (r.hasValue()) {
            s = r.value->first;
        } else if (hi - s.start().z < s.end().z - hi) {
            p.kind = Piece::Point;
            p.at = s.start();
            return p;
        }
    }
    p.kind = Piece::Curve;
    p.seg = s;
    return p;
}

// The loops of one bound of a slab. While they are those of one region (one sweep), the region is
// kept, and the bound is that region as it is.
struct BoundLoops {
    Paths loops;
    Region single;
    bool isSingle = false;

    void add(const Path& p)
    {
        isSingle = false;
        loops.push_back(p);
    }
    void add(Region r)
    {
        isSingle = loops.empty();
        for (const Contour& c : r.contours())
            loops.push_back(c.path);
        if (isSingle)
            single = std::move(r);
    }
};

// The loops of the footprint of a disc of radius rho along a planar path (one vertex: the disc
// there), appended to loops; false with res set on failure.
bool sweepOf(const Path& line, double rho, const Options& o, std::int64_t slab, std::int64_t op, Result3Info& res,
             double& usedEps, BoundLoops& loops)
{
    if (line.v.size() == 1) {
        const Path disc = circle(line.v.front().p, rho);
        if (!inDomain(disc)) {
            detail3::refusePlanarInput(res, slab, op);
            return false;
        }
        loops.add(disc);
        return true;
    }
    if (!inDomain(line)) {
        detail3::refusePlanarInput(res, slab, op);
        return false;
    }
    Report drep;
    const Region disc0 = makeRegion(circle(Point{0.0, 0.0}, rho), FillRule::NonZero, o, &drep);
    if (!detail3::absorbReport(res, drep, slab, op))
        return false;
    usedEps = std::max(usedEps, drep.eps);
    Report rep;
    const Region out = sweep(disc0, line, o, &rep);
    usedEps = std::max(usedEps, rep.eps);
    if (!detail3::absorbReport(res, rep, slab, op))
        return false;
    if (out.status() != Status::Ok && out.status() != Status::Repaired) {
        refuse(res, Status3::NumericFailure, Reason3::NestedInvalidInput, slab);
        return false;
    }
    loops.add(out);
    return true;
}

// The loops of the footprint of a disc of radius rho along a piece, appended to loops; false
// with res set on failure. The largest planar eps used is kept in usedEps.
bool footprintOf(const Piece& piece, double rho, const Options& o, std::int64_t slab, std::int64_t op,
                 Result3Info& res, double& usedEps, BoundLoops& loops)
{
    if (piece.kind == Piece::None || !(rho > 0.0))
        return true;
    // An arc or helix of a full turn or more: its centreline covers the whole circle, so the
    // footprint is the annulus of radii R - rho and R + rho about its axis (a disc when
    // rho >= R), built directly instead of sweeping every turn.
    if (piece.kind == Piece::Curve && piece.seg.kind() != SegmentKind3::Line) {
        const Result3<HelixForm3> f = helixForm(piece.seg);
        if (f.hasValue() && std::fabs(f.value->sweep) >= 2.0 * 3.14159265358979323846) {
            const Point c{f.value->origin.x, f.value->origin.y};
            const double R = f.value->radius;
            Paths ring{circle(c, R + rho)};
            if (R > rho)
                ring.push_back(circle(c, R - rho));
            for (const Path& q : ring)
                if (!inDomain(q)) {
                    detail3::refusePlanarInput(res, slab, op);
                    return false;
                }
            Report rep;
            const Region out = makeRegion(ring, FillRule::EvenOdd, o, &rep);
            usedEps = std::max(usedEps, rep.eps);
            if (!detail3::absorbReport(res, rep, slab, op))
                return false;
            if (out.status() != Status::Ok && out.status() != Status::Repaired) {
                refuse(res, Status3::NumericFailure, Reason3::NestedInvalidInput, slab);
                return false;
            }
            loops.add(out);
            return true;
        }
    }
    Path line;
    Point at{piece.at.x, piece.at.y};
    bool standing = piece.kind == Piece::Point;
    if (!standing) {
        if (!detail3::centreline(piece.seg, line)) {
            refuse(res, Status3::NumericFailure, Reason3::BadParameter, slab);
            return false;
        }
        if (line.v.size() == 1) {
            standing = true;
            at = line.v.front().p;
        }
    }
    if (standing) {
        line = Path();
        line.moveTo(at);
    }
    return sweepOf(line, rho, o, slab, op, res, usedEps, loops);
}

// The union of loops (each a loop of a region: winding 1 inside, 0 outside) as one region.
bool regionOf(BoundLoops& bound, const Options& o, std::int64_t slab, std::int64_t op, Result3Info& res,
              double& usedEps, Region& out)
{
    out = Region();
    if (bound.loops.empty())
        return true;
    if (bound.isSingle) {
        out = std::move(bound.single);   // its report is already kept
        return true;
    }
    Report rep;
    out = makeRegion(bound.loops, FillRule::NonZero, o, &rep);
    usedEps = std::max(usedEps, rep.eps);
    if (!detail3::absorbReport(res, rep, slab, op))
        return false;
    if (out.status() != Status::Ok && out.status() != Status::Repaired) {
        refuse(res, Status3::NumericFailure, Reason3::NestedInvalidInput, slab);
        return false;
    }
    return true;
}

// A disc on the centreline of a line move: its position s along the line and its radius.
struct LineDisc {
    double s = 0.0, rho = 0.0;
};

// The convex hull of discs whose centres lie on the line origin + s e (e a unit vector), as one
// counter-clockwise loop (empty when no disc has a positive radius). With collinear centres a
// disc lies in the hull of two others iff its radius is at most the linear interpolation of
// theirs, so the hull discs are the upper concave hull of the points (s, rho), less the end
// discs that one neighbour contains (|slope| >= 1). Between hull discs i and j the boundary
// follows their outer common tangents, whose normals are (-sin f, +-cos f) in the (e, n) frame,
// sin f = (rho_j - rho_i) / (s_j - s_i); around each hull disc it follows an arc.
//
// Nearly nested neighbours (|slope| above 1 - 2^-20) would make the tangents ill-conditioned
// (cos f = sqrt(1 - sin^2 f) loses half its digits): for an inner bound (grow false) the
// smaller disc is dropped (the hull only shrinks); for an outer bound (grow true) its neighbour
// grows to contain it first (the hull only grows). Every remaining tangent has
// cos f >= 2^-9.5, so its points err by a few units in the last place of the coordinates.
Path hullOfDiscs(Point origin, double ex, double ey, std::vector<LineDisc> d, bool grow)
{
    Path out;
    d.erase(std::remove_if(d.begin(), d.end(), [](const LineDisc& x) { return !(x.rho > 0.0); }), d.end());
    if (d.empty())
        return out;
    std::sort(d.begin(), d.end(), [](const LineDisc& a, const LineDisc& b) { return a.s < b.s || (a.s == b.s && a.rho > b.rho); });
    const double nearOne = 1.0 - 0x1p-20;
    std::vector<LineDisc> h;
    for (int round = 0; round < 64; ++round) {
        h.clear();
        for (const LineDisc& p : d) {
            if (!h.empty() && h.back().s == p.s)
                continue;   // the larger disc at this position is already kept
            while (h.size() >= 2) {
                const LineDisc& p0 = h[h.size() - 2];
                const LineDisc& p1 = h.back();
                const double cross = (p1.s - p0.s) * (p.rho - p0.rho) - (p1.rho - p0.rho) * (p.s - p0.s);
                if (cross >= 0.0)
                    h.pop_back();
                else
                    break;
            }
            h.push_back(p);
        }
        // The ends: a disc (nearly) inside its neighbour. Concavity keeps every interior slope
        // between the two end slopes.
        bool changed = false;
        while (h.size() >= 2 && h[1].rho - h[0].rho >= nearOne * (h[1].s - h[0].s)) {
            if (grow)
                h[1].rho = std::max(h[1].rho, (h[0].rho + (h[1].s - h[0].s)) * (1.0 + 0x1p-50));
            h.erase(h.begin());
            changed = true;
        }
        while (h.size() >= 2 && h[h.size() - 2].rho - h.back().rho >= nearOne * (h.back().s - h[h.size() - 2].s)) {
            const std::size_t k = h.size() - 2;
            if (grow)
                h[k].rho = std::max(h[k].rho, (h.back().rho + (h.back().s - h[k].s)) * (1.0 + 0x1p-50));
            h.pop_back();
            changed = true;
        }
        if (!changed || !grow)
            break;
        d = h;   // a grown disc can change the hull: once more over the kept discs
    }
    auto at = [&](double s, double y) { return Point{origin.x + s * ex - y * ey, origin.y + s * ey + y * ex}; };
    if (h.size() == 1)
        return circle(at(h[0].s, 0.0), h[0].rho);
    const std::size_t n = h.size();
    std::vector<double> sn(n - 1), cs(n - 1);
    for (std::size_t k = 0; k + 1 < n; ++k) {
        sn[k] = (h[k + 1].rho - h[k].rho) / (h[k + 1].s - h[k].s);
        sn[k] = std::max(-1.0, std::min(1.0, sn[k]));
        cs[k] = std::sqrt(std::max(0.0, 1.0 - sn[k] * sn[k]));
    }
    // The counter-clockwise turn from normal (a1, a2) to (b1, b2), as a bulge; a turn within
    // rounding of zero (or of a full turn backward) is none.
    auto bulge = [](double a1, double a2, double b1, double b2) {
        double t = std::atan2(a1 * b2 - a2 * b1, a1 * b1 + a2 * b2);
        if (t < 0.0)
            t += 2.0 * 3.14159265358979323846;
        if (t < 1e-12 || t > 2.0 * 3.14159265358979323846 - 1e-9)
            return 0.0;
        return std::tan(0.25 * t);
    };
    auto tangentPoint = [&](std::size_t disc, double nx, double ny) {
        return at(h[disc].s + h[disc].rho * nx, h[disc].rho * ny);
    };
    struct Step {
        Point p;
        double bulgeFrom = 0.0;   // the bulge of the segment arriving at p
    };
    std::vector<Step> st;
    // Lower side, left to right.
    st.push_back(Step{tangentPoint(0, -sn[0], -cs[0]), 0.0});
    for (std::size_t k = 0; k + 1 < n; ++k) {
        st.push_back(Step{tangentPoint(k + 1, -sn[k], -cs[k]), 0.0});   // the tangent line
        if (k + 2 < n)
            st.push_back(Step{tangentPoint(k + 1, -sn[k + 1], -cs[k + 1]),
                              bulge(-sn[k], -cs[k], -sn[k + 1], -cs[k + 1])});
    }
    // Right cap: from the last lower normal to the last upper normal.
    st.push_back(Step{tangentPoint(n - 1, -sn[n - 2], cs[n - 2]), bulge(-sn[n - 2], -cs[n - 2], -sn[n - 2], cs[n - 2])});
    // Upper side, right to left.
    for (std::size_t k = n - 1; k-- > 0;) {
        st.push_back(Step{tangentPoint(k, -sn[k], cs[k]), 0.0});
        if (k >= 1)
            st.push_back(Step{tangentPoint(k, -sn[k - 1], cs[k - 1]), bulge(-sn[k], cs[k], -sn[k - 1], cs[k - 1])});
    }
    // Left cap back to the start.
    const double closing = bulge(-sn[0], cs[0], -sn[0], -cs[0]);
    out.moveTo(st[0].p);
    for (std::size_t i = 1; i < st.size(); ++i) {
        const Point q = st[i].p;
        const Point last = out.v.back().p;
        if (q.x == last.x && q.y == last.y)
            continue;
        if (st[i].bulgeFrom != 0.0)
            out.bulgeTo(q, st[i].bulgeFrom);
        else
            out.lineTo(q);
    }
    out.bulgeTo(st[0].p, closing);
    out.close();
    return out;
}

// A convex loop with its arcs replaced by straight edges within tol of them: inscribed (the
// loop only shrinks: the edges are chords) or circumscribed (grow: the loop only grows; each
// piece of an arc is replaced by its two end tangents, meeting at the apex). An arc is halved
// (its bulge b to b / (1 + sqrt(1 + b^2)), the point at its middle the chord's midpoint moved
// by half the chord, turned right, times b) until its apex lies within tol of its chord: the
// apex height is l 2 b / (1 - b^2), l the half chord. Every point is computed from its own
// chord, so it errs by a few units in the last place of the coordinates.
Path flattenConvex(const Path& in, double tol, bool grow)
{
    if (!(tol > 0.0) || in.v.empty())
        return in;
    Path out;
    const std::size_t n = in.v.size();
    struct Arc {
        Point p0, p1;
        double b;
    };
    std::vector<Arc> stack;
    out.moveTo(in.v[0].p);
    for (std::size_t i = 0; i < n; ++i) {
        const Point p0 = in.v[i].p, p1 = in.v[(i + 1) % n].p;
        const double b = in.v[i].bulge;
        if (b != 0.0) {
            stack.assign(1, Arc{p0, p1, b});
            while (!stack.empty()) {
                const Arc a = stack.back();
                stack.pop_back();
                const double cx = a.p1.x - a.p0.x, cy = a.p1.y - a.p0.y;
                const double apex = 0.5 * std::hypot(cx, cy) * std::fabs(2.0 * a.b / (1.0 - a.b * a.b));
                if (std::fabs(a.b) <= 0.2 && apex <= tol) {
                    if (grow) {
                        const double k = a.b / (1.0 - a.b * a.b);
                        out.lineTo(Point{0.5 * (a.p0.x + a.p1.x) + cy * k, 0.5 * (a.p0.y + a.p1.y) - cx * k});
                    }
                    out.lineTo(a.p1);
                    continue;
                }
                const Point mid{0.5 * (a.p0.x + a.p1.x) + 0.5 * cy * a.b, 0.5 * (a.p0.y + a.p1.y) - 0.5 * cx * a.b};
                const double hb = a.b / (1.0 + std::sqrt(1.0 + a.b * a.b));
                stack.push_back(Arc{mid, a.p1, hb});   // the second half after the first
                stack.push_back(Arc{a.p0, mid, hb});
            }
        } else if (i + 1 < n) {
            out.lineTo(p1);
        }
    }
    if (out.v.size() > 1 && out.v.back().p.x == out.v.front().p.x && out.v.back().p.y == out.v.front().p.y)
        out.v.pop_back();
    out.close();
    return out;
}

struct Motion {
    Segment3 seg;        // ascending
    double z0 = 0.0, z1 = 0.0;
    double s = 0.0;      // XY length of the path
    double rise = 0.0;   // z1 - z0
    Box box;             // XY box of the path

    // An arc or helix about x or y (seg as given, z0 and z1 the levels of its box): its height is
    // R cos(phi) over its axis, and pieces are the ranges of phi, folded into [0, pi], on which it
    // rises or falls throughout.
    bool vertical = false;
    double R = 0.0, sweep = 0.0, speed = 0.0;   // speed: of the point per radian
    int pieces = 0;
    double from[3] = {0.0, 0.0, 0.0}, to[3] = {0.0, 0.0, 0.0};

    // At least the XY length of a rising or falling piece of the path within a height w.
    double run(double w) const
    {
        if (!vertical)
            return w * (s / rise);
        double most = 0.0;
        for (int i = 0; i < pieces; ++i) {
            // The flattest part of a piece is at one of its ends.
            const double c0 = std::cos(from[i]), c1 = std::cos(to[i]);
            const double high = std::acos(std::max(c1, c0 - w / R)) - from[i];
            const double low = to[i] - std::acos(std::min(c0, c1 + w / R));
            most = std::max({most, high, low});
        }
        return most * speed * (1.0 + 0x1p-30);
    }
};

// The parts of an arc or helix about x or y that Motion::run needs.
bool verticalMotion(const Segment3& move, Motion& m, Result3Info& res)
{
    const double pi = 3.14159265358979323846;
    const Result3<HelixForm3> f = helixForm(move);
    if (!f.hasValue()) {
        res = static_cast<const Result3Info&>(f);
        return false;
    }
    const Result3<Box3> b = bounds3(move);
    if (!b.hasValue()) {
        res = static_cast<const Result3Info&>(b);
        return false;
    }
    m.vertical = true;
    m.seg = move;
    m.z0 = b.value->zmin;
    m.z1 = b.value->zmax;
    m.rise = m.z1 - m.z0;
    m.box = Box{b.value->xmin, b.value->ymin, b.value->xmax, b.value->ymax};
    m.R = f.value->radius;
    m.sweep = std::fabs(f.value->sweep);
    m.speed = std::hypot(m.R, f.value->rise / m.sweep);
    m.s = m.speed * m.sweep;
    if (m.sweep >= 2.0 * pi) {
        m.pieces = 1;
        m.to[0] = pi;
        return true;
    }
    const double top = std::atan2(f.value->y.z, f.value->x.z);
    double a = std::min(0.0, f.value->sweep) - top;
    a -= 2.0 * pi * std::floor(a / (2.0 * pi));
    const double end = a + m.sweep;
    for (int k = 0; k < 4 && m.pieces < 3; ++k) {
        const double lo = std::max(a, k * pi), hi = std::min(end, (k + 1) * pi);
        if (!(lo < hi))
            continue;
        m.from[m.pieces] = k % 2 == 0 ? lo - k * pi : (k + 1) * pi - hi;
        m.to[m.pieces++] = k % 2 == 0 ? hi - k * pi : (k + 1) * pi - lo;
    }
    return true;
}

bool motionOf(const Segment3& move, Motion& m, Result3Info& res)
{
    if (move.kind() != SegmentKind3::Line && move.axis() != Axis3::Z)
        return verticalMotion(move, m, res);
    m.seg = move.start().z > move.end().z ? reversed(move) : move;
    m.z0 = m.seg.start().z;
    m.z1 = m.seg.end().z;
    m.rise = m.z1 - m.z0;
    if (m.seg.kind() == SegmentKind3::Line) {
        m.s = std::hypot(m.seg.end().x - m.seg.start().x, m.seg.end().y - m.seg.start().y);
    } else {
        const Result3<HelixForm3> f = helixForm(m.seg);
        if (!f.hasValue()) {
            res = static_cast<const Result3Info&>(f);
            return false;
        }
        m.s = f.value->radius * std::fabs(f.value->sweep);
    }
    const Result3<Box3> b = bounds3(m.seg);
    if (!b.hasValue()) {
        res = static_cast<const Result3Info&>(b);
        return false;
    }
    m.box = Box{b.value->xmin, b.value->ymin, b.value->xmax, b.value->ymax};
    return true;
}

// The levels from..to cut every h (h <= 0: the ends only), appended.
void band(std::vector<double>& lv, double from, double to, double h)
{
    lv.push_back(from);
    if (h > 0.0 && to > from) {
        const double n = std::ceil((to - from) / h);
        for (double k = 1.0; k < n; k += 1.0)
            lv.push_back(from + k * h);
    }
    lv.push_back(to);
}

void sortUnique(std::vector<double>& v)
{
    std::sort(v.begin(), v.end());
    v.erase(std::unique(v.begin(), v.end()), v.end());
}

// The radius of the tool at height u rounded down (inner) or up (outer) by its relative
// error and to a multiple of dq (0: no quantum); the full radius r is exact.
double innerRadius(const Tool3& tool, double u, double dq)
{
    const double r = tool.radius;
    const double rho = toolRadiusAt(tool, u);
    if (rho >= r)
        return r;
    const double down = rho * kRhoDown;
    return dq > 0.0 ? std::floor(down / dq) * dq : down;
}

double outerRadius(const Tool3& tool, double u, double dq)
{
    const double r = tool.radius;
    if (u >= toolCurvedHeight(tool))
        return r;
    const double up = toolRadiusAt(tool, std::max(u, 0.0)) * kRhoUp;
    return std::min(r, dq > 0.0 ? std::ceil(up / dq) * dq : up);
}

// The unresolved width terms at slab thickness h (without 2 delta).
double widthTerms(const Tool3& tool, const Motion& m, bool plunge, double zm, double h)
{
    double w = 0.0;
    if (!plunge && m.rise > 0.0 && m.s > 0.0)
        w += m.run(h + 2.0 * zm);
    if (tool.profile != CutterProfile3::FlatEnd)
        // The radius grows no more above the curved height (and above the tool there is none).
        w += toolRadiusAt(tool, std::min(plunge ? h : 2.0 * (h + zm), toolCurvedHeight(tool))) - toolRadiusAt(tool, 0.0);
    return w;
}

// Slab levels that the moves of a path with a curved tool have in common: base + k step, with the
// level k = n at top exactly. A move that needs thinner slabs halves the step, so its levels hold
// those of the others. With levels of its own for each move, a union of m sloped moves would have
// about m times as many slabs as one of them.
struct LevelGrid {
    double base = 0.0, top = 0.0, step = 0.0, n = 0.0;   // step 0: none

    // The level of the (possibly fractional) index k: the same double for every move.
    double at(double k) const { return k == n ? top : base + k * step; }
    // The share 2^-j of the step that is at most h, 0 when there is none.
    double share(double h) const
    {
        if (!(step > 0.0) || !(h > 0.0))
            return 0.0;
        double f = 1.0;
        for (int j = 0; f * step > h; ++j, f *= 0.5)
            if (j == 40)
                return 0.0;
        return f;
    }
    // The index of the highest level <= z, and of the lowest one >= z, in steps of f.
    double below(double z, double f) const
    {
        double k = std::floor((z - base) / step / f) * f;
        while (at(k) > z)
            k -= f;
        while (at(k + f) <= z)
            k += f;
        return k;
    }
    double above(double z, double f) const
    {
        const double k = below(z, f);
        return at(k) == z ? k : k + f;
    }
    // from, the levels strictly between from and to, and to.
    void band(std::vector<double>& lv, double from, double to, double f) const
    {
        lv.push_back(from);
        for (double k = below(from, f) + f; at(k) < to; k += f)
            lv.push_back(at(k));
        lv.push_back(to);
    }
};

// The levels that matter to the caller: slabs wholly outside [low, high) are not made.
struct Window {
    double low = -HUGE_VAL, high = HUGE_VAL;
    LevelGrid grid;
    bool meets(double a, double b) const { return b > low && a < high; }
};

// The width budget's slab thickness: the largest one whose width terms are within target (0 when
// none is).
double thicknessFor(const Tool3& tool, const Motion& m, bool plunge, double zm, double target, double levelUlps)
{
    if (!(target > 0.0) || !(widthTerms(tool, m, plunge, zm, 0.0) < target))
        return 0.0;
    double lo = 0.0, hi = 0.5 * tool.length;
    if (widthTerms(tool, m, plunge, zm, hi) <= target) {
        lo = hi;
    } else {
        for (int i = 0; i < 80; ++i) {
            const double mid = 0.5 * (lo + hi);
            (widthTerms(tool, m, plunge, zm, mid) <= target ? lo : hi) = mid;
        }
    }
    return std::max(0.0, lo * (1.0 - 0x1p-40) - levelUlps);   // the rounded levels keep the width within W
}

// The slab levels of a move with bands of slabs at most h thick (0: one slab). bandEnd: the end
// of the band at the floor, a few units above the curved height, where the radius is the full one
// in doubles too.
//
// On a grid the floor and the end of the band of a sloped move are no levels: the slab around its
// lowest tip has no inner bound, and the band ends at the next level. The floor of a plunge and of a
// level move and the end of their band stay levels, and so does every top (a slab that is cut only
// in part there would keep the whole footprint; the tops seldom lie in the stock).
void levelsOf(const Motion& m, const Tool3& tool, bool plunge, double h, const LevelGrid& grid, std::vector<double>& lv,
              double& bandEnd)
{
    const double hc = toolCurvedHeight(tool);
    const bool curved = tool.profile != CutterProfile3::FlatEnd;
    const double top = sumUp(m.z1, tool.length), top0 = sumUp(m.z0, tool.length);
    bandEnd = curved ? std::min(top, sumUp(plunge ? m.z0 : m.z1, hc * (1.0 + 0x1p-48))) : plunge ? m.z0 : m.z1;
    lv.clear();
    const double f = curved ? grid.share(h) : 0.0;
    if (f > 0.0) {
        const bool sloped = !plunge && m.rise > 0.0;
        if (!sloped) {
            grid.band(lv, m.z0, bandEnd, f);
            lv.push_back(top);
        } else {
            bandEnd = grid.at(grid.above(bandEnd, f));
            const double from = grid.at(grid.below(m.z0, f));
            grid.band(lv, from, std::min(bandEnd, top0), f);
            grid.band(lv, top0, top, f);
        }
    } else {
        band(lv, m.z0, bandEnd, h);
        if (plunge) {
            lv.push_back(top);
        } else {
            lv.push_back(m.z1);
            band(lv, top0, top, h);
        }
    }
    sortUnique(lv);
}

// One attempt at width budget W (0: no refinement).
struct Attempt {
    std::vector<RampSlab3> slabs;
    RampReport3 report;
    double usedEps = 0.0;
};

bool attempt(const Motion& m, const Tool3& tool, double W, double step, double eps, const Limits3& limits,
             const Window& window, Result3Info& res, Attempt& at)
{
    const double r = tool.radius, L = tool.length;
    const double hc = toolCurvedHeight(tool);
    // The cutter at tip level z cuts up to z + L rounded up, the top that cutStock gives it.
    const double top = sumUp(m.z1, L), top0 = sumUp(m.z0, L);
    const double delta = 16.0 * eps;
    const bool plunge = m.s == 0.0;   // a plunge keeps its XY position: a level error moves nothing
    const double zm = plunge ? 0.0 : 2.0 * eps;
    RampReport3& rep = at.report;
    rep = RampReport3();
    rep.delta = delta;
    rep.zMargin = zm;
    rep.budgetWidth = W;
    rep.budgetStep = step;

    // The slab thickness of the bands, and the radius quantum of a curved tool: inner radii
    // are rounded down and outer ones up to multiples of dq, so a slab needs at most about
    // r / dq sweeps per bound. Half of the width budget goes to the bands, half to dq.
    const bool curved = tool.profile != CutterProfile3::FlatEnd;
    const bool refine = (!plunge && m.rise > 0.0) || curved;
    // A line move needs no quantum (its bounds are hulls of discs, not sweeps).
    const bool lineKind = m.seg.kind() == SegmentKind3::Line && !plunge;
    double h = 0.0, dq = 0.0;
    // A band level is from + k h rounded: its slabs may be thicker than h by a few units in
    // the last place of the levels.
    const double zBig = std::max({std::fabs(m.z0), std::fabs(top), std::fabs(m.z1 + hc), 1e-300});
    const double levelUlps = 8.0 * std::ldexp(1.0, std::ilogb(zBig) - 52);
    // A rising arc or helix with a curved tool bounds the tips in the tool's curved band by hulls
    // of discs along chords of the helix (as a line move), its other tips by one sweep each.
    // A chord of angle D lies within sig = R (D^2 / 8 + D^3 / 48) of the helix at every tip
    // level; the discs shrink (inner) or grow (outer) by sig.
    const bool chordMode = curved && !lineKind && !plunge && m.rise > 0.0;
    double quantum = 0.0;
    if (curved && !lineKind) {
        // The finest that a budget asks for: a wide width budget must not round away the radii
        // that the step resolves.
        quantum = W > 0.0 || step > 0.0 ? r / 4.0 : r / 16.0;
        if (W > 0.0)
            quantum = std::min(quantum, 0.25 * (W - 2.0 * delta));
        if (step > 0.0)
            quantum = std::min(quantum, 0.5 * step * r / hc);
    }
    if (!chordMode)
        dq = quantum;
    if (W > 0.0 && refine) {
        const double target = quantum > 0.0 ? 0.5 * (W - 2.0 * delta) : W - 2.0 * delta;
        h = thicknessFor(tool, m, plunge, zm, target, levelUlps);
        if (!(h > 0.0)) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
    }
    if (step > 0.0 && refine) {
        const double hs = step * (1.0 - 0x1p-40) - levelUlps;   // the rounded levels keep the step within it
        if (!(hs > 0.0)) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
        h = h > 0.0 ? std::min(h, hs) : hs;
    }
    const std::int64_t cap = limits.slabs > 0 ? limits.slabs : kDefaultSlabCap;
    if (h > 0.0) {
        const double est = std::ceil((m.rise + hc) / h) + std::ceil(m.rise / h) + 6.0;
        if (est > static_cast<double>(cap)) {
            refuse(res, Status3::ResourceLimit, Reason3::None);
            return false;
        }
    }
    // A plunge's section at level z is the disc of rho(z - z0): only its tip band is refined.
    std::vector<double> lv;
    double bandEnd = 0.0;
    levelsOf(m, tool, plunge, h, window.grid, lv, bandEnd);
    if (static_cast<std::int64_t>(lv.size()) - 1 > cap) {
        refuse(res, Status3::ResourceLimit, Reason3::None);
        return false;
    }
    // The tip grid: the ends and the levels between them (the one level twice for a level move).
    std::vector<double> tg{m.z0};
    for (double z : lv)
        if (z > m.z0 && z < m.z1)
            tg.push_back(z);
    tg.push_back(m.z1);
    // A line move bounds each slab by hulls of discs at tip levels (no sweeps): its tip grid is
    // refined to dtau, so the chords of the concave radius stay close to it.
    const bool lineMove = m.seg.kind() == SegmentKind3::Line && !plunge;
    if (lineMove && m.rise > 0.0) {
        const double span = h > 0.0 ? h : m.rise;
        const double dtau = curved ? std::min(span, hc / 32.0) : span;
        std::vector<double> fine;
        for (std::size_t j = 0; j + 1 < tg.size(); ++j) {
            fine.push_back(tg[j]);
            const double n = std::ceil((tg[j + 1] - tg[j]) / dtau);
            for (double q = 1.0; q < n && n < 1e7; q += 1.0)
                fine.push_back(tg[j] + q * (tg[j + 1] - tg[j]) / n);
        }
        fine.push_back(tg.back());
        tg.swap(fine);
    }
    // The chords of a helix (chordMode): their ends at levels cz, XY (cx, cy).
    std::vector<double> cx, cy, cz;
    double sig = 0.0;
    if (chordMode) {
        const Result3<HelixForm3> f = helixForm(m.seg);
        if (!f.hasValue()) {
            res = static_cast<const Result3Info&>(f);
            return false;
        }
        const double R = f.value->radius, sweepAbs = std::fabs(f.value->sweep);
        // The chords and the flattening of their hulls each err by sig: under a width budget
        // they share the quantum; under a step budget each may take it.
        const double sigTarget = W > 0.0 ? 0.5 * quantum : quantum;
        const double dMax = std::min(0.5, 2.0 * std::sqrt(sigTarget / std::max(R, 1e-300)));
        const double n = std::max(1.0, std::ceil(sweepAbs / dMax));
        if (n > 1e6) {
            refuse(res, Status3::ResourceLimit, Reason3::None);
            return false;
        }
        const double d = sweepAbs / n;
        sig = R * (d * d / 8.0 + d * d * d / 48.0) * (1.0 + 0x1p-30);
        const std::size_t cn = static_cast<std::size_t>(n);
        cx.resize(cn + 1);
        cy.resize(cn + 1);
        cz.resize(cn + 1);
        for (std::size_t k = 0; k <= cn; ++k) {
            const double t = k == cn ? 1.0 : static_cast<double>(k) / n;
            Point3 q = k == 0 ? m.seg.start() : m.seg.end();
            if (k != 0 && k != cn) {
                const Result3<Point3> e = pointAt(m.seg, t);
                if (!e.hasValue()) {
                    res = static_cast<const Result3Info&>(e);
                    return false;
                }
                q = *e.value;
            }
            cx[k] = q.x;
            cy[k] = q.y;
            cz[k] = k == 0 ? m.z0 : k == cn ? m.z1 : m.z0 + t * m.rise;
        }
        // The tip grid: refined to hc / 32 (the chords of the concave radius) and holding every
        // chord end.
        const double span = h > 0.0 ? h : m.rise;
        const double dtau = std::min(span, hc / 32.0);
        std::vector<double> fine;
        for (std::size_t j = 0; j + 1 < tg.size(); ++j) {
            fine.push_back(tg[j]);
            const double nn = std::ceil((tg[j + 1] - tg[j]) / dtau);
            for (double q = 1.0; q < nn && nn < 1e7; q += 1.0)
                fine.push_back(tg[j] + q * (tg[j + 1] - tg[j]) / nn);
        }
        fine.push_back(tg.back());
        for (std::size_t k = 1; k < cn; ++k)
            fine.push_back(cz[k]);
        sortUnique(fine);
        tg.swap(fine);
    }
    // The hull of discs along chord k for tips in [lo, hi]: radius rad(tau) at each grid level
    // (inner), or radius rad(left end) at both ends of each grid interval (outer).
    auto chordHull = [&](std::size_t k, double lo, double hi, bool outer, const auto& rad, BoundLoops& loops) {
        lo = std::max(lo, cz[k]);
        hi = std::min(hi, cz[k + 1]);
        if (lo > hi)
            return;
        const double dx = cx[k + 1] - cx[k], dy = cy[k + 1] - cy[k];
        const double len = std::hypot(dx, dy);
        const double ex = len > 0.0 ? dx / len : 1.0, ey = len > 0.0 ? dy / len : 0.0;
        const double zr = cz[k + 1] - cz[k];
        auto sAt = [&](double tau) {
            if (tau <= cz[k])
                return 0.0;
            if (tau >= cz[k + 1])
                return len;
            return (tau - cz[k]) / zr * len;
        };
        std::vector<double> pts{lo};
        for (auto it = std::upper_bound(tg.begin(), tg.end(), lo); it != tg.end() && *it < hi; ++it)
            pts.push_back(*it);
        if (hi > lo)
            pts.push_back(hi);
        std::vector<LineDisc> discs;
        if (!outer) {
            for (double tau : pts)
                discs.push_back(LineDisc{sAt(tau), rad(tau)});
        } else if (pts.size() == 1) {
            discs.push_back(LineDisc{sAt(lo), rad(lo)});
        } else {
            for (std::size_t j = 0; j + 1 < pts.size(); ++j) {
                const double rho = rad(pts[j]);
                discs.push_back(LineDisc{sAt(pts[j]), rho});
                discs.push_back(LineDisc{sAt(pts[j + 1]), rho});
            }
        }
        Path hull = hullOfDiscs(Point{cx[k], cy[k]}, ex, ey, discs, outer);
        // Straight edges: a union of many overlapping hulls is several times faster without arcs.
        hull = flattenConvex(hull, sig, outer);
        if (!hull.empty())
            loops.add(hull);
    };
    const double lineLen = lineMove ? std::hypot(m.seg.end().x - m.seg.start().x, m.seg.end().y - m.seg.start().y) : 0.0;
    const double lex = lineMove && lineLen > 0.0 ? (m.seg.end().x - m.seg.start().x) / lineLen : 1.0;
    const double ley = lineMove && lineLen > 0.0 ? (m.seg.end().y - m.seg.start().y) / lineLen : 0.0;
    // The position along the line of the tip at level tau (exact at the ends).
    auto sOf = [&](double tau) {
        if (m.rise == 0.0 || tau <= m.z0)
            return 0.0;
        if (tau >= m.z1)
            return lineLen;
        return (tau - m.z0) / m.rise * lineLen;
    };

    Options o;
    o.eps = detail3::nestedEps(eps);
    double maxThick = 0.0;
    const double xy0x = m.seg.start().x, xy0y = m.seg.start().y;
    at.slabs.clear();
    at.slabs.reserve(lv.size());
    for (std::size_t k = 0; k + 1 < lv.size(); ++k) {
        const double a = lv[k], b = lv[k + 1];
        if ((a < bandEnd && b > m.z0) || (!plunge && a < top && b > top0))
            maxThick = std::max(maxThick, b - a);
        if (!window.meets(a, b))
            continue;
        const std::int64_t si = static_cast<std::int64_t>(k);
        RampSlab3 sl;
        sl.low = a;
        sl.high = b;
        BoundLoops inLoops, outLoops;
        if (lineMove) {
            // Inner: the tips in [lo, hi] span the slab; the radius at level a is concave in
            // the tip level, so the hull of the discs at the grid levels lies inside the union.
            const double bl = b <= top0 ? m.z0 : sumUp(b, -L);
            double lo = bl <= m.z0 ? m.z0 : sumUp(bl, zm);
            double hi = a >= m.z1 ? m.z1 : sumDown(a, -zm);
            lo = std::max(lo, m.z0);
            std::vector<LineDisc> discs;
            if (m.rise == 0.0) {
                if (m.z0 <= a && b <= top0) {
                    const double rho = innerRadius(tool, a - m.z0, 0.0) - delta;
                    discs.push_back(LineDisc{0.0, rho});
                    discs.push_back(LineDisc{lineLen, rho});
                }
            } else if (lo <= hi) {
                auto add = [&](double tau) {
                    discs.push_back(LineDisc{sOf(tau), innerRadius(tool, sumDown(a - tau, -zm), 0.0) - delta});
                };
                add(lo);
                for (double tau : tg)
                    if (tau > lo && tau < hi)
                        add(tau);
                add(hi);
            }
            const Path in = hullOfDiscs(Point{m.seg.start().x, m.seg.start().y}, lex, ley, discs, false);
            if (!in.empty())
                inLoops.add(in);
            // Outer: the tips in (a - L, b) meet the slab; over each grid interval the radius is
            // at most that of its lowest tip, so the hull of discs of that radius at both ends of
            // every interval holds the union.
            discs.clear();
            const double olo = std::max(m.z0, sumDown(sumDown(a, -L), -zm));
            const double ohi = std::min(m.z1, sumUp(b, zm));
            if (m.rise == 0.0) {
                if (m.z0 < sumUp(b, zm) && top0 > sumDown(a, -zm)) {
                    const double rho = outerRadius(tool, sumUp(b - m.z0, zm), 0.0) + delta;
                    discs.push_back(LineDisc{0.0, rho});
                    discs.push_back(LineDisc{lineLen, rho});
                }
            } else if (olo <= ohi) {
                std::vector<double> pts{olo};
                for (double tau : tg)
                    if (tau > olo && tau < ohi)
                        pts.push_back(tau);
                pts.push_back(ohi);
                for (std::size_t j = 0; j + 1 < pts.size(); ++j) {
                    const double rho = outerRadius(tool, sumUp(b - pts[j], zm), 0.0) + delta;
                    discs.push_back(LineDisc{sOf(pts[j]), rho});
                    discs.push_back(LineDisc{sOf(pts[j + 1]), rho});
                }
            }
            const Path out = hullOfDiscs(Point{m.seg.start().x, m.seg.start().y}, lex, ley, discs, true);
            if (!out.empty())
                outLoops.add(out);
        } else if (plunge) {
            // The disc of the lowest tip: rho(a - z0) at every level of the slab, rho(b - z0) at most.
            if (a >= m.z0 && b <= top) {
                const double rho = innerRadius(tool, a - m.z0, dq) - delta;
                if (rho > 0.0)
                    inLoops.add(circle(Point{xy0x, xy0y}, rho));
            }
            if (b > m.z0 && a < top) {
                const double rho = outerRadius(tool, b - m.z0, dq) + delta;
                outLoops.add(circle(Point{xy0x, xy0y}, rho));
            }
        } else {
            // Inner: the tip pieces whose cutter spans [a, b): tip in [b - L, a], radius
            // rho(a - tip) at its smallest (the highest tip of the piece); pieces of equal radius
            // in a row are one sweep.
            const double bl = b <= top0 ? m.z0 : sumUp(b, -L);
            double gLo = 0.0, gHi = 0.0, gRho = -1.0;
            auto flushIn = [&]() -> bool {
                if (gRho <= 0.0)
                    return true;
                double lo = gLo, hi = gHi;
                if (lo > m.z0)
                    lo = sumUp(lo, zm);
                if (hi < m.z1)
                    hi = sumDown(hi, -zm);
                Piece p = m.z0 == m.z1 ? Piece{Piece::Curve, Point3{}, m.seg} : pieceBetween(m.seg, lo, hi);
                if (p.kind == Piece::Point)
                    p.kind = Piece::None;   // one position spans the slab only on a plunge
                return footprintOf(p, gRho, o, si, 0, res, at.usedEps, inLoops);
            };
            if (chordMode) {
                // The tips up to cFull cut at the full radius at every level of the slab: one
                // sweep. The others: hulls along the chords.
                const double cFull = sumDown(sumDown(a, -zm), -hc);
                gLo = std::max(m.z0, bl);
                gHi = std::min({m.z1, a, cFull});
                gRho = gLo <= gHi && !(gLo == gHi) ? r - delta : -1.0;
                if (!flushIn())
                    return false;
                gRho = -1.0;
                double lo = bl <= m.z0 ? m.z0 : sumUp(bl, zm);
                const double hi = a >= m.z1 ? m.z1 : sumDown(a, -zm);
                lo = std::max({lo, m.z0, sumDown(cFull, -4.0 * zm)});   // overlaps the sweep (narrowed by zm)
                if (lo <= hi) {
                    auto rad = [&](double tau) { return innerRadius(tool, sumDown(a - tau, -zm), 0.0) - delta - sig; };
                    for (std::size_t ch = 0; ch + 1 < cz.size(); ++ch)
                        chordHull(ch, lo, hi, false, rad, inLoops);
                }
            }
            for (std::size_t j = 0; !chordMode && j + 1 < tg.size(); ++j) {
                const double lo = std::max(tg[j], bl), hi = std::min(tg[j + 1], a);
                if (lo > hi || (lo == hi && m.z0 != m.z1))
                    continue;
                const double rho = innerRadius(tool, a - hi, dq) - delta;
                if (!(rho > 0.0))
                    continue;
                if (rho == gRho && gHi == lo) {
                    gHi = hi;
                    continue;
                }
                if (!flushIn())
                    return false;
                gLo = lo;
                gHi = hi;
                gRho = rho;
            }
            if (!flushIn())
                return false;
            // Outer: the tip pieces whose cutter meets the slab: tip in (a - L, b), radius
            // rho(b - tip) at its largest (the lowest tip, widened).
            const double al = sumDown(a, -L);
            gRho = -1.0;
            auto flushOut = [&]() -> bool {
                if (gRho <= 0.0)
                    return true;
                const Piece p = m.z0 == m.z1 ? Piece{Piece::Curve, Point3{}, m.seg}
                                             : pieceBetween(m.seg, sumDown(gLo, -zm), sumUp(gHi, zm));
                return footprintOf(p, gRho, o, si, 1, res, at.usedEps, outLoops);
            };
            if (chordMode) {
                // Tips below b - hc reach the slab with at most the full radius: one sweep. The
                // others: hulls along the chords.
                const double split = std::max(m.z0, sumDown(b, -hc));
                const double olo = std::max(m.z0, sumDown(al, -zm));
                const double ohi = std::min(m.z1, sumUp(b, zm));
                gLo = olo;
                gHi = std::min(ohi, split);
                gRho = gLo < gHi ? r + delta : -1.0;
                if (!flushOut())
                    return false;
                gRho = -1.0;
                const double clo = std::max(olo, split);
                if (clo <= ohi) {
                    auto rad = [&](double tau) { return outerRadius(tool, sumUp(b - tau, zm), 0.0) + delta + sig; };
                    for (std::size_t ch = 0; ch + 1 < cz.size(); ++ch)
                        chordHull(ch, clo, ohi, true, rad, outLoops);
                }
            }
            for (std::size_t j = 0; !chordMode && j + 1 < tg.size(); ++j) {
                const double lo = std::max(tg[j], al), hi = std::min(tg[j + 1], b);
                if (lo > hi)
                    continue;
                const double u = b - sumDown(lo, -zm);
                const double rho = outerRadius(tool, u, dq) + delta;
                if (rho == gRho && gHi == lo) {
                    gHi = hi;
                    continue;
                }
                if (!flushOut())
                    return false;
                gLo = lo;
                gHi = hi;
                gRho = rho;
            }
            if (!flushOut())
                return false;
        }
        if (!regionOf(inLoops, o, si, 0, res, at.usedEps, sl.inner))
            return false;
        if (!regionOf(outLoops, o, si, 1, res, at.usedEps, sl.outer))
            return false;
        if (sl.outer.empty() && sl.inner.empty())
            continue;
        const double thick = b - a;
        rep.unresolvedVolume += (sl.outer.area() - sl.inner.area()) * thick;
        at.slabs.push_back(std::move(sl));
    }
    rep.slabs = at.slabs.size();
    rep.width = (refine ? widthTerms(tool, m, plunge, zm, maxThick) : 0.0) + 2.0 * (dq + 2.0 * sig) + 2.0 * delta;
    rep.step = maxThick;
    if (r <= 2.0 * delta)
        res.reason = Reason3::CutterBelowTolerance;
    return true;
}

// ---- Runs. Neighbouring moves of a path share most of their boundary: a ramp, the level arc it
// leads into and the ramp out of it are pieces of one ring. The union of two such pieces meets
// circles equal to within rounding at every step, which the planar kernel decides in its exact
// stage, at many times the cost of other unions. A flat end cuts at its full radius at every height,
// so the tips that matter to a slab are pieces of the path, and those that follow one another are
// swept as one path: the same set of points as the union of the sweeps of the moves, by one
// planar operation.
//
// A curved tool cuts at a radius that depends on the height above the tip, so its runs are level
// moves at one tip level: these have the same slabs, and in each slab one inner and one outer
// radius.

struct RunMove {
    Motion m;                  // ascending
    bool down = false;         // the move runs from m.seg's end to its start
    bool plunge = false;
    double top0 = 0.0, top = 0.0, zm = 0.0;
    double thick = 0.0;        // the thickest slab of its bands
    double h = 0.0;            // the slab thickness that its budgets ask for (0: none)
    std::vector<double> lv;    // its levels
    // A chord of an arc or helix about x or y (see verticalMoves): how far the curve may be from it, in
    // XY and in the tip level (zm includes it), and the width of the bounds of the whole curve.
    double e = 0.0, width = 0.0;
};

// How far the bounds of a chain may be simplified (see addPart and addChainLoop: each bound moves by
// at most twice this).
double chainTolerance(const Tool3& tool, double width, double step)
{
    double t = tool.radius / 2048.0;
    if (step > 0.0)
        t = std::min(t, step / 64.0);
    if (width > 0.0)
        t = std::min(t, width / 1024.0);
    return t;
}
// The same for a chain with arcs about x or y, whose many chords cost more; a width budget keeps the finer one.
double verticalTolerance(const Tool3& tool, double width, double step)
{
    return (width > 0.0 ? 1.0 : 4.0) * chainTolerance(tool, width, step);
}

// An arc or helix about x or y as line moves of a chain: chords of equal turn d. At equal parameters
// the curve and its chord are at most R d^2 / 8 <= e apart. So with discs smaller (inner) or larger
// (outer) by e, and tip levels taken e too high (inner) or wide (outer), the bounds of the chords are
// bounds of the curve. The chords have the levels of the whole curve: the first one holds them all.
bool verticalMoves(const Motion& m, const Tool3& tool, double W, double step, double eps, const Limits3& limits,
                   const LevelGrid& grid, Result3Info& res, std::vector<RunMove>& out)
{
    const double hc = toolCurvedHeight(tool), delta = 16.0 * eps, tol = verticalTolerance(tool, W, step);
    const Result3<HelixForm3> f = helixForm(m.seg);
    if (!f.hasValue()) {
        res = static_cast<const Result3Info&>(f);
        return false;
    }
    if (W > 0.0 && !(W > 2.0 * delta)) {
        refuse(res, Status3::InvalidInput, Reason3::BadParameter);
        return false;
    }
    // The tip-level margin costs a ball tip, and the flat part of the curve, a width of about
    // 2 sqrt(R e): at most a quarter of the width budget each.
    double sagitta = tol;
    if (W > 0.0)
        sagitta = std::min(sagitta, W * W / (64.0 * std::max(tool.radius, m.R)) * (m.R / m.speed) * (m.R / m.speed));
    const double n = std::max(1.0, std::ceil(m.sweep * std::sqrt(m.R / (8.0 * sagitta))));
    if (!(n <= 0x1p17)) {
        refuse(res, Status3::ResourceLimit, Reason3::None);
        return false;
    }
    const Point3 o = f.value->origin;
    const double big = std::max({std::fabs(m.box.xmin), std::fabs(m.box.xmax), std::fabs(m.box.ymin), std::fabs(m.box.ymax), std::fabs(m.z0),
                                 std::fabs(m.z1), std::fabs(o.x), std::fabs(o.y), std::fabs(o.z), m.R});
    RunMove q;
    q.e = (sagitta + 0x1p-46 * big) * (1.0 + 0x1p-30);   // and the rounding of the chords' ends
    q.zm = (2.0 * eps + q.e) * (1.0 + 0x1p-50);
    const double top = sumUp(m.z1, tool.length), top0 = sumUp(m.z0, tool.length);
    const double zBig = std::max({std::fabs(m.z0), std::fabs(top), std::fabs(m.z1 + hc), 1e-300});
    const double levelUlps = 8.0 * std::ldexp(1.0, std::ilogb(zBig) - 52);
    const double fixed = 2.0 * delta + 4.0 * q.e + 4.0 * tol;
    if (W > 0.0) {
        q.h = thicknessFor(tool, m, false, q.zm, W * (1.0 - 0x1p-40) - fixed, levelUlps);
        if (!(q.h > 0.0)) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
    }
    if (step > 0.0) {
        const double hs = step * (1.0 - 0x1p-40) - levelUlps;
        if (!(hs > 0.0)) {
            refuse(res, Status3::InvalidInput, Reason3::BadParameter);
            return false;
        }
        q.h = q.h > 0.0 ? std::min(q.h, hs) : hs;
    }
    const double cap = static_cast<double>(limits.slabs > 0 ? limits.slabs : kDefaultSlabCap);
    if (q.h > 0.0 && std::ceil((m.rise + hc) / q.h) + std::ceil(m.rise / q.h) + 6.0 > cap) {
        refuse(res, Status3::ResourceLimit, Reason3::None);
        return false;
    }
    std::vector<double> lv;
    double bandEnd = 0.0;
    levelsOf(m, tool, false, q.h, grid, lv, bandEnd);
    for (std::size_t k = 0; k + 1 < lv.size(); ++k)
        if ((lv[k] < bandEnd && lv[k + 1] > m.z0) || (lv[k] < top && lv[k + 1] > top0))
            q.thick = std::max(q.thick, lv[k + 1] - lv[k]);
    q.width = widthTerms(tool, m, false, q.zm, q.thick) + fixed;
    std::vector<RunMove> chords;   // out is left as it is on failure
    const std::size_t count = static_cast<std::size_t>(n);
    Point3 at = m.seg.start();
    for (std::size_t k = 1; k <= count; ++k) {
        Point3 to = m.seg.end();
        if (k < count) {
            const Result3<Point3> p = pointAt(m.seg, static_cast<double>(k) / n);
            if (!p.hasValue()) {
                res = static_cast<const Result3Info&>(p);
                return false;
            }
            to = *p.value;
        }
        if (to == at)
            continue;
        const Result3<Segment3> chord = line3(at, to);
        Result3Info info;
        if (!chord.hasValue() || !motionOf(*chord.value, q.m, info)) {
            refuse(res, Status3::NumericFailure, Reason3::BadParameter);
            return false;
        }
        q.down = at.z > to.z;
        q.top0 = sumUp(q.m.z0, tool.length);
        q.top = sumUp(q.m.z1, tool.length);
        q.lv.clear();
        if (chords.empty())
            q.lv = lv;
        else
            for (auto z = std::upper_bound(lv.begin(), lv.end(), q.m.z0); z != lv.end() && *z < q.m.z1; ++z)
                q.lv.push_back(*z);
        chords.push_back(q);
        at = to;
    }
    if (chords.empty()) {
        refuse(res, Status3::NumericFailure, Reason3::BadParameter);
        return false;
    }
    out.swap(chords);
    return true;
}

// Move as a part of a run; false when it has to be bounded alone (which also finds what is
// wrong with it, if anything).
bool runMoveOf(const Segment3& move, const Tool3& tool, const RampOptions3& ramp, double eps, const Limits3& limits,
               const LevelGrid& grid, RunMove& out)
{
    Result3Info ignored;
    if (!motionOf(move, out.m, ignored) || !(sumUp(out.m.z1, tool.length) <= 0x1p250))
        return false;
    const Motion& m = out.m;
    const bool curved = tool.profile != CutterProfile3::FlatEnd;
    if (m.vertical)
        return false;
    if (curved && !(m.s > 0.0 && (m.rise == 0.0 || m.seg.kind() == SegmentKind3::Line)))
        return false;
    out.down = move.start().z > move.end().z;
    out.plunge = m.s == 0.0;
    out.top0 = sumUp(m.z0, tool.length);
    out.top = sumUp(m.z1, tool.length);
    out.zm = out.plunge ? 0.0 : 2.0 * eps;
    const double hc = toolCurvedHeight(tool);
    double h = 0.0;
    if (!out.plunge && (m.rise > 0.0 || curved)) {
        const double zBig = std::max({std::fabs(m.z0), std::fabs(out.top), std::fabs(m.z1 + hc), 1e-300});
        const double levelUlps = 8.0 * std::ldexp(1.0, std::ilogb(zBig) - 52);
        if (ramp.width > 0.0) {
            const double simplified = curved && m.seg.kind() == SegmentKind3::Line ? 4.0 * chainTolerance(tool, ramp.width, ramp.step) : 0.0;
            h = thicknessFor(tool, m, false, out.zm, ramp.width - 32.0 * eps - simplified, levelUlps);
            if (!(h > 0.0))
                return false;
        }
        if (ramp.step > 0.0) {
            const double hs = ramp.step * (1.0 - 0x1p-40) - levelUlps;
            if (!(hs > 0.0))
                return false;
            h = h > 0.0 ? std::min(h, hs) : hs;
        }
        const double cap = static_cast<double>(limits.slabs > 0 ? limits.slabs : kDefaultSlabCap);
        if (h > 0.0 && std::ceil((m.rise + hc) / h) + std::ceil(m.rise / h) + 6.0 > cap)
            return false;
    }
    out.h = h;
    double bandEnd = 0.0;
    levelsOf(m, tool, out.plunge, h, grid, out.lv, bandEnd);
    if (!out.plunge) {
        for (std::size_t k = 0; k + 1 < out.lv.size(); ++k) {
            const double a = out.lv[k], b = out.lv[k + 1];
            if ((a < bandEnd && b > m.z0) || (a < out.top && b > out.top0))
                out.thick = std::max(out.thick, b - a);
        }
    }
    return true;
}

// The levels of v strictly inside the window.
std::vector<double> levelsWithin(const std::vector<double>& v, const Window& w)
{
    std::vector<double> r;
    for (double z : v)
        if (z > w.low && z < w.high)
            r.push_back(z);
    return r;
}

// The tips of one move that matter to a slab: those that span it (inner) or meet it (outer).
struct Tips {
    bool any = false;
    double lo = 0.0, hi = 0.0;
    bool operator==(const Tips& t) const { return any == t.any && (!any || (lo == t.lo && hi == t.hi)); }
};

// The margins are those of attempt(): a cut piece is narrowed (inner) or widened (outer) by zm.
Tips tipsOf(const RunMove& q, double L, double a, double b, bool outer)
{
    const Motion& m = q.m;
    Tips t;
    if (q.plunge || m.rise == 0.0) {   // one position, or one level: its levels are slab levels
        t.any = outer ? b > m.z0 && a < q.top : a >= m.z0 && b <= q.top;
        t.lo = m.z0;
        t.hi = m.z1;
        return t;
    }
    if (outer) {
        if (!(b > m.z0 && a < q.top))
            return t;
        t.lo = std::max(m.z0, sumDown(sumDown(a, -L), -q.zm));
        t.hi = std::min(m.z1, sumUp(b, q.zm));
        t.any = t.lo <= t.hi;
        return t;
    }
    if (!(a >= m.z0 && b <= q.top))
        return t;
    const double bl = b <= q.top0 ? m.z0 : sumUp(b, -L);
    t.lo = bl <= m.z0 ? m.z0 : sumUp(bl, q.zm);
    t.hi = a >= m.z1 ? m.z1 : sumDown(a, -q.zm);
    t.any = t.lo < t.hi;
    return t;
}

// Whether a path goes on from the point p. Two moves with a common end get it from their own arcs
// and differ there by rounding: a start within eps / 16 is moved to p, which moves no point of the
// path's first segment (at most a quarter turn) by more than eps / 8, a small part of delta.
bool follows(const Point& p, const Path& line, double eps)
{
    const Point& q = line.v.front().p;
    if (!(std::hypot(q.x - p.x, q.y - p.y) <= eps / 16.0))
        return false;
    return line.v.size() == 1 || std::hypot(line.v[1].p.x - p.x, line.v[1].p.y - p.y) > eps;
}

// One bound of one slab: the sweeps of the pieces, those that follow one another as one path.
bool sweepRun(const std::vector<RunMove>& run, const std::vector<Tips>& tips, double rho, bool outer, const Options& o,
              std::int64_t slab, Result3Info& res, double& usedEps, Region& out)
{
    const std::int64_t op = outer ? 1 : 0;
    BoundLoops loops;
    Path chain;
    auto flush = [&]() {
        if (chain.v.empty() || !(rho > 0.0))
            return true;
        const Path line = std::move(chain);
        chain = Path();
        return sweepOf(line, rho, o, slab, op, res, usedEps, loops);
    };
    for (std::size_t i = 0; i < run.size(); ++i) {
        if (!tips[i].any)
            continue;
        const RunMove& q = run[i];
        Piece p;
        if (q.plunge) {
            p.kind = Piece::Point;
            p.at = q.m.seg.start();
        } else {
            p = pieceBetween(q.m.seg, tips[i].lo, tips[i].hi);
        }
        if (p.kind == Piece::None || (p.kind == Piece::Point && !outer && !q.plunge))
            continue;
        Path line;
        if (p.kind == Piece::Point) {
            line.moveTo(Point{p.at.x, p.at.y});
        } else {
            if (p.seg.kind() != SegmentKind3::Line) {
                const Result3<HelixForm3> f = helixForm(p.seg);
                if (!f.hasValue() || std::fabs(f.value->sweep) >= 2.0 * 3.14159265358979323846) {
                    // Whole turns: the ring about the axis.
                    if (!flush() || !footprintOf(p, rho, o, slab, op, res, usedEps, loops))
                        return false;
                    continue;
                }
            }
            if (!detail3::centreline(q.down ? reversed(p.seg) : p.seg, line)) {
                refuse(res, Status3::NumericFailure, Reason3::BadParameter, slab);
                return false;
            }
        }
        if (!chain.v.empty() && follows(chain.v.back().p, line, o.eps)) {
            line.v.front().p = chain.v.back().p;
            chain.v.pop_back();
        } else if (!flush()) {
            return false;
        }
        chain.v.insert(chain.v.end(), line.v.begin(), line.v.end());
    }
    return flush() && regionOf(loops, o, slab, op, res, usedEps, out);
}

// The bounds of a run between the levels of the window; false with res set on failure.
bool runBounds(const std::vector<RunMove>& run, const Tool3& tool, double eps, const Window& window,
               const Limits3& limits, Result3Info& res, std::vector<RampSlab3>& out, RampReport3& rep)
{
    const double L = tool.length, delta = 16.0 * eps;
    const bool curved = tool.profile != CutterProfile3::FlatEnd;
    const double z0 = run.front().m.z0;   // the tip level of a curved tool's run
    res.status = Status3::Ok;
    res.tolerance.length = eps;
    if (tool.radius <= 2.0 * delta)
        res.reason = Reason3::CutterBelowTolerance;
    rep.delta = delta;
    std::vector<double> lv;
    for (const RunMove& q : run) {
        lv.insert(lv.end(), q.lv.begin(), q.lv.end());
        rep.zMargin = std::max(rep.zMargin, q.zm);
        rep.step = std::max(rep.step, q.thick);
        const double w = (q.m.rise > 0.0 || curved) && !q.plunge ? widthTerms(tool, q.m, false, q.zm, q.thick) : 0.0;
        rep.width = std::max(rep.width, w + 2.0 * delta);
    }
    sortUnique(lv);
    if (static_cast<std::int64_t>(lv.size()) - 1 > (limits.slabs > 0 ? limits.slabs : kDefaultSlabCap)) {
        refuse(res, Status3::ResourceLimit, Reason3::None);
        return false;
    }
    Options o;
    o.eps = detail3::nestedEps(eps);
    double usedEps = 0.0;
    std::vector<Tips> now[2], before[2];
    double rhoBefore[2] = {0.0, 0.0};
    for (std::size_t k = 0; k + 1 < lv.size(); ++k) {
        const double a = lv[k], b = lv[k + 1];
        if (!window.meets(a, b))
            continue;
        RampSlab3 sl;
        sl.low = a;
        sl.high = b;
        for (int side = 0; side < 2; ++side) {
            const bool outer = side == 1;
            now[side].clear();
            for (const RunMove& q : run)
                now[side].push_back(tipsOf(q, L, a, b, outer));
            Region& r = outer ? sl.outer : sl.inner;
            double rho = tool.radius;
            if (curved)   // the least radius of the slab, at its bottom, or the largest, at its top
                rho = outer ? outerRadius(tool, sumUp(b - z0, run.front().zm), 0.0) : innerRadius(tool, a - z0, 0.0);
            rho += outer ? delta : -delta;
            // The same pieces and radius as in the slab below, which follows it: the same region.
            if (!out.empty() && out.back().high == a && now[side] == before[side] && rho == rhoBefore[side]) {
                r = outer ? out.back().outer : out.back().inner;
            } else if (!sweepRun(run, now[side], rho, outer, o,
                                 static_cast<std::int64_t>(k), res, usedEps, r)) {
                return false;
            }
            before[side].swap(now[side]);
            rhoBefore[side] = rho;
        }
        if (sl.inner.empty() && sl.outer.empty())
            continue;
        rep.unresolvedVolume += (sl.outer.area() - sl.inner.area()) * (b - a);
        out.push_back(std::move(sl));
    }
    if (usedEps > eps) {   // the margins were made for a smaller one: bound the moves alone
        refuse(res, Status3::NumericFailure, Reason3::None);
        return false;
    }
    rep.slabs = out.size();
    return res.status == Status3::Ok || res.status == Status3::Repaired;
}

// ---- Chains: line moves of a curved tool that follow one another, at any tip levels. In a slab the
// cutter is a disc whose radius changes along the path. With discs at points of the path, each
// pair of neighbours bounds its part of the path by the hull of two discs, as for one line move. The
// union of these hulls is one loop with winding number >= 1 inside and 0 outside: down one side of
// the chain and up the other, along the outer tangents of neighbours, with arcs of the disc that two
// hulls share between them. As a cycle that loop is the sum of the hulls' loops less the loops of
// the shared discs; a point in a shared disc lies in both of its hulls, so wherever k > 0 hulls hold a
// point, at most k - 1 shared discs do.

struct ChainDisc {
    double x = 0.0, y = 0.0, rho = 0.0;
    bool operator==(const ChainDisc& d) const { return x == d.x && y == d.y && rho == d.rho; }
};
using Chain = std::vector<ChainDisc>;

// The loop of a chain of discs of positive radius, no disc (nearly) inside a neighbour, with straight
// edges only (arcs of one disc that end at its tangents are near ties, the slow case of the
// planar kernel). An arc that bulges out becomes chords (inner) or tangents (outer) within tol of it.
// One that runs back along the shared disc becomes chords: what that adds to the winding
// number lies in the disc.
void addChainLoop(const Chain& d, bool outer, double tol, BoundLoops& loops)
{
    if (d.empty())
        return;
    struct Side {
        double rx, ry, lx, ly;   // the unit normals of the right and of the left tangent
        double ex, ey, f, len;   // the direction, the taper angle, the length of the tangents
    };
    const std::size_t n = d.size();
    std::vector<Side> t(n - 1);
    for (std::size_t k = 0; k + 1 < n; ++k) {
        const double dx = d[k + 1].x - d[k].x, dy = d[k + 1].y - d[k].y, len = std::hypot(dx, dy);
        const double ex = dx / len, ey = dy / len;
        const double sn = std::max(-1.0, std::min(1.0, (d[k + 1].rho - d[k].rho) / len));
        const double cs = std::sqrt((1.0 - sn) * (1.0 + sn));
        t[k] = Side{-sn * ex + cs * ey, -sn * ey - cs * ex, -sn * ex - cs * ey, -sn * ey + cs * ex, ex, ey, std::asin(sn), len * cs};
    }
    Path out;
    auto go = [&](double x, double y) {
        if (out.v.empty())
            out.moveTo(Point{x, y});
        else if (out.v.back().p.x != x || out.v.back().p.y != y)
            out.lineTo(Point{x, y});
    };
    // The arc of disc q from normal a to normal b, through angle turn.
    auto arc = [&](const ChainDisc& q, double ax, double ay, double bx, double by, double turn) {
        // rho (1 / cos(step / 2) - 1) <= tol, the more than the sagitta of the step
        const double most = turn > 0.0 ? 2.0 * std::acos(q.rho / (q.rho + tol)) : 1.5707963267948966;
        const int parts = static_cast<int>(std::min(4096.0, std::max(1.0, std::ceil(std::fabs(turn) / std::min(most, 1.5)))));
        const double step = turn / parts, r = q.rho / std::cos(0.5 * step);
        for (int i = 0; i < parts; ++i) {
            if (outer && turn > 0.0) {
                const double co = std::cos((i + 0.5) * step), si = std::sin((i + 0.5) * step);
                go(q.x + r * (ax * co - ay * si), q.y + r * (ax * si + ay * co));
            } else if (i > 0) {
                const double co = std::cos(i * step), si = std::sin(i * step);
                go(q.x + q.rho * (ax * co - ay * si), q.y + q.rho * (ax * si + ay * co));
            }
        }
        go(q.x + q.rho * bx, q.y + q.rho * by);
    };
    if (d.size() == 1) {
        arc(d[0], 1.0, 0.0, 1.0, 0.0, 2.0 * 3.14159265358979323846);
        if (out.v.back().p.x == out.v.front().p.x && out.v.back().p.y == out.v.front().p.y)
            out.v.pop_back();
        out.close();
        loops.add(out);
        return;
    }
    // The join on one side: the tangent that ends at normal a, the next one that starts at normal b.
    auto join = [&](const ChainDisc& q, double ax, double ay, double bx, double by, double turn, double lenA, double lenB) {
        const double dot = ax * bx + ay * by;
        if (std::fabs(turn) < 1.0 && dot > 0.5) {
            // The tangents meet at X = q + rho (a + b) / (1 + a.b), reach off their ends. On a hollow
            // side X is where the boundaries of the two hulls cross.
            const double reach = q.rho * std::fabs(ax * by - ay * bx) / (1.0 + dot);
            const double over = q.rho * (std::sqrt(2.0 / (1.0 + dot)) - 1.0);
            if (turn <= 0.0 ? reach <= 0.5 * std::min(lenA, lenB) : outer && over <= tol) {
                const double k = q.rho / (1.0 + dot);
                go(q.x + k * (ax + bx), q.y + k * (ay + by));
                return;
            }
            if (turn > 0.0 && !outer && over <= tol) {   // the sagitta is less than over
                go(q.x + q.rho * ax, q.y + q.rho * ay);
                go(q.x + q.rho * bx, q.y + q.rho * by);
                return;
            }
        }
        go(q.x + q.rho * ax, q.y + q.rho * ay);
        arc(q, ax, ay, bx, by, turn);
    };
    std::vector<double> turn(n, 0.0);   // of the path at its inner points
    for (std::size_t k = 1; k + 1 < n; ++k)
        turn[k] = std::atan2(t[k - 1].ex * t[k].ey - t[k - 1].ey * t[k].ex, t[k - 1].ex * t[k].ex + t[k - 1].ey * t[k].ey);
    const double pi = 3.14159265358979323846;
    go(d[0].x + d[0].rho * t[0].rx, d[0].y + d[0].rho * t[0].ry);
    for (std::size_t k = 1; k + 1 < n; ++k)
        join(d[k], t[k - 1].rx, t[k - 1].ry, t[k].rx, t[k].ry, turn[k] - (t[k].f - t[k - 1].f), t[k - 1].len, t[k].len);
    const Side& e = t.back();
    go(d[n - 1].x + d[n - 1].rho * e.rx, d[n - 1].y + d[n - 1].rho * e.ry);
    arc(d[n - 1], e.rx, e.ry, e.lx, e.ly, pi + 2.0 * e.f);
    for (std::size_t k = n - 1; k-- > 1;)
        join(d[k], t[k].lx, t[k].ly, t[k - 1].lx, t[k - 1].ly, -turn[k] - (t[k].f - t[k - 1].f), t[k].len, t[k - 1].len);
    go(d[0].x + d[0].rho * t[0].lx, d[0].y + d[0].rho * t[0].ly);
    arc(d[0], t[0].lx, t[0].ly, t[0].rx, t[0].ry, pi - 2.0 * t[0].f);
    if (out.v.size() > 1 && out.v.back().p.x == out.v.front().p.x && out.v.back().p.y == out.v.front().p.y)
        out.v.pop_back();
    out.close();
    loops.add(out);
}

// The loops of the hulls of neighbouring discs of a chain of discs of positive radius. Discs are left out
// where the hull of those that stay differs little: with every radius tol smaller (inner) or larger
// (outer), it still lies in (or holds) the union of the hulls of all.
void addPart(const Chain& all, bool outer, double eps, double tol, BoundLoops& loops)
{
    const double same = eps / 16.0;   // discs at one point: a small part of delta
    Chain q, d;
    for (const ChainDisc& p : all) {
        // Inner discs at one point with other radii stay (a near plunge): they are nested, below.
        if (!q.empty() && std::hypot(p.x - q.back().x, p.y - q.back().y) <= same &&
            (outer || std::fabs(p.rho - q.back().rho) <= std::max(same, p.rho * 0x1p-20))) {
            q.back().rho = outer ? std::max(q.back().rho, p.rho) : std::min(q.back().rho, p.rho);
            continue;
        }
        q.push_back(p);
    }
    for (std::size_t i = 0; i < q.size();) {
        d.push_back(q[i]);
        d.back().rho += outer ? tol : -tol;
        std::size_t k = i + 1;
        for (; k + 1 < q.size() && k - i < 64; ++k) {
            const double dx = q[k + 1].x - q[i].x, dy = q[k + 1].y - q[i].y, len = std::hypot(dx, dy);
            bool ok = len > 0.0;
            double before = 0.0;
            for (std::size_t j = i + 1; ok && j <= k; ++j) {
                const double ax = q[j].x - q[i].x, ay = q[j].y - q[i].y, along = (ax * dx + ay * dy) / len;
                const double off = std::fabs(ax * dy - ay * dx) / len;
                const double more = q[j].rho - (q[i].rho + (q[k + 1].rho - q[i].rho) * (along / len));
                ok = along >= before && along <= len && off + std::fabs(more) <= 0.999 * tol;
                before = along;
            }
            if (!ok)
                break;
        }
        i = k;
    }
    // A disc (nearly) inside a neighbour ends the loop: their hull is the larger disc (which an
    // outer bound grows to hold the smaller one first).
    const double nearOne = 1.0 - 0x1p-20;
    auto nested = [&](std::size_t k) {
        return std::fabs(d[k + 1].rho - d[k].rho) >= nearOne * std::hypot(d[k + 1].x - d[k].x, d[k + 1].y - d[k].y);
    };
    if (outer) {
        bool grown = true;
        for (int round = 0; grown && round < 64; ++round) {
            grown = false;
            for (std::size_t k = 0; k + 1 < d.size(); ++k) {
                if (!nested(k))
                    continue;
                ChainDisc& big = d[k].rho >= d[k + 1].rho ? d[k] : d[k + 1];
                const ChainDisc& small = d[k].rho >= d[k + 1].rho ? d[k + 1] : d[k];
                const double need = (small.rho + std::hypot(big.x - small.x, big.y - small.y)) * (1.0 + 0x1p-50);
                if (big.rho < need) {
                    big.rho = need;
                    grown = true;
                }
            }
        }
    }
    Chain part;
    for (std::size_t k = 0; k < d.size(); ++k) {
        if (d[k].rho > 0.0)
            part.push_back(d[k]);
        if (k + 1 < d.size() && d[k].rho > 0.0 && d[k + 1].rho > 0.0 && !nested(k))
            continue;
        // One disc alone inside a neighbour adds nothing.
        const bool inside = part.size() == 1 && ((k + 1 < d.size() && nested(k) && d[k + 1].rho >= d[k].rho) ||
                                                 (k > 0 && nested(k - 1) && d[k - 1].rho > d[k].rho));
        if (!inside)
            addChainLoop(part, outer, tol, loops);
        part.clear();
    }
}

// A chain: its parts between the discs of no radius.
void addChain(const Chain& d, bool outer, double eps, double tol, BoundLoops& loops)
{
    Chain part;
    for (const ChainDisc& p : d) {
        if (p.rho > 0.0) {
            part.push_back(p);
        } else if (!part.empty()) {
            addPart(part, outer, eps, tol, loops);
            part.clear();
        }
    }
    if (!part.empty())
        addPart(part, outer, eps, tol, loops);
}

// The discs of the moves of a chain in the slab [a, b): for an inner bound those of the tips that
// span the slab, each with its radius at a (concave in the tip level, so that of the tips between two
// discs is at least the one between theirs); for an outer bound discs at the ends of tip intervals,
// each with the larger radius at b of the lowest tips of the two intervals that it ends.
void chainDiscs(const std::vector<RunMove>& run, const std::vector<std::vector<double>>& grids, const Tool3& tool, double a, double b,
                bool outer, double margin, double eps, std::vector<Chain>& chains)
{
    const double L = tool.length;
    chains.clear();
    Chain mine;
    for (std::size_t i = 0; i < run.size(); ++i) {
        const RunMove& q = run[i];
        const Motion& m = q.m;
        const double zm = q.zm, delta = margin + q.e;
        const Point3 p0 = m.seg.start(), p1 = m.seg.end();
        mine.clear();
        auto at = [&](double tau, double rho) {
            if (m.rise == 0.0 || tau <= m.z0)
                return ChainDisc{p0.x, p0.y, rho};
            if (tau >= m.z1)
                return ChainDisc{p1.x, p1.y, rho};
            const double s = (tau - m.z0) / m.rise;
            return ChainDisc{p0.x + s * (p1.x - p0.x), p0.y + s * (p1.y - p0.y), rho};
        };
        if (m.rise == 0.0) {
            double rho = -1.0;
            bool any = false;
            if (outer) {
                any = m.z0 < sumUp(b, zm) && q.top0 > sumDown(a, -zm);
                rho = outerRadius(tool, sumUp(b - m.z0, zm), 0.0) + delta;
            } else {
                any = sumUp(m.z0, q.e) <= a && b <= sumDown(q.top0, -q.e);
                rho = any ? innerRadius(tool, std::max(0.0, sumDown(a - m.z0, -q.e)), 0.0) - delta : rho;
            }
            if (any)
                mine = {ChainDisc{p0.x, p0.y, rho}, ChainDisc{p1.x, p1.y, rho}};
        } else {
            double lo, hi;
            if (outer) {
                lo = std::max(m.z0, sumDown(sumDown(a, -L), -zm));
                hi = std::min(m.z1, sumUp(b, zm));
            } else {
                const double bl = b <= q.top0 ? m.z0 : sumUp(b, -L);
                lo = std::max(m.z0, bl <= m.z0 ? m.z0 : sumUp(bl, zm));
                hi = a >= m.z1 ? m.z1 : sumDown(a, -zm);
                if (q.e > 0.0) {   // no end of a chord is exact
                    lo = std::max(m.z0, sumUp(sumUp(b, -L), zm));
                    hi = std::min(m.z1, sumDown(a, -zm));
                }
            }
            if (lo <= hi) {
                std::vector<double> pts{lo};
                for (double tau : grids[i])
                    if (tau > lo && tau < hi)
                        pts.push_back(tau);
                if (hi > lo)
                    pts.push_back(hi);
                double before = 0.0;
                for (std::size_t j = 0; j < pts.size(); ++j) {
                    double rho;
                    if (outer) {
                        const double own = outerRadius(tool, sumUp(b - pts[j], zm), 0.0) + delta;
                        // The last point starts no interval.
                        rho = j == 0 ? own : j + 1 == pts.size() ? before : std::max(before, own);
                        before = own;
                    } else {
                        rho = innerRadius(tool, std::max(0.0, sumDown(a - pts[j], -zm)), 0.0) - delta;
                    }
                    mine.push_back(at(pts[j], rho));
                }
            }
        }
        if (mine.empty())
            continue;
        if (q.down)
            std::reverse(mine.begin(), mine.end());
        // Discs at one point are neighbours in the chain, whichever moves they come from.
        // The radii at the common end differ when one move is level (it has no tip-level margin): an
        // inner bound takes the smaller one, unless that costs a visible part of the other move.
        if (!chains.empty() && std::hypot(mine.front().x - chains.back().back().x, mine.front().y - chains.back().back().y) <= eps / 16.0 &&
            (outer || std::fabs(mine.front().rho - chains.back().back().rho) <= tool.radius * 0x1p-20)) {
            ChainDisc& j = chains.back().back();
            j.rho = outer ? std::max(j.rho, mine.front().rho) : std::min(j.rho, mine.front().rho);
            chains.back().insert(chains.back().end(), mine.begin() + 1, mine.end());
        } else {
            chains.push_back(mine);
        }
    }
}

// The bounds of a chain of line moves between the levels of the window, as runBounds.
bool chainBounds(const std::vector<RunMove>& run, const Tool3& tool, double tol, double eps, const Window& window,
                 const Limits3& limits, Result3Info& res, std::vector<RampSlab3>& out, RampReport3& rep, double* used = nullptr)
{
    const double delta = 16.0 * eps, hc = toolCurvedHeight(tool);
    res.status = Status3::Ok;
    res.tolerance.length = eps;
    if (tool.radius <= 2.0 * delta)
        res.reason = Reason3::CutterBelowTolerance;
    rep.delta = delta;
    std::vector<double> lv;
    std::vector<std::vector<double>> grids;
    for (const RunMove& q : run) {
        lv.insert(lv.end(), q.lv.begin(), q.lv.end());
        rep.zMargin = std::max(rep.zMargin, q.zm);
        rep.step = std::max(rep.step, q.thick);
        rep.delta = std::max(rep.delta, delta + q.e);
        rep.width = std::max(rep.width, q.e > 0.0 ? q.width : widthTerms(tool, q.m, false, q.zm, q.thick) + 2.0 * delta + 4.0 * tol);
        // The tip levels of its discs: its levels, and steps of at most 1/32 of the curved height.
        std::vector<double> g;
        if (q.m.rise > 0.0) {
            const double span = q.h > 0.0 ? q.h : q.m.rise, dtau = hc > 0.0 ? std::min(span, hc / 32.0) : span;
            std::vector<double> tg{q.m.z0};
            for (double z : q.lv)
                if (z > q.m.z0 && z < q.m.z1)
                    tg.push_back(z);
            tg.push_back(q.m.z1);
            for (std::size_t j = 0; j + 1 < tg.size(); ++j) {
                g.push_back(tg[j]);
                const double n = std::ceil((tg[j + 1] - tg[j]) / dtau);
                for (double k = 1.0; k < n && n < 1e7; k += 1.0)
                    g.push_back(tg[j] + k * (tg[j + 1] - tg[j]) / n);
            }
        }
        grids.push_back(std::move(g));
    }
    sortUnique(lv);
    if (static_cast<std::int64_t>(lv.size()) - 1 > (limits.slabs > 0 ? limits.slabs : kDefaultSlabCap)) {
        refuse(res, Status3::ResourceLimit, Reason3::None);
        return false;
    }
    Options o;
    o.eps = detail3::nestedEps(eps);
    double usedEps = 0.0;
    std::vector<Chain> now, before[2];
    for (std::size_t k = 0; k + 1 < lv.size(); ++k) {
        const double a = lv[k], b = lv[k + 1];
        if (!window.meets(a, b))
            continue;
        RampSlab3 sl;
        sl.low = a;
        sl.high = b;
        for (int side = 0; side < 2; ++side) {
            const bool outer = side == 1;
            chainDiscs(run, grids, tool, a, b, outer, delta, o.eps, now);
            Region& r = outer ? sl.outer : sl.inner;
            if (!out.empty() && out.back().high == a && now == before[side]) {
                r = outer ? out.back().outer : out.back().inner;
            } else {
                BoundLoops loops;
                for (const Chain& q : now)
                    addChain(q, outer, o.eps, tol, loops);
                if (!regionOf(loops, o, static_cast<std::int64_t>(k), side, res, usedEps, r))
                    return false;
            }
            before[side].swap(now);
        }
        if (sl.inner.empty() && sl.outer.empty())
            continue;
        rep.unresolvedVolume += (sl.outer.area() - sl.inner.area()) * (b - a);
        out.push_back(std::move(sl));
    }
    if (used)
        *used = usedEps;
    if (usedEps > eps) {
        refuse(res, Status3::NumericFailure, Reason3::None);
        return false;
    }
    rep.slabs = out.size();
    return res.status == Status3::Ok || res.status == Status3::Repaired;
}

// attempt() for an arc or helix about x or y: the chain of its chords.
bool verticalAttempt(const Motion& m, const Tool3& tool, double W, double step, double eps, const Limits3& limits,
                     const Window& window, Result3Info& res, Attempt& at)
{
    std::vector<RunMove> chords;
    at.report.budgetWidth = W;
    at.report.budgetStep = step;
    if (!verticalMoves(m, tool, W, step, eps, limits, window.grid, res, chords))
        return false;
    const bool ok = chainBounds(chords, tool, verticalTolerance(tool, W, step), eps, window, limits, res, at.slabs, at.report, &at.usedEps);
    return ok || at.usedEps > eps;   // with that eps the attempt runs again
}

// The work of rampBounds: true with the slabs in out, or false with the failure in res.
bool computeBounds(const Segment3& move, const Tool3& tool, const RampOptions3& ramp, const Options3& opt,
                   const Limits3& limits, const Window& window, Result3Info& res, std::vector<RampSlab3>& out,
                   RampReport3& report)
{
    res.status = Status3::Ok;
    if (!checkTool(tool, res))
        return false;
    if (!(ramp.width >= 0.0) || !std::isfinite(ramp.width) || !(ramp.volume >= 0.0) || !std::isfinite(ramp.volume) ||
        !(ramp.step >= 0.0) || !std::isfinite(ramp.step)) {
        refuse(res, Status3::InvalidInput, Reason3::BadParameter);
        return false;
    }
    Motion m;
    if (!motionOf(move, m, res))
        return false;
    const double r = tool.radius;
    if (!(sumUp(m.z1, tool.length) <= 0x1p250)) {
        refuse(res, Status3::InvalidInput, Reason3::OutsideDomain);
        return false;
    }
    Box3 wb;
    wb.xmin = m.box.xmin - 2.0 * r;
    wb.ymin = m.box.ymin - 2.0 * r;
    wb.xmax = m.box.xmax + 2.0 * r;
    wb.ymax = m.box.ymax + 2.0 * r;
    wb.zmin = wb.zmax = 0.0;
    const Result3<Tolerance3> tol = tolerances3(wb, opt);
    if (!tol.hasValue()) {
        res = static_cast<const Result3Info&>(tol);
        return false;
    }
    double eps = tol.value->length;
    // The first width of a volume budget without a width: the size of the bands.
    double W = ramp.width, step = ramp.step;
    if (W == 0.0 && step == 0.0 && ramp.volume > 0.0)
        step = std::max(m.rise, r);

    // A planar operation that used a larger eps than delta was formed from makes the attempt
    // run again with that eps; a volume budget halves the width until it is met.
    for (int round = 0; round < 64; ++round) {
        Result3Info run;
        run.status = Status3::Ok;
        run.tolerance = *tol.value;
        run.tolerance.length = eps;
        Attempt at;
        const bool ok = m.vertical ? verticalAttempt(m, tool, W, step, eps, limits, window, run, at)
                                   : attempt(m, tool, W, step, eps, limits, window, run, at);
        report = at.report;
        if (!ok) {
            res = run;
            if (round > 0 && run.status == Status3::ResourceLimit)
                res.reason = Reason3::BadParameter;   // the volume budget was not reached
            return false;
        }
        if (at.usedEps > eps) {
            eps = at.usedEps;
            continue;
        }
        if (ramp.volume > 0.0 && at.report.unresolvedVolume > ramp.volume) {
            if (W > 0.0)
                W = 0.5 * (W + 32.0 * eps);   // keep W above 2 delta: halve its useful part
            if (step > 0.0 || W == 0.0)
                step = 0.5 * (step > 0.0 ? step : std::max(m.rise, r));
            continue;
        }
        res = run;
        if (run.status != Status3::Ok && run.status != Status3::Repaired)
            return false;
        out = std::move(at.slabs);
        return true;
    }
    refuse(res, Status3::ResourceLimit, Reason3::BadParameter);
    return false;
}

// Takes the reports of a nested 3D operation into info; false (with its failure) when it failed.
template <class T>
bool take(Result3Info& info, const Result3<T>& r)
{
    for (const NestedReport& n : r.nested)
        info.nested.push_back(n);
    info.tolerance.length = std::max(info.tolerance.length, r.tolerance.length);
    if (!r.hasValue()) {
        info.status = r.status;
        info.reason = r.reason;
        info.slab = r.slab;
        return false;
    }
    if (r.status == Status3::Repaired && info.status == Status3::Ok)
        info.status = Status3::Repaired;
    return true;
}

// The union of the solids given to add(), in order: a move overlaps the moves beside it in the
// path, so solids of equal counts are united in pairs, as the digits of a binary counter carry.
// Every solid passes through about log2(n) unions and most unions are small.
class Uniter {
public:
    Uniter(const Frame3& frame, const Options3& opt, const Limits3& limits) : m_frame(frame), m_opt(opt), m_limits(limits) {}

    bool add(LayeredSolid solid, Result3Info& info)
    {
        m_part.push_back(Part{std::move(solid), 1});
        while (m_part.size() >= 2 && m_part[m_part.size() - 2].count == m_part.back().count)
            if (!carry(info))
                return false;
        return true;
    }
    bool finish(Result3Info& info, LayeredSolid& out)
    {
        while (m_part.size() >= 2)
            if (!carry(info))
                return false;
        out = m_part.empty() ? LayeredSolid(m_frame) : std::move(m_part.back().solid);
        m_part.clear();
        return true;
    }

private:
    struct Part {
        LayeredSolid solid;
        std::size_t count;
    };
    bool carry(Result3Info& info)
    {
        Part last = std::move(m_part.back());
        m_part.pop_back();
        m_part.back().count += last.count;
        return take(info, applyBoolean(m_part.back().solid, BoolOp::Union, last.solid, m_opt, m_limits));
    }
    Frame3 m_frame;
    Options3 m_opt;
    Limits3 m_limits;
    std::vector<Part> m_part;
};

// The inner (or the outer) bounds as a solid in the frame of the stock, between its lowest and its
// highest level: what is above or below takes no part in a subtraction from it. False with res set.
bool solidOf(const LayeredSolid& stock, const std::vector<RampSlab3>& bounds, bool inner, const Limits3& limits,
             Result3Info& res, LayeredSolid& out)
{
    std::vector<Slab3> slabs;
    if (!stock.slabs().empty()) {
        const double bottom = stock.slabs().front().zLow, top = stock.slabs().back().zHigh;
        for (const RampSlab3& s : bounds) {
            const Region& r = inner ? s.inner : s.outer;
            const double low = std::max(s.low, bottom), high = std::min(s.high, top);
            if (!r.empty() && low < high)
                slabs.push_back(Slab3{low, high, r});
        }
    }
    const Result3<LayeredSolid> solid = makeLayeredSolid(stock.frame(), slabs, limits);
    if (!solid.hasValue()) {
        res = static_cast<const Result3Info&>(solid);
        return false;
    }
    out = *solid.value;
    return true;
}

// stock minus innerU as one transaction, and the uncertain volume: the stock the cut keeps that
// outerU covers, volume(stock - innerU) - volume(stock - outerU).
bool applyRemoval(LayeredSolid& stock, const LayeredSolid& innerU, const LayeredSolid& outerU, const Options3& opt,
                  const Limits3& limits, Result3Info& info, RampReport3& rep)
{
    Result3<LayeredSolid> after = subtract(stock, innerU, opt, limits);
    if (!take(info, after))
        return false;
    const Result3<LayeredSolid> sure = subtract(stock, outerU, opt, limits);
    if (!take(info, sure))
        return false;
    const Result3<double> va = volume(*after.value), vs = volume(*sure.value);
    if (!take(info, va) || !take(info, vs))
        return false;
    rep.uncertainVolume = std::max(0.0, *va.value - *vs.value);
    stock = std::move(*after.value);
    return true;
}

Result3<RampReport3> finish(Result3Info info, bool ok, const RampReport3& rep)
{
    Result3<RampReport3> res;
    static_cast<Result3Info&>(res) = std::move(info);
    if (ok)
        res.value.emplace(rep);
    return res;
}

} // namespace

Result3<std::vector<RampSlab3>> rampBounds(const Segment3& move, const Tool3& tool, const RampOptions3& ramp,
                                           const Options3& opt, const Limits3& limits, RampReport3* report)
{
    Result3Info info;
    std::vector<RampSlab3> slabs;
    RampReport3 rep;
    const bool ok = computeBounds(move, tool, ramp, opt, limits, Window(), info, slabs, rep);
    Result3<std::vector<RampSlab3>> res;
    static_cast<Result3Info&>(res) = std::move(info);
    if (ok)
        res.value.emplace(std::move(slabs));
    if (report)
        *report = rep;
    return res;
}

Result3<std::vector<RampSlab3>> rampBounds(const Segment3& move, const Cutter3& cutter, const RampOptions3& ramp,
                                           const Options3& opt, const Limits3& limits, RampReport3* report)
{
    if (cutter.profile == CutterProfile3::BullNose || cutter.profile == CutterProfile3::Drill) {
        Result3<std::vector<RampSlab3>> res;
        refuse(res, Status3::InvalidInput, Reason3::BadParameter);
        return res;
    }
    return rampBounds(move, toolOf(cutter), ramp, opt, limits, report);
}

Result3<RampReport3> cutRamp(LayeredSolid& stock, const Segment3& move, const Tool3& tool, const RampOptions3& ramp,
                             const Options3& opt, const Limits3& limits)
{
    Result3Info info;
    std::vector<RampSlab3> bounds;
    RampReport3 rep;
    if (!computeBounds(move, tool, ramp, opt, limits, Window(), info, bounds, rep))
        return finish(info, false, rep);
    LayeredSolid innerU, outerU;
    if (!solidOf(stock, bounds, true, limits, info, innerU) ||
        !solidOf(stock, bounds, false, limits, info, outerU))
        return finish(info, false, rep);
    const bool ok = applyRemoval(stock, innerU, outerU, opt, limits, info, rep);
    return finish(info, ok, rep);
}

Result3<RampReport3> cutRamp(LayeredSolid& stock, const Segment3& move, const Cutter3& cutter,
                             const RampOptions3& ramp, const Options3& opt, const Limits3& limits)
{
    if (cutter.profile == CutterProfile3::BullNose || cutter.profile == CutterProfile3::Drill) {
        Result3Info info;
        refuse(info, Status3::InvalidInput, Reason3::BadParameter);
        return finish(info, false, RampReport3());
    }
    return cutRamp(stock, move, toolOf(cutter), ramp, opt, limits);
}

Result3<RampReport3> cutPathBounded(LayeredSolid& stock, const Path3& path, const std::vector<bool>& cutting,
                                    const Tool3& tool, const RampOptions3& ramp, const Options3& opt,
                                    const Limits3& limits, LayeredSolid* outerBounds)
{
    Result3Info info;
    info.status = Status3::Ok;
    RampReport3 total;
    if (!(path.frame() == stock.frame())) {
        refuse(info, Status3::InvalidInput, Reason3::FrameMismatch);
        return finish(info, false, total);
    }
    if (cutting.size() != path.size()) {
        refuse(info, Status3::InvalidInput, Reason3::BadParameter);
        return finish(info, false, total);
    }
    if (!checkTool(tool, info))
        return finish(info, false, total);
    // One tolerance for the call, of the XY box of the stock and of every grown move, as in
    // cutStock: with one of its own each move would have another margin delta, and the discs that
    // two moves share at their common end would be a few eps apart instead of the same.
    Box3 wb;
    bool any = false;
    auto grow = [&](double xmin, double ymin, double xmax, double ymax) {
        wb.xmin = any ? std::min(wb.xmin, xmin) : xmin;
        wb.ymin = any ? std::min(wb.ymin, ymin) : ymin;
        wb.xmax = any ? std::max(wb.xmax, xmax) : xmax;
        wb.ymax = any ? std::max(wb.ymax, ymax) : ymax;
        any = true;
    };
    for (const Slab3& s : stock.slabs()) {
        const Box b = s.region.bounds();
        grow(b.xmin, b.ymin, b.xmax, b.ymax);
    }
    double lowest = HUGE_VAL;   // tip level
    for (std::size_t i = 0; i < path.size(); ++i) {
        if (!cutting[i])
            continue;
        const Result3<Box3> b = bounds3(path.segments()[i]);
        if (!b.hasValue())   // refused below, with its index
            continue;
        const Segment3& g = path.segments()[i];
        const bool ends = g.kind() == SegmentKind3::Line || g.axis() == Axis3::Z;
        lowest = std::min(lowest, ends ? std::min(g.start().z, g.end().z) : b.value->zmin);
        grow(b.value->xmin - 2.0 * tool.radius, b.value->ymin - 2.0 * tool.radius, b.value->xmax + 2.0 * tool.radius,
             b.value->ymax + 2.0 * tool.radius);
    }
    Options3 one3 = opt;
    if (any) {
        wb.zmin = wb.zmax = 0.0;
        const Result3<Tolerance3> tol = tolerances3(wb, opt);
        if (!tol.hasValue()) {
            static_cast<Result3Info&>(info) = static_cast<const Result3Info&>(tol);
            return finish(info, false, total);
        }
        one3.eps = detail3::nestedEps(tol.value->length);
    }
    Uniter inners(stock.frame(), one3, limits), outers(stock.frame(), one3, limits);
    Window window;   // a volume budget counts the whole bounds of a move
    if (!(ramp.volume > 0.0) && !stock.slabs().empty()) {
        window.low = stock.slabs().front().zLow;
        window.high = stock.slabs().back().zHigh;
    }
    // Common levels for a curved tool, from the lowest tip in the stock to the top of the stock.
    if (std::isfinite(window.low) && tool.profile != CutterProfile3::FlatEnd) {
        const double low = std::max(std::min(window.high, lowest), window.low);
        const double most = ramp.step > 0.0 ? ramp.step : toolCurvedHeight(tool);
        const double zBig = std::max({std::fabs(low), std::fabs(window.high), 1e-300});
        const double span = window.high - low;
        const double h = most * (1.0 - 0x1p-40) - 16.0 * std::ldexp(1.0, std::ilogb(zBig) - 52);
        if (span > 0.0 && h > 0.0 && std::isfinite(span / h) && span / h < 1e9) {
            window.grid.base = low;
            window.grid.top = window.high;
            window.grid.n = std::ceil(span / h);
            window.grid.step = span / window.grid.n;
        }
    }
    // Adds the bounds of the moves from first on; false with info set on failure.
    auto add = [&](std::size_t first, bool ok, Result3Info& one, const std::vector<RampSlab3>& bounds,
                   const RampReport3& rep) {
        const std::int64_t idx = static_cast<std::int64_t>(first);
        for (NestedReport n : one.nested) {
            n.operation = idx;
            info.nested.push_back(n);
        }
        info.tolerance.length = std::max(info.tolerance.length, one.tolerance.length);
        LayeredSolid inner, outer;
        bool good = ok && solidOf(stock, bounds, true, limits, one, inner) &&
                    solidOf(stock, bounds, false, limits, one, outer);
        if (good) {
            if (one.status == Status3::Repaired && info.status == Status3::Ok)
                info.status = Status3::Repaired;
            if (one.reason == Reason3::CutterBelowTolerance)
                info.reason = Reason3::CutterBelowTolerance;
            good = inners.add(std::move(inner), one) && outers.add(std::move(outer), one);
        }
        if (!good) {
            info.status = one.status;
            info.reason = one.reason;
            info.slab = one.slab;
            info.segment = idx;
            info.operation = idx;
            return false;
        }
        total.slabs += rep.slabs;
        total.unresolvedVolume += rep.unresolvedVolume;
        total.width = std::max(total.width, rep.width);
        total.delta = std::max(total.delta, rep.delta);
        total.zMargin = std::max(total.zMargin, rep.zMargin);
        total.budgetWidth = std::max(total.budgetWidth, ramp.volume > 0.0 ? rep.budgetWidth : ramp.width);
        total.budgetStep = std::max(total.budgetStep, ramp.volume > 0.0 ? rep.budgetStep : ramp.step);
        total.step = std::max(total.step, rep.step);
        return true;
    };
    const bool budgets = ramp.width >= 0.0 && std::isfinite(ramp.width) && ramp.step >= 0.0 &&
                         std::isfinite(ramp.step) && ramp.volume == 0.0;
    const bool runs = budgets && one3.eps > 0.0;
    for (std::size_t i = 0; i < path.size();) {
        if (!cutting[i]) {
            ++i;
            continue;
        }
        // The run from i: a move joins while the sweeps of all slabs cost no more than those of
        // the parts and the unions that they save (about kUnion segments each).
        std::size_t end = i + 1;
        std::vector<RunMove> run(1);
        bool chained = false;   // line moves, or arcs about x or y, of a curved tool, not all at one tip level
        const bool curved = tool.profile != CutterProfile3::FlatEnd;
        auto isVertical = [&](std::size_t k) {
            const Segment3& g = path.segments()[k];
            return g.kind() != SegmentKind3::Line && g.axis() != Axis3::Z;
        };
        // Move k as a part of a run: one, or the chords of a vertical arc.
        auto partsOf = [&](std::size_t k, std::vector<RunMove>& parts) {
            parts.assign(1, RunMove());
            if (!isVertical(k))
                return runMoveOf(path.segments()[k], tool, ramp, one3.eps, limits, window.grid, parts[0]);
            Result3Info ignored;
            Motion m;
            return curved && motionOf(path.segments()[k], m, ignored) && sumUp(m.z1, tool.length) <= 0x1p250 &&
                   verticalMoves(m, tool, ramp.width, ramp.step, one3.eps, limits, window.grid, ignored, parts);
        };
        if (runs && partsOf(i, run)) {
            // A long run that meets itself often costs more than the unions it saves.
            constexpr std::size_t kUnion = 8, kRunMoves = 16, kChainMoves = 256;
            auto isLine = [&](std::size_t k) { return path.segments()[k].kind() == SegmentKind3::Line || isVertical(k); };
            // A level stretch of some moves at one tip level is a run of its own (one sweep for each
            // bound); a shorter one is a part of a chain.
            auto levelStretch = [&](std::size_t k) {
                std::size_t n = 0;
                for (; n < 4 && k + n < path.size() && cutting[k + n]; ++n) {
                    const Segment3& g = path.segments()[k + n];
                    if (isVertical(k + n) || g.start().z != g.end().z || g.start().z != path.segments()[k].start().z)
                        break;
                }
                return n;
            };
            if (curved && isLine(i)) {
                const std::size_t k = i + levelStretch(i);   // a sloped line after a short stretch
                chained = k < i + 4 && k < path.size() && cutting[k] && isLine(k);
                for (std::size_t q = i; chained && q < k; ++q)
                    chained = isLine(q);
            }
            std::vector<double> lv = levelsWithin(run[0].lv, window);
            for (; end < path.size() && cutting[end] && run.size() < (chained ? kChainMoves : kRunMoves); ++end) {
                std::vector<RunMove> parts;
                if (!partsOf(end, parts))
                    break;
                const RunMove& q = parts.front();
                if (chained ? !isLine(end) || levelStretch(end) >= 4
                            : isVertical(end) || (curved && (q.m.rise > 0.0 || q.m.z0 != run.front().m.z0)))
                    break;
                const std::vector<double> mine = levelsWithin(q.lv, window);
                std::vector<double> all;
                std::set_union(lv.begin(), lv.end(), mine.begin(), mine.end(), std::back_inserter(all));
                const std::size_t n = end - i;
                if ((all.size() + 1) * (n + 1) > (lv.size() + 1) * n + (mine.size() + 1) + (all.size() + 1) * kUnion)
                    break;
                lv.swap(all);
                run.insert(run.end(), std::make_move_iterator(parts.begin()), std::make_move_iterator(parts.end()));
            }
        }
        if (run.size() > 1) {
            Result3Info one;
            std::vector<RampSlab3> bounds;
            RampReport3 rep;
            const bool arcs = std::any_of(run.begin(), run.end(), [](const RunMove& q) { return q.e > 0.0; });
            const double tol = arcs ? verticalTolerance(tool, ramp.width, ramp.step) : chainTolerance(tool, ramp.width, ramp.step);
            if (chained ? chainBounds(run, tool, tol, one3.eps, window, limits, one, bounds, rep)
                        : runBounds(run, tool, one3.eps, window, limits, one, bounds, rep)) {
                if (!add(i, true, one, bounds, rep))
                    return finish(info, false, total);
                i = end;
                continue;
            }
            // A run that fails is bounded move by move: the failure, if any, names its move.
        }
        for (; i < end; ++i) {
            Result3Info one;
            std::vector<RampSlab3> bounds;
            RampReport3 rep;
            const bool ok = computeBounds(path.segments()[i], tool, ramp, one3, limits, window, one, bounds, rep);
            if (!add(i, ok, one, bounds, rep))
                return finish(info, false, total);
        }
    }
    LayeredSolid innerU, outerU;
    const bool united = inners.finish(info, innerU) && outers.finish(info, outerU);
    if (united && detail3::t_pathBounds) {
        detail3::t_pathBounds->inner = innerU;
        detail3::t_pathBounds->outer = outerU;
    }
    const bool ok = united &&
                    applyRemoval(stock, innerU, outerU, one3, limits, info, total);
    if (ok && outerBounds && outerBounds != &stock)
        *outerBounds = std::move(outerU);
    return finish(info, ok, total);
}

} // namespace experimental
} // namespace camclip
