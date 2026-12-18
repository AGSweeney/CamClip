// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Paths of segments in a frame, planar paths lifted and recovered, tessellation
// (camclip/path3.h; docs/geometry3d.md section 2.3, V9, V13, V14).

#include <cmath>
#include <utility>
#include <vector>

#include "core/fpenv.h"
#include "geometry3/access3.h"
#include "geometry3/nested3.h"
#include "path3/seg3.h"

namespace camclip {

using detail3::Geom;
using detail3::kU;
using detail3::refused3;
using detail3::UVW;

namespace {

template <class T>
Result3<T> invalid(Reason3 why, std::int64_t segment = -1)
{
    Result3<T> r = refused3<T>(Status3::InvalidInput, why);
    r.segment = segment;
    return r;
}

template <class T>
Result3<T> okWith(T value, const Tolerance3& tol)
{
    Result3<T> r;
    r.status = Status3::Ok;
    r.tolerance = tol;
    r.value = std::move(value);
    return r;
}

// The box of work of a path (every segment's local box and its world box) and its tolerances.
// False with the refusal in info.
bool pathTolerance(const Frame3& frame, const std::vector<Segment3>& segs, const Options3& opt, Result3Info& info,
                   std::vector<Geom>* geoms = nullptr, Box3* boxOut = nullptr)
{
    Box3 box;
    for (std::size_t i = 0; i < segs.size(); ++i) {
        Geom g;
        Reason3 why;
        if (!detail3::makeGeom(segs[i], g, why)) {
            info.status = Status3::InvalidInput;
            info.reason = why;
            info.segment = static_cast<std::int64_t>(i);
            return false;
        }
        Box3 lb, wb;
        if (!detail3::segmentBox(g, Frame3(), lb) || !detail3::segmentBox(g, frame, wb)) {
            info.status = Status3::InvalidInput;
            info.reason = Reason3::OutsideDomain;
            info.segment = static_cast<std::int64_t>(i);
            return false;
        }
        box = detail3::unite(box, detail3::unite(lb, wb));
        if (geoms)
            geoms->push_back(g);
    }
    if (segs.empty()) {
        info.tolerance = Tolerance3();
        info.tolerance.length = opt.eps;
        if (boxOut)
            *boxOut = Box3();
        return true;
    }
    const Result3<Tolerance3> tol = tolerances3(box, opt);
    if (!tol.hasValue()) {
        info.status = tol.status;
        info.reason = tol.reason;
        return false;
    }
    info.tolerance = *tol.value;
    if (boxOut)
        *boxOut = box;
    return true;
}

double maxAbs(Point3 p) { return std::fmax(std::fabs(p.x), std::fmax(std::fabs(p.y), std::fabs(p.z))); }

} // namespace

Result3<Path3> makePath3(const Frame3& frame, const std::vector<Segment3>& segments, bool closed,
                         const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    if (limits.segments > 0 && static_cast<std::int64_t>(segments.size()) > limits.segments)
        return refused3<Path3>(Status3::ResourceLimit, Reason3::None);
    for (std::size_t i = 0; i < segments.size(); ++i) {
        if (limits.turns > 0 && segments[i].turns() > limits.turns) {
            Result3<Path3> r = refused3<Path3>(Status3::ResourceLimit, Reason3::TooManyTurns);
            r.segment = static_cast<std::int64_t>(i);
            return r;
        }
    }
    Result3Info info;
    if (!pathTolerance(frame, segments, Options3(), info)) {
        Result3<Path3> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    for (std::size_t i = 0; i + 1 < segments.size(); ++i) {
        if (!(segments[i].end() == segments[i + 1].start()))
            return invalid<Path3>(Reason3::Discontinuous, static_cast<std::int64_t>(i + 1));
    }
    if (closed && !segments.empty() && !(segments.back().end() == segments.front().start()))
        return invalid<Path3>(Reason3::Discontinuous, 0);
    return okWith(Path3Access::make(frame, segments, closed), info.tolerance);
}

Result3<double> length(const Path3& path)
{
    const detail::ExtendedPrecision precision;
    Result3Info info;
    std::vector<Geom> geoms;
    if (!pathTolerance(path.frame(), path.segments(), Options3(), info, &geoms)) {
        Result3<double> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    double sum = 0.0;
    for (const Geom& g : geoms)
        sum += detail3::segmentLength(g);
    return okWith(sum, info.tolerance);
}

Result3<Box3> bounds3(const Path3& path)
{
    const detail::ExtendedPrecision precision;
    Result3Info info;
    std::vector<Geom> geoms;
    if (!pathTolerance(path.frame(), path.segments(), Options3(), info, &geoms)) {
        Result3<Box3> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    Box3 box;
    for (const Geom& g : geoms) {
        Box3 b;
        detail3::segmentBox(g, path.frame(), b);
        box = detail3::unite(box, b);
    }
    return okWith(box, info.tolerance);
}

Result3<Point3> pointAt(const Path3& path, std::size_t segment, double t)
{
    if (segment >= path.size())
        return invalid<Point3>(Reason3::BadParameter);
    Result3<Point3> r = pointAt(path.segments()[segment], t, path.frame());
    if (!r.hasValue())
        r.segment = static_cast<std::int64_t>(segment);
    return r;
}

Result3<Path3> transformed(const Path3& path, const RigidTransform3& t)
{
    const detail::ExtendedPrecision precision;
    const Result3<RigidTransform3> c = compose(t, path.frame().toWorld());
    if (!c.hasValue())
        return refused3<Path3>(c.status, c.reason);
    const RigidTransform3& m = *c.value;
    const Vector3 x{m.rotation(0, 0), m.rotation(1, 0), m.rotation(2, 0)};
    const Vector3 y{m.rotation(0, 1), m.rotation(1, 1), m.rotation(2, 1)};
    const Vector3 z{m.rotation(0, 2), m.rotation(1, 2), m.rotation(2, 2)};
    const Vector3 o = m.translation();
    const Frame3 f = Frame3Access::make(Point3{o.x, o.y, o.z}, x, y, z);
    Result3Info info;
    if (!pathTolerance(f, path.segments(), Options3(), info)) {
        Result3<Path3> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    return okWith(Path3Access::make(f, path.segments(), path.closed()), info.tolerance);
}

Result3<Path3> reversed(const Path3& path)
{
    const detail::ExtendedPrecision precision;
    std::vector<Segment3> segs;
    segs.reserve(path.size());
    for (std::size_t i = path.size(); i-- > 0;)
        segs.push_back(reversed(path.segments()[i]));
    Result3Info info;
    if (!pathTolerance(path.frame(), segs, Options3(), info)) {
        Result3<Path3> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    return okWith(Path3Access::make(path.frame(), std::move(segs), path.closed()), info.tolerance);
}

Result3<std::vector<Contact3>> intersect(const Path3& path, const Plane3& localPlane, const Options3& opt,
                                         const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    using V = std::vector<Contact3>;
    Result3Info info;
    if (!pathTolerance(path.frame(), path.segments(), opt, info)) {
        Result3<V> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    // One length tolerance for every segment: the path's (below 2^-250 each segment's automatic
    // one, at most the path's: nestedEps).
    Options3 o = opt;
    o.eps = detail3::nestedEps(info.tolerance.length);
    V out;
    for (std::size_t i = 0; i < path.size(); ++i) {
        // Each segment under the whole cap (its own work and allocation checked before), then
        // the count so far against the cap before its contacts are kept.
        Result3<V> r = intersect(path.segments()[i], localPlane, path.frame(), o, limits);
        if (!r.hasValue()) {
            r.segment = static_cast<std::int64_t>(i);
            return r;
        }
        if (limits.contacts > 0 &&
            static_cast<std::int64_t>(out.size() + r.value->size()) > limits.contacts) {
            Result3<V> bad = refused3<V>(Status3::ResourceLimit, Reason3::None);
            bad.segment = static_cast<std::int64_t>(i);
            return bad;
        }
        for (Contact3 c : *r.value) {
            c.segment = static_cast<std::int64_t>(i);
            out.push_back(c);
        }
    }
    return okWith(std::move(out), info.tolerance);
}

// ---- Planar paths.

Result3<Path3> liftPath(const Path& planar, const Frame3& frame, double level)
{
    const detail::ExtendedPrecision precision;
    if (!std::isfinite(level))
        return invalid<Path3>(Reason3::NonFinite);
    if (!(std::fabs(level) <= kDomainLimit) || !inDomain(planar))
        return invalid<Path3>(Reason3::OutsideDomain);
    const std::size_t n = planar.segmentCount();
    const auto notRepresentable = [](std::size_t i) {
        Result3<Path3> r = refused3<Path3>(Status3::Unsupported, Reason3::NotRepresentable);
        r.segment = static_cast<std::int64_t>(i);
        return r;
    };
    std::vector<Segment3> segs;
    segs.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Point a = planar.start(i), b = planar.end(i);
        const double bulge = planar.v[i].bulge;
        const Point3 S{a.x, a.y, level}, E{b.x, b.y, level};
        Result3<Segment3> s;
        if (bulge == 0.0) {
            s = line3(S, E, planar.tag(i));
        } else {
            // The centre of the planar arc: the chord's midpoint moved along its left normal
            // by (1 - b^2) / (4 b) times the chord.
            const double wx = b.x - a.x, wy = b.y - a.y;
            const double lambda = ((1.0 - bulge) * (1.0 + bulge)) / (4.0 * bulge);
            const double cx = 0.5 * (a.x + b.x) - lambda * wy, cy = 0.5 * (a.y + b.y) + lambda * wx;
            if (!(std::fabs(cx) <= kDomainLimit && std::fabs(cy) <= kDomainLimit))
                return notRepresentable(i);
            // A rounded centre on an end of a very short chord: the arc cannot be represented
            // about it (the planar arc itself is valid).
            if ((cx == a.x && cy == a.y) || (cx == b.x && cy == b.y))
                return notRepresentable(i);
            s = arc3(S, E, Point3{cx, cy, level}, bulge < 0.0, 0, Axis3::Z, planar.tag(i));
        }
        if (!s.hasValue()) {
            Result3<Path3> r = refused3<Path3>(s.status, s.reason);
            r.segment = static_cast<std::int64_t>(i);
            return r;
        }
        Segment3 seg = *s.value;
        Segment3Access::setBulge(seg, true, bulge);
        segs.push_back(seg);
    }
    return makePath3(frame, segs, planar.closed);
}

Result3<Path> planarPath(const Path3& path, const Frame3& frame, double level, const Options3& opt)
{
    const detail::ExtendedPrecision precision;
    if (!std::isfinite(level))
        return invalid<Path>(Reason3::NonFinite);
    if (!(std::fabs(level) <= kDomainLimit))
        return invalid<Path>(Reason3::OutsideDomain);
    Result3Info info;
    std::vector<Geom> geoms;
    if (!pathTolerance(path.frame(), path.segments(), opt, info, &geoms)) {
        Result3<Path> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    const bool same = path.frame() == frame;
    const double eps = info.tolerance.length, epsA = info.tolerance.angle;
    const Frame3& pf = path.frame();
    // A local point of the path in the target frame.
    auto carry = [&](Point3 local, Point3& out) -> bool {
        if (same) {
            out = local;
            return true;
        }
        const Result3<Point3> p = project(frame, detail3::liftPoint(pf, local));
        if (!p.hasValue())
            return false;
        out = *p.value;
        return true;
    };
    Path out;
    out.closed = path.closed();
    for (std::size_t i = 0; i < geoms.size(); ++i) {
        const Segment3& s = path.segments()[i];
        const Geom& g = geoms[i];
        const auto bad = [&](Status3 st, Reason3 why) {
            Result3<Path> r = refused3<Path>(st, why);
            r.segment = static_cast<std::int64_t>(i);
            return r;
        };
        Point3 S, E;
        if (!carry(s.start(), S) || !carry(s.end(), E))
            return bad(Status3::InvalidInput, Reason3::OutsideDomain);
        if (!(std::fabs(S.z - level) <= eps && std::fabs(E.z - level) <= eps))
            return bad(Status3::Unsupported, Reason3::NotCoplanar);
        // The stored planar bulge is returned only for a segment at the level exactly.
        const bool atLevel = same && S.z == level && E.z == level;
        int dir = 0;
        if (!g.line) {
            if (same) {
                if (g.axis != Axis3::Z)
                    return bad(Status3::Unsupported, Reason3::NotCoplanar);
                dir = g.dir;
            } else {
                const Vector3 n = detail3::liftVector(pf, detail3::vecFromUVW(UVW{0.0, 0.0, 1.0}, g.axis));
                const Vector3 z = frame.zAxis();
                if (!(norm(cross(n, z)) <= epsA))
                    return bad(Status3::Unsupported, Reason3::NotCoplanar);
                dir = dot(n, z) > 0.0 ? g.dir : -g.dir;
            }
        }
        Vertex v;
        v.p = Point{S.x, S.y};
        v.tag = s.tag();
        if (g.line) {
            v.bulge = 0.0;
            out.v.push_back(v);
        } else if (atLevel && s.hasPlanarBulge()) {
            v.bulge = s.planarBulge();
            out.v.push_back(v);
        } else if (g.k == 0) {
            v.bulge = dir * std::tan(0.25 * g.Theta);
            out.v.push_back(v);
        } else if (g.k == 1 && g.qE == 0) {
            // A whole turn: two half arcs through the point half way round.
            Point3 A;
            const Point3 mid = detail3::fromUVW(detail3::evalLocal(g, 0.5), g.axis);
            if (!carry(mid, A))
                return bad(Status3::InvalidInput, Reason3::OutsideDomain);
            v.bulge = dir;
            out.v.push_back(v);
            Vertex w = v;
            w.p = Point{A.x, A.y};
            out.v.push_back(w);
        } else {
            return bad(Status3::Unsupported, Reason3::NotRepresentable);
        }
        if (!path.closed() && i + 1 == geoms.size()) {
            Vertex last;
            last.p = Point{E.x, E.y};
            out.v.push_back(last);
        }
    }
    if (!inDomain(out))
        return invalid<Path>(Reason3::PlanarDomain);
    return okWith(std::move(out), info.tolerance);
}

// ---- Tessellation.

namespace {

// The largest evaluation bound (V6) over the segment, from its boxes.
double evaluationBound(const Geom& g, const Frame3& f, const Box3& local, const Box3& world)
{
    const double Xl = std::fmax(maxAbs(Point3{local.xmin, local.ymin, local.zmin}),
                                maxAbs(Point3{local.xmax, local.ymax, local.zmax}));
    UVW far{Xl, Xl, Xl};
    const double eloc = detail3::evalBoundLocal(g, far);
    if (f == Frame3())
        return (1.0 + 0x1p-40) * eloc;
    const double Xw = std::fmax(maxAbs(Point3{world.xmin, world.ymin, world.zmin}),
                                maxAbs(Point3{world.xmax, world.ymax, world.zmax}));
    const Point3 lp{Xl, Xl, Xl}, wp{Xw, Xw, Xw};
    return (1.0 + 0x1p-40) * eloc + detail3::liftBound(f, lp, wp);
}

bool tessellateGeom(const Geom& g, const Frame3& f, double deviation, double eps, const Limits3& limits,
                    std::vector<Point3>& out, Status3& st, Reason3& why)
{
    Box3 lb, wb;
    detail3::segmentBox(g, Frame3(), lb);
    detail3::segmentBox(g, f, wb);
    const double E = evaluationBound(g, f, lb, wb);
    if (!(deviation >= eps && deviation <= kDomainLimit && deviation > 2.0 * E)) {
        st = Status3::InvalidInput;
        why = Reason3::BadParameter;
        return false;
    }
    double b = 0.0;
    if (g.line) {  // one chord, within any segment limit
        out.push_back(detail3::evalWorld(g, f, 0.0, b));
        out.push_back(detail3::evalWorld(g, f, 1.0, b));
        return true;
    }
    // Chords of turning angle at most D: the interpolation error r D^2 / 8 (the axial part is
    // linear in t) plus E at each vertex.
    const double D = std::fmin(detail3::kPi / 2.0, std::sqrt(8.0 * (deviation - E) / g.R)) * (1.0 - 0x1p-40);
    const double n = std::ceil(g.Theta / D);
    if (!(n <= 0x1p30) || (limits.segments > 0 && n > static_cast<double>(limits.segments))) {
        st = Status3::ResourceLimit;
        why = Reason3::None;
        return false;
    }
    const long count = static_cast<long>(n);
    out.reserve(out.size() + static_cast<std::size_t>(count) + 1);
    for (long i = 0; i <= count; ++i) {
        const double t = i == count ? 1.0 : static_cast<double>(i) / n;
        out.push_back(detail3::evalWorld(g, f, t, b));
    }
    return true;
}

} // namespace

Result3<std::vector<Point3>> tessellate(const Segment3& s, double deviation, const Frame3& frame,
                                        const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    using V = std::vector<Point3>;
    Geom g;
    Reason3 why;
    if (!detail3::makeGeom(s, g, why))
        return invalid<V>(why);
    Result3Info info;
    if (!detail3::segmentTolerance(g, frame, Options3(), info)) {
        Result3<V> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    V out;
    Status3 st = Status3::Ok;
    if (!tessellateGeom(g, frame, deviation, info.tolerance.length, limits, out, st, why))
        return refused3<V>(st, why);
    return okWith(std::move(out), info.tolerance);
}

Result3<std::vector<Point3>> tessellate(const Path3& path, double deviation, const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    using V = std::vector<Point3>;
    Result3Info info;
    std::vector<Geom> geoms;
    if (!pathTolerance(path.frame(), path.segments(), Options3(), info, &geoms)) {
        Result3<V> r;
        static_cast<Result3Info&>(r) = info;
        return r;
    }
    // The chords: consecutive points of out, and for a closed path the one from the last point
    // back to the first. Each segment is tessellated under the chords left (at least 1), so its
    // allocation is checked before; the count with the chord at a joint whose ends differ is
    // checked after.
    const auto overCap = [&](std::size_t chords) {
        return limits.segments > 0 && static_cast<std::int64_t>(chords) > limits.segments;
    };
    const auto refusedAt = [](Status3 st, Reason3 why, std::size_t i) {
        Result3<V> r = refused3<V>(st, why);
        r.segment = static_cast<std::int64_t>(i);
        return r;
    };
    V out;
    for (std::size_t i = 0; i < geoms.size(); ++i) {
        const std::size_t chords = out.empty() ? 0 : out.size() - 1;
        if (overCap(chords + 1))
            return refusedAt(Status3::ResourceLimit, Reason3::None, i);
        V part;
        Status3 st = Status3::Ok;
        Reason3 why;
        Limits3 l = limits;
        if (limits.segments > 0)
            l.segments = limits.segments - static_cast<std::int64_t>(chords);
        if (!tessellateGeom(geoms[i], path.frame(), deviation, info.tolerance.length, l, part, st, why))
            return refusedAt(st, why, i);
        std::size_t from = 0;
        if (!out.empty() && out.back() == part.front())
            from = 1;
        out.insert(out.end(), part.begin() + static_cast<std::ptrdiff_t>(from), part.end());
        if (overCap(out.size() - 1))
            return refusedAt(Status3::ResourceLimit, Reason3::None, i);
    }
    if (path.closed() && out.size() > 1) {
        if (out.back() == out.front())
            out.pop_back();
        else if (overCap(out.size()))
            return refusedAt(Status3::ResourceLimit, Reason3::None, geoms.size() - 1);
    }
    return okWith(std::move(out), info.tolerance);
}

} // namespace camclip
