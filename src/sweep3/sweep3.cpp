// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Constant-depth cutter sweeps and stock updates (camclip/sweep3.h; docs/geometry3d.md section
// 2.5, V20 to V23).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <new>
#include <utility>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/sweep.h"
#include "camclip/sweep3.h"
#include "core/fpenv.h"
#include "geometry3/nested3.h"
#include "layered/solid3.h"
#include "sweep3/cut3.h"

namespace camclip {

namespace detail3 {

namespace {
// Scalars only: thread-local objects have no destructor in this library (t_threads T1).
thread_local std::int64_t t_sweepFaultMove = -1;
thread_local int t_sweepFaultStatus = 0;
thread_local bool t_sweepFaultBadAlloc = false;

Point xy(Point3 p) { return Point{p.x, p.y}; }
bool sameXY(Point a, Point b) { return a.x == b.x && a.y == b.y; }
} // namespace

void setSweepFaultForTest(const SweepFaultForTest& fault)
{
    t_sweepFaultMove = fault.move;
    t_sweepFaultStatus = static_cast<int>(fault.status);
    t_sweepFaultBadAlloc = fault.badAlloc;
}

SweepFaultForTest sweepFaultForTest()
{
    SweepFaultForTest f;
    f.move = t_sweepFaultMove;
    f.status = static_cast<Status>(t_sweepFaultStatus);
    f.badAlloc = t_sweepFaultBadAlloc;
    return f;
}

bool centreline(const Segment3& move, Path& out)
{
    out = Path();
    if (move.kind() == SegmentKind3::Line) {
        const Point a = xy(move.start()), b = xy(move.end());
        out.moveTo(a);
        if (!sameXY(a, b))
            out.lineTo(b);
        return true;
    }
    const Result3<Point3> p0 = pointAt(move, 0.0);
    if (!p0.hasValue())
        return false;
    const Point s = xy(*p0.value);
    out.moveTo(s);
    const Point3 c3 = move.centre();
    const Point c{c3.x, c3.y};
    if (move.turns() >= 1) {
        // One full turn covers every point the turns cover: the circle through the start about
        // the centre, as two half arcs (Path::arcTo with the end at the start).
        out.arcTo(s, c, move.direction() < 0);
        return true;
    }
    const Result3<HelixForm3> form = helixForm(move);
    if (!form.hasValue())
        return false;
    const double theta = form.value->sweep;
    const double quarter = 1.57079632679489661923;
    int n = static_cast<int>(std::ceil(std::fabs(theta) / quarter));
    n = std::min(std::max(n, 1), 4);
    const double bulge = std::tan(theta / (4.0 * static_cast<double>(n)));
    std::vector<Point> pts;
    pts.reserve(static_cast<std::size_t>(n) + 1);
    pts.push_back(s);
    bool collapsed = false;
    for (int j = 1; j <= n; ++j) {
        const double t = j == n ? 1.0 : static_cast<double>(j) / static_cast<double>(n);
        const Result3<Point3> pj = pointAt(move, t);
        if (!pj.hasValue())
            return false;
        const Point q = xy(*pj.value);
        collapsed = collapsed || sameXY(q, pts.back());
        pts.push_back(q);
    }
    if (collapsed) {
        // The arc is within rounding of its chord: two of its points coincide.
        if (!sameXY(pts.back(), s))
            out.lineTo(pts.back());
        return true;
    }
    for (int j = 1; j <= n; ++j)
        out.bulgeTo(pts[static_cast<std::size_t>(j)], bulge);
    return true;
}

} // namespace detail3

namespace {

using detail3::absorb;
using detail3::refusePlanar;

template <class T>
Result3<T> refused(Status3 st, Reason3 why, std::int64_t index = -1)
{
    Result3<T> r;
    r.status = st;
    r.reason = why;
    r.segment = index;
    r.operation = index;
    return r;
}

template <class T, class U>
Result3<T> carry(const Result3<U>& from)
{
    Result3<T> r;
    static_cast<Result3Info&>(r) = static_cast<const Result3Info&>(from);
    return r;
}

bool usable(const Region& r) { return r.status() == Status::Ok || r.status() == Status::Repaired; }

bool numberOk(double v, Reason3& why)
{
    if (!std::isfinite(v)) {
        why = Reason3::NonFinite;
        return false;
    }
    if (!(v > 0.0)) {
        why = Reason3::BadParameter;
        return false;
    }
    if (v > kDomainLimit) {
        why = Reason3::OutsideDomain;
        return false;
    }
    return true;
}

bool levelOk(double z, Reason3& why)
{
    if (!std::isfinite(z)) {
        why = Reason3::NonFinite;
        return false;
    }
    if (std::fabs(z) > kDomainLimit) {
        why = Reason3::OutsideDomain;
        return false;
    }
    return true;
}

// The cutter: its numbers (InvalidInput), then its profile and axis (Unsupported).
bool checkCutter(const Cutter3& c, Result3Info& info)
{
    Reason3 why = Reason3::None;
    const Vector3 a = c.axis;
    if (!numberOk(c.radius, why) || !numberOk(c.length, why)) {
        info.status = Status3::InvalidInput;
        info.reason = why;
        return false;
    }
    if (!std::isfinite(a.x) || !std::isfinite(a.y) || !std::isfinite(a.z)) {
        info.status = Status3::InvalidInput;
        info.reason = Reason3::NonFinite;
        return false;
    }
    if (a.x == 0.0 && a.y == 0.0 && a.z == 0.0) {
        info.status = Status3::InvalidInput;
        info.reason = Reason3::ZeroVector;
        return false;
    }
    if (c.profile != CutterProfile3::FlatEnd) {
        info.status = Status3::Unsupported;
        info.reason = Reason3::UnsupportedProfile;
        return false;
    }
    if (!(a.x == 0.0 && a.y == 0.0 && a.z > 0.0)) {
        info.status = Status3::Unsupported;
        info.reason = Reason3::TiltedAxis;
        return false;
    }
    return true;
}

// The smallest double not below the exact a + b (TwoSum: the rounding error of the sum is
// exact; a positive error means the rounded sum is below the exact one).
double sumUp(double a, double b)
{
    const double s = a + b;
    const double bb = s - a;
    const double err = (a - (s - bb)) + (b - bb);
    return err > 0.0 ? std::nextafter(s, HUGE_VAL) : s;
}

// One supported cutting move.
struct Plan {
    std::int64_t index = -1;
    const Segment3* seg = nullptr;
    bool stationary = false;   // a plunge, or a cutter standing still: the disc at centre
    Point centre;
    double low = 0.0, high = 0.0;
    Box box;                   // the XY box of the move grown by the radius
};

void growBox(Box& box, const Box& b)
{
    if (b.empty())
        return;
    if (box.empty()) {
        box = b;
        return;
    }
    box.xmin = std::min(box.xmin, b.xmin);
    box.ymin = std::min(box.ymin, b.ymin);
    box.xmax = std::max(box.xmax, b.xmax);
    box.ymax = std::max(box.ymax, b.ymax);
}

void growBox(Box& box, const Region& r)
{
    if (!r.empty())
        growBox(box, r.bounds());
}

// The box of a point or of the planar part of b3, grown by r; false outside the domain.
bool grownBox(double xmin, double ymin, double xmax, double ymax, double r, Box& out)
{
    out.xmin = xmin - r;
    out.ymin = ymin - r;
    out.xmax = xmax + r;
    out.ymax = ymax + r;
    return std::fabs(out.xmin) <= kDomainLimit && std::fabs(out.ymin) <= kDomainLimit &&
           std::fabs(out.xmax) <= kDomainLimit && std::fabs(out.ymax) <= kDomainLimit;
}

// The top of a cut whose tip reaches zmax: false (OutsideDomain) beyond the domain.
bool topOf(double zmax, double length, double& top)
{
    top = sumUp(zmax, length);
    return top <= kDomainLimit;
}

// Classifies one cutting move (V20): its levels, whether it stands still in XY, its grown box.
bool planMove(const Segment3& s, std::int64_t index, const Cutter3& cutter, Plan& plan, Result3Info& info)
{
    plan = Plan();
    plan.index = index;
    plan.seg = &s;
    const Point3 a = s.start(), b = s.end();
    double zmax = a.z;
    bool supported = false;
    switch (s.kind()) {
    case SegmentKind3::Line:
        if (a.z == b.z) {
            supported = true;
            plan.low = a.z;
        } else if (a.x == b.x && a.y == b.y) {
            supported = true;
            plan.stationary = true;
            plan.low = std::min(a.z, b.z);
            zmax = std::max(a.z, b.z);
        }
        break;
    case SegmentKind3::Arc:
        supported = s.axis() == Axis3::Z;   // an arc keeps start.z == end.z along its axis
        plan.low = a.z;
        break;
    case SegmentKind3::Helix:
        break;
    }
    if (!supported) {
        info.status = Status3::Unsupported;
        info.reason = Reason3::NotConstantLevel;
        info.segment = index;
        info.operation = index;
        return false;
    }
    if (!topOf(zmax, cutter.length, plan.high)) {
        info.status = Status3::InvalidInput;
        info.reason = Reason3::OutsideDomain;
        info.segment = index;
        info.operation = index;
        return false;
    }
    bool inside = true;
    if (plan.stationary) {
        plan.centre = Point{a.x, a.y};
        inside = grownBox(a.x, a.y, a.x, a.y, cutter.radius, plan.box);
    } else {
        const Result3<Box3> b3 = bounds3(s);
        if (!b3.hasValue()) {
            info.status = b3.status;
            info.reason = b3.reason;
            info.segment = index;
            info.operation = index;
            return false;
        }
        inside = grownBox(b3.value->xmin, b3.value->ymin, b3.value->xmax, b3.value->ymax, cutter.radius, plan.box);
    }
    if (!inside) {
        info.status = Status3::InvalidInput;
        info.reason = Reason3::OutsideDomain;
        info.segment = index;
        info.operation = index;
        return false;
    }
    return true;
}

// The tolerances of the XY box of work (section 4.1): false, with the refusal in info.
bool operationTolerance(const Box& box, const Options3& opt, Result3Info& info)
{
    Box3 b3;
    if (!box.empty()) {
        b3.xmin = box.xmin;
        b3.ymin = box.ymin;
        b3.zmin = 0.0;
        b3.xmax = box.xmax;
        b3.ymax = box.ymax;
        b3.zmax = 0.0;
    }
    const Result3<Tolerance3> t = tolerances3(b3, opt);
    if (!t.hasValue()) {
        info.status = t.status;
        info.reason = t.reason;
        return false;
    }
    info.tolerance = *t.value;
    return true;
}

// Marks a failure of move index in res (the first failure is kept).
template <class T>
void failMove(Result3<T>& res, std::int64_t index)
{
    res.value.reset();
    if (res.segment < 0)
        res.segment = index;
    if (res.operation < 0)
        res.operation = index;
}

// The planar options of a call whose length tolerance is eps (section 4.1, nestedEps).
Options planarOptions(double eps)
{
    Options o;
    o.eps = detail3::nestedEps(eps);
    return o;
}

// The reported length tolerance is the largest one the call's operations used: a planar
// operation raises a caller eps to the floor of its own box, and takes its automatic eps when
// given 0 (nestedEps); a footprint can reach past the grown box of its move.
void noteEps(Result3Info& res, const Report& rep)
{
    res.tolerance.length = std::max(res.tolerance.length, rep.eps);
}

// The disc of the cutter about centre (two half arcs), through the planar domain check and
// makeRegion, its report kept with operation; nullopt-like failure through res.
template <class T>
bool discAt(Point centre, double radius, const Options& o, std::int64_t operation, Result3<T>& res, Region& out)
{
    const Path disc = circle(centre, radius);
    if (!inDomain(disc)) {
        refusePlanar(res, -1, operation);
        return false;
    }
    Report rep;
    out = makeRegion(disc, FillRule::NonZero, o, &rep);
    noteEps(res, rep);
    return absorb(res, rep, -1, operation);
}

// The footprint of one planned move into out (V21): the disc for a stationary cutter, the planar
// sweep of the disc at the origin along the centreline otherwise. disc0 is the disc about the
// origin (made once per call). The fault hook of the tests applies to the call that makes the
// footprint.
template <class T>
bool footprint(const Plan& plan, double radius, const Region& disc0, const Options& o, Result3<T>& res, Region& out)
{
    const detail3::SweepFaultForTest fault = detail3::sweepFaultForTest();
    const bool faulty = fault.move == plan.index;
    Path line;
    Point at = plan.centre;
    bool standing = plan.stationary;
    if (!standing) {
        if (!detail3::centreline(*plan.seg, line)) {
            res.status = Status3::NumericFailure;
            res.reason = Reason3::BadParameter;
            failMove(res, plan.index);
            return false;
        }
        if (line.v.size() == 1) {
            standing = true;
            at = line.v.front().p;
        }
    }
    Report rep;
    if (standing) {
        const Path disc = circle(at, radius);
        if (!inDomain(disc)) {
            refusePlanar(res, -1, plan.index);
            failMove(res, plan.index);
            return false;
        }
        if (faulty && fault.badAlloc)
            throw std::bad_alloc();
        out = makeRegion(disc, FillRule::NonZero, o, &rep);
    } else {
        if (!inDomain(line)) {
            refusePlanar(res, -1, plan.index);
            failMove(res, plan.index);
            return false;
        }
        if (faulty && fault.badAlloc)
            throw std::bad_alloc();
        out = sweep(disc0, line, o, &rep);
    }
    if (faulty)
        rep.status = fault.status;
    noteEps(res, rep);
    if (!absorb(res, rep, -1, plan.index)) {
        failMove(res, plan.index);
        return false;
    }
    if (!usable(out)) {
        res.status = Status3::NumericFailure;
        res.reason = Reason3::NestedInvalidInput;
        failMove(res, plan.index);
        return false;
    }
    return true;
}

// Takes the reports of a subtraction of move index into res (operation: the move), and its
// failure; the larger length tolerance is reported.
template <class T>
bool takeBoolean(Result3<T>& res, const Result3Info& sub, std::int64_t index)
{
    for (const NestedReport& n : sub.nested)
        (void)detail3::absorbReport(res, n.report, n.slab, index);
    res.tolerance.length = std::max(res.tolerance.length, sub.tolerance.length);
    if (sub.status != Status3::Ok && sub.status != Status3::Repaired) {
        if (res.status == Status3::Ok || res.status == Status3::Repaired) {
            res.status = sub.status;
            res.reason = sub.reason;
            res.slab = sub.slab;
        }
        failMove(res, index);
        return false;
    }
    if (res.status == Status3::NumericFailure || res.status == Status3::InvalidInput) {
        failMove(res, index);   // a nested failure absorbed above (not expected after success)
        return false;
    }
    if (sub.status == Status3::Repaired && res.status == Status3::Ok)
        res.status = Status3::Repaired;
    return true;
}

// A successful result of a cutter whose radius is at most twice the reported length tolerance
// says so (reason CutterBelowTolerance): a disc of radius r <= 2 eps has |area| <= eps times its
// length, the planar sliver rule, so its footprint may be empty or coarsened. Exact: 2 eps is a
// power of two.
template <class T>
void flagSmallCutter(Result3<T>& res, double radius)
{
    if (res.hasValue() && res.reason == Reason3::None && radius <= 2.0 * res.tolerance.length)
        res.reason = Reason3::CutterBelowTolerance;
}

// The removal of one planned move, with the tolerance of box (or opt.eps).
Result3<Removal3> removalOf(const Plan& plan, const Cutter3& cutter, const Options3& opt)
{
    Result3<Removal3> res;
    res.status = Status3::Ok;
    if (!operationTolerance(plan.box, opt, res))
        return res;
    const Options o = planarOptions(res.tolerance.length);
    Region disc0;
    if (!plan.stationary && !discAt(Point{0.0, 0.0}, cutter.radius, o, -1, res, disc0))
        return res;
    Region f;
    if (!footprint(plan, cutter.radius, disc0, o, res, f))
        return res;
    Removal3 r;
    r.footprint = std::move(f);
    r.low = plan.low;
    r.high = plan.high;
    res.value = std::move(r);
    flagSmallCutter(res, cutter.radius);
    return res;
}

} // namespace

// ---- The tool-free primitive.

Result3<std::size_t> removePrism(LayeredSolid& stock, const Region& footprint, double low, double high,
                                 const Options3& opt, const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = Reason3::None;
    if (!levelOk(low, why) || !levelOk(high, why))
        return refused<std::size_t>(Status3::InvalidInput, why);
    if (!(low < high))
        return refused<std::size_t>(Status3::InvalidInput, Reason3::BadParameter);
    if (!usable(footprint))
        return refused<std::size_t>(Status3::InvalidInput, Reason3::UnusableRegion);
    if (!footprint.empty() && !inDomain(footprint))
        return refused<std::size_t>(Status3::InvalidInput, Reason3::OutsideDomain);
    std::vector<Slab3> one;
    if (!footprint.empty()) {
        Slab3 s;
        s.zLow = low;
        s.zHigh = high;
        s.region = footprint;
        one.push_back(std::move(s));
    }
    const LayeredSolid prism = LayeredSolidAccess::make(stock.frame(), std::move(one));
    return applyBoolean(stock, BoolOp::Difference, prism, opt, limits);
}

// ---- The cutter layer.

Result3<Removal3> removal(const Segment3& move, const Cutter3& cutter, const Options3& opt)
{
    const detail::ExtendedPrecision precision;
    Result3<Removal3> res;
    if (!checkCutter(cutter, res))
        return res;
    // A segment carries no domain check of its own: validated as a path of one segment.
    const Result3<Path3> path = makePath3(Frame3(), std::vector<Segment3>{move});
    if (!path.hasValue()) {
        Result3<Removal3> r = carry<Removal3>(path);
        r.segment = 0;
        r.operation = 0;
        return r;
    }
    Plan plan;
    if (!planMove(path.value->segments().front(), 0, cutter, plan, res))
        return res;
    // plan refers to the path's copy of the segment, alive until return.
    return removalOf(plan, cutter, opt);
}

Result3<Removal3> removal(Point3 tip, const Cutter3& cutter, const Options3& opt)
{
    const detail::ExtendedPrecision precision;
    Result3<Removal3> res;
    if (!checkCutter(cutter, res))
        return res;
    Reason3 why = Reason3::None;
    if (!levelOk(tip.x, why) || !levelOk(tip.y, why) || !levelOk(tip.z, why))
        return refused<Removal3>(Status3::InvalidInput, why, 0);
    Plan plan;
    plan.index = 0;
    plan.stationary = true;
    plan.centre = Point{tip.x, tip.y};
    plan.low = tip.z;
    if (!topOf(tip.z, cutter.length, plan.high) ||
        !grownBox(tip.x, tip.y, tip.x, tip.y, cutter.radius, plan.box))
        return refused<Removal3>(Status3::InvalidInput, Reason3::OutsideDomain, 0);
    return removalOf(plan, cutter, opt);
}

Result3<std::size_t> cutStock(LayeredSolid& stock, const Path3& path, const std::vector<bool>& cutting,
                              const Cutter3& cutter, const Options3& opt, const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    Result3<std::size_t> res;
    if (!checkCutter(cutter, res))
        return res;
    if (path.frame() != stock.frame())
        return refused<std::size_t>(Status3::InvalidInput, Reason3::FrameMismatch);
    if (cutting.size() != path.size())
        return refused<std::size_t>(Status3::InvalidInput, Reason3::BadParameter);
    // Every cutting move is checked before any planar work.
    std::vector<Plan> plans;
    for (std::size_t i = 0; i < path.size(); ++i) {
        if (!cutting[i])
            continue;
        Plan plan;
        if (!planMove(path.segments()[i], static_cast<std::int64_t>(i), cutter, plan, res))
            return res;
        plans.push_back(plan);
    }
    // One tolerance for the call: the XY box of the stock and of every grown move.
    Box box;
    for (const Slab3& s : stock.slabs())
        growBox(box, s.region);
    for (const Plan& p : plans)
        growBox(box, p.box);
    res.status = Status3::Ok;
    if (!operationTolerance(box, opt, res))
        return res;
    if (plans.empty()) {
        res.value = stock.size();
        return res;
    }
    // One tolerance for the call, handed to every planar operation and subtraction (nestedEps).
    const Options o = planarOptions(res.tolerance.length);
    Options3 o3;
    o3.eps = detail3::nestedEps(res.tolerance.length);
    Region disc0;
    bool needDisc = false;
    for (const Plan& p : plans)
        needDisc = needDisc || !p.stationary;
    if (needDisc && !discAt(Point{0.0, 0.0}, cutter.radius, o, -1, res, disc0))
        return res;
    // The batch works on a copy and publishes it only after every move has passed.
    LayeredSolid work = stock;
    for (const Plan& p : plans) {
        Region f;
        if (!footprint(p, cutter.radius, disc0, o, res, f))
            return res;
        if (f.empty())
            continue;
        std::vector<Slab3> one(1);
        one.front().zLow = p.low;
        one.front().zHigh = p.high;
        one.front().region = std::move(f);
        const LayeredSolid prism = LayeredSolidAccess::make(stock.frame(), std::move(one));
        Result3<LayeredSolid> d = boolean(BoolOp::Difference, work, prism, o3, limits);
        if (!takeBoolean(res, d, p.index))
            return res;
        work = std::move(*d.value);
    }
    // Publication: the swap does not allocate, so nothing can fail after it.
    LayeredSolidAccess::slabs(stock).swap(LayeredSolidAccess::slabs(work));
    res.value = stock.size();
    flagSmallCutter(res, cutter.radius);
    return res;
}

} // namespace camclip
