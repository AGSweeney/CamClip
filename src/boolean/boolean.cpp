// CamClip v1. SPDX-License-Identifier: MIT
//
// makeRegion and the booleans.
// The loops go into the arrangement in channels (makeRegion and unite(list): channel 0;
// a two-operand boolean: the subject in channel 0, the clip in channel 1), each segment with
// dw = +-1 from its direction; the faces are selected by the fill rule of each channel and the
// operation, and the region is read by the extraction of arr/extract.cpp through the driver of
// arr/driver.cpp with its attempts.
//
// On regions, the fast path of fastpath.h keeps the top-level subtrees that nothing of another
// operand comes near out of the arrangement. The eps of an operation is that of everything in
// it, all operands whole, whether or not a subtree enters; so a call gives the same
// eps with and without the fast path.
//
// Safe results: a boolean on regions returns its first operand unchanged with
// Status::Fallback; unite(list) the union of the leading regions it could unite pairwise;
// makeRegion and a boolean on loose paths the empty region; intersectionArea the smaller of the
// two areas, and overlaps true.

#include <algorithm>
#include <cmath>
#include <vector>

#include "arr/topology.h"
#include "boolean/fastpath.h"
#include "boolean/localcut.h"
#include "boolean/windowcut.h"
#include "camclip/boolean.h"
#include "core/region_access.h"
#include "geom/arcmath.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

bool inside(FillRule rule, std::int32_t w)
{
    switch (rule) {
    case FillRule::NonZero:
        return w != 0;
    case FillRule::EvenOdd:
        return (w & 1) != 0;
    case FillRule::Positive:
        return w > 0;
    case FillRule::Negative:
        return w < 0;
    }
    return false;
}

bool selectChannel0(const std::int32_t* w, const void* ctx)
{
    return inside(*static_cast<const FillRule*>(ctx), w[0]);
}

// The selection of a two-operand boolean: op(in0, in1), each channel by its rule. Every one is
// false at the label (0, 0) of the unbounded face (topology.h).
struct BoolSelect {
    BoolOp   op;
    FillRule rule;
};

bool selectBoolean(const std::int32_t* w, const void* ctx)
{
    const BoolSelect& s = *static_cast<const BoolSelect*>(ctx);
    const bool a = inside(s.rule, w[0]);
    const bool b = inside(s.rule, w[1]);
    switch (s.op) {
    case BoolOp::Union:
        return a || b;
    case BoolOp::Intersection:
        return a && b;
    case BoolOp::Difference:
        return a && !b;
    case BoolOp::Xor:
        return a != b;
    }
    return false;
}

Region emptyRegion(double eps, Status status)
{
    return RegionAccess::adopt(std::vector<Contour>(), eps, status);
}

void setReport(Report* report, const Report& r)
{
    if (report)
        *report = r;
}

// A caller's eps outside the domain (options.h, 0 or in [2^-250, 2^250]) is refused by the
// operations on paths as by those on regions (before, makeRegion and the
// boolean of paths took any finite eps >= 0).
Region refusedOptions(Report* report)
{
    Report rep;
    rep.status = Status::InvalidInput;
    setReport(report, rep);
    return emptyRegion(0.0, Status::InvalidInput);
}

// The eps of an operation on regions (options.h): the caller's eps, or the automatic
// eps of the box of everything in it, raised to the floor of that box. The box of a region is
// the union of the exact boxes of its loops. When every operand is empty there is no box and no
// work: the caller's eps if given, else the largest eps the operands carry, so that the empty
// result keeps a tolerance it holds (each operand holds it, and the empty set holds any) and the
// eps travels with the result. Before, it was 0.
double operationEps(const Region* const* operands, std::size_t count, const Options& opt)
{
    Box box;
    for (std::size_t k = 0; k < count; ++k)
        for (const Contour& c : operands[k]->contours())
            detail::extendBox(box, c.bounds);
    if (box.empty()) {
        if (opt.eps != 0.0)
            return opt.eps;
        double eps = 0.0;
        for (std::size_t k = 0; k < count; ++k)
            eps = std::fmax(eps, operands[k]->tolerance());
        return eps;
    }
    const double floorEps = minTolerance(box);
    double eps = opt.eps != 0.0 ? opt.eps : tolerance(box);
    if (!(eps >= floorEps))
        eps = floorEps;
    return eps;
}

// Whether a bypassed subtree of channel c is copied into the result of op.
bool copiedBy(BoolOp op, int channel)
{
    switch (op) {
    case BoolOp::Union:
    case BoolOp::Xor:
        return true;
    case BoolOp::Intersection:
        return false;
    case BoolOp::Difference:
        return channel == 0;
    }
    return false;
}

Region regionOperationAt(const Region* const* operands, const std::uint8_t* channelOf,
                         const std::uint8_t* copy, std::size_t count, double eps, bool none, bool local,
                         detail::FaceSelect select, const void* ctx, Report& rep);

// A region operation on `count` regions: operand k goes into channel channelOf[k]; the faces by
// select(ctx); the bypassed subtrees copied where copy[k] says (fastpath.h, items 1 to 5). The
// status of the result is that of the driver (Fallback with an empty region when every attempt
// failed: the caller puts its safe result in place). `local`: a difference of two regions, whose
// far loops stay out too (localcut.h).
Region regionOperation(const Region* const* operands, const std::uint8_t* channelOf,
                       const std::uint8_t* copy, std::size_t count, const Options& opt, bool local,
                       detail::FaceSelect select, const void* ctx, Report& rep)
{
    rep = Report();
    for (std::size_t k = 0; k < count; ++k)
        if (!inDomain(*operands[k])) {
            rep.status = Status::InvalidInput;
            return emptyRegion(0.0, Status::InvalidInput);
        }
    if (!inDomain(opt)) {
        rep.status = Status::InvalidInput;
        return emptyRegion(0.0, Status::InvalidInput);
    }
    const double eps = operationEps(operands, count, opt);
    Region out = regionOperationAt(operands, channelOf, copy, count, eps, false, local, select, ctx, rep);
    // fastpath.h item 5: a result of attempt 2 or 3 is not assembled with copied subtrees.
    if (rep.bypassedContours > 0 && rep.attempt >= 2 && rep.status == Status::Repaired)
        out = regionOperationAt(operands, channelOf, copy, count, eps, true, false, select, ctx, rep);
    return out;
}

// A difference of two regions at its eps in a window round the clip (windowcut.h). False when it is
// to be made without one.
bool differenceInWindow(const Region* const* operands, const std::uint8_t* channelOf, double eps,
                        const std::vector<detail::Subtree>& subtrees, const std::vector<std::uint8_t>& enters,
                        detail::FaceSelect select, const void* ctx, Report& rep, Region& out)
{
    const std::vector<Contour>&c = operands[0]->contours(), &d = operands[1]->contours();
    Box K;
    bool subjectEnters = false;
    for (std::size_t s = 0; s < subtrees.size(); ++s) {
        if (enters[s] && subtrees[s].operand == 1)
            detail::extendBox(K, d[static_cast<std::size_t>(subtrees[s].first)].bounds);
        subjectEnters = subjectEnters || (enters[s] && subtrees[s].operand == 0);
    }
    if (K.empty() || !subjectEnters)
        return false;
    detail::WindowCut plan;
    if (!detail::planWindowCut(*operands[0], K, eps, plan) ||
        !detail::mayBypass(*operands[0], 0, static_cast<std::int32_t>(c.size()), eps))
        return false;
    std::vector<detail::NodingPath> np;
    auto add = [&](const Path& p, std::uint8_t channel) {
        detail::NodingPath n;
        n.path = &p;
        n.channel = channel;
        n.role = detail::Boundary;
        n.loopOfRegion = true;
        np.push_back(n);
    };
    for (std::size_t i = 0; i < c.size(); ++i)
        if (plan.kind[i] == detail::WindowCut::Inside)
            add(c[i].path, channelOf[0]);
    for (const Path& p : plan.paths)
        add(p, channelOf[0]);
    for (std::size_t s = 0; s < subtrees.size(); ++s)
        if (enters[s] && subtrees[s].operand == 1)
            for (std::int32_t i = subtrees[s].first; i < subtrees[s].last; ++i)
                add(d[static_cast<std::size_t>(i)].path, channelOf[1]);
    Report r;
    const Region arrangement = detail::runRegionOperation(np.data(), np.size(), eps, select, ctx, &r);
    detail::WindowCutCounts& counts = detail::windowCutCounts();
    // Where the output had to be repaired beside a tangency or a near touch, the form of the result
    // (one loop or two that touch) can depend on what the stretches are joined to: no window.
    const bool usable = r.status != Status::Fallback && r.status != Status::InvalidInput && r.attempt < 2 &&
                        r.eps == eps && detail::lastTopologyStats().i1Rounds == 0;
    if (!usable || !detail::assembleWindowCut(arrangement, *operands[0], plan, eps, out)) {
        if (!usable)
            counts.reason = 0;
        ++counts.refused;
        return false;
    }
    ++counts.made;
    rep = r;
    rep.bypassedContours = plan.keptLoops;
    RegionAccess::setTolerance(out, r.eps);
    RegionAccess::setStatus(out, r.status);
    return true;
}

// One run of regionOperation at its eps: every subtree enters if `none`, else the fast path.
Region regionOperationAt(const Region* const* operands, const std::uint8_t* channelOf,
                         const std::uint8_t* copy, std::size_t count, double eps, bool none, bool local,
                         detail::FaceSelect select, const void* ctx, Report& rep)
{
    rep = Report();
    std::vector<detail::Subtree> subtrees;
    std::vector<std::uint8_t> enters;
    detail::bypassPartition(operands, count, eps, none, subtrees, enters);

    if (local && !none && detail::windowCutEnabled()) {
        Region out;
        if (differenceInWindow(operands, channelOf, eps, subtrees, enters, select, ctx, rep, out))
            return out;
    }

    detail::LocalCut cut;
    if (local && !none && detail::localCutEnabled())
        detail::planLocalCut(*operands[0], *operands[1], subtrees, enters, eps, cut);

    std::vector<detail::NodingPath> np;
    std::vector<detail::Subtree> copied;
    int bypassed = cut.active ? cut.kept : 0;
    for (std::size_t s = 0; s < subtrees.size(); ++s) {
        const detail::Subtree& T = subtrees[s];
        const std::size_t k = static_cast<std::size_t>(T.operand);
        const std::vector<Contour>& c = operands[k]->contours();
        if (enters[s]) {
            for (std::int32_t i = T.first; i < T.last; ++i) {
                if (cut.active && k == 0 && cut.kind[static_cast<std::size_t>(i)] != detail::LocalEnters)
                    continue;
                detail::NodingPath n;
                n.path = &c[static_cast<std::size_t>(i)].path;
                n.channel = channelOf[k];
                n.role = detail::Boundary;
                n.loopOfRegion = true;            // its region is in the domain
                np.push_back(n);
            }
        } else {
            bypassed += T.last - T.first;
            if (copy[k])
                copied.push_back(T);
        }
    }
    if (cut.active && cut.standIn) {
        detail::NodingPath n;
        n.path = &cut.frame;
        n.channel = channelOf[0];
        n.role = detail::Boundary;
        n.loopOfRegion = true;
        np.push_back(n);
    }
    Region arrangement;
    if (np.empty()) {
        arrangement = emptyRegion(eps, Status::Ok);
        rep.eps = eps;
    } else {
        arrangement = detail::runRegionOperation(np.data(), np.size(), eps, select, ctx, &rep);
        if (rep.status == Status::Fallback || rep.status == Status::InvalidInput) {
            rep.bypassedContours = bypassed;
            return arrangement;
        }
    }
    rep.bypassedContours = bypassed;
    Region out;
    if (cut.active) {
        detail::LocalCutCounts& counts = detail::localCutCounts();
        if (!detail::assembleLocalCut(arrangement, *operands[0], copied, cut, out)) {
            ++counts.refused;
            return regionOperationAt(operands, channelOf, copy, count, eps, none, false, select, ctx, rep);
        }
        ++counts.made;
    } else {
        out = detail::withCopiedSubtrees(arrangement, operands, copied);
    }
    RegionAccess::setTolerance(out, rep.eps);
    if (out.status() == Status::InvalidInput)
        rep.status = Status::InvalidInput;      // finish() refused the tree (never: fastpath.h)
    else
        RegionAccess::setStatus(out, rep.status);
    return out;
}

// A boolean of two regions, with the safe result in place of a Fallback.
Region booleanOfRegions(BoolOp op, const Region& a, const Region& b, const Options& opt, Report* report)
{
    const Region* operands[2] = {&a, &b};
    const std::uint8_t channels[2] = {0, 1};
    const std::uint8_t copy[2] = {static_cast<std::uint8_t>(copiedBy(op, 0)),
                                  static_cast<std::uint8_t>(copiedBy(op, 1))};
    const BoolSelect sel{op, FillRule::NonZero};
    Report rep;
    Region out = regionOperation(operands, channels, copy, 2, opt, op == BoolOp::Difference, selectBoolean, &sel, rep);
    if (rep.status == Status::Fallback) {
        out = a;
        RegionAccess::setTolerance(out, rep.eps);
        RegionAccess::setStatus(out, Status::Fallback);
    }
    setReport(report, rep);
    return out;
}

} // namespace

Region makeRegion(const Paths& closedPaths, FillRule rule, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(opt))
        return refusedOptions(report);
    std::vector<detail::NodingPath> np;
    np.reserve(closedPaths.size());
    Paths closedCopies;
    std::size_t open = 0;
    for (const Path& p : closedPaths)
        if (!p.closed)
            ++open;
    closedCopies.reserve(open);
    for (const Path& p : closedPaths) {
        detail::NodingPath n;
        if (p.closed) {
            n.path = &p;
        } else {
            closedCopies.push_back(p);
            closedCopies.back().closed = true;
            n.path = &closedCopies.back();
        }
        n.channel = 0;
        n.role = detail::Boundary;
        np.push_back(n);
    }
    return detail::runRegionOperation(np.data(), np.size(), opt.eps, selectChannel0, &rule, report);
}

Region makeRegion(const Path& closedPath, FillRule rule, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(opt))
        return refusedOptions(report);
    detail::NodingPath n;
    Path copy;
    if (closedPath.closed) {
        n.path = &closedPath;
    } else {
        copy = closedPath;
        copy.closed = true;
        n.path = &copy;
    }
    n.channel = 0;
    n.role = detail::Boundary;
    return detail::runRegionOperation(&n, 1, opt.eps, selectChannel0, &rule, report);
}

Region boolean(BoolOp op, const Region& a, const Region& b, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return booleanOfRegions(op, a, b, opt, report);
}

Region boolean(BoolOp op, const Paths& subject, const Paths& clip, FillRule rule, const Options& opt,
               Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(opt))
        return refusedOptions(report);
    // Loose paths: no fast path (they may cross anything). Every path is taken as closed, as by
    // makeRegion; the safe result is the empty region, which the driver gives.
    const std::size_t n = subject.size() + clip.size();
    std::vector<detail::NodingPath> np;
    np.reserve(n);
    Paths closedCopies;
    closedCopies.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        const bool isSubject = i < subject.size();
        const Path& p = isSubject ? subject[i] : clip[i - subject.size()];
        detail::NodingPath x;
        if (p.closed) {
            x.path = &p;
        } else {
            closedCopies.push_back(p);
            closedCopies.back().closed = true;
            x.path = &closedCopies.back();
        }
        x.channel = isSubject ? 0 : 1;
        x.role = detail::Boundary;
        np.push_back(x);
    }
    const BoolSelect sel{op, rule};
    return detail::runRegionOperation(np.data(), np.size(), opt.eps, selectBoolean, &sel, report);
}

Region unite(const Region& a, const Region& b, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return booleanOfRegions(BoolOp::Union, a, b, opt, report);
}

Region intersect(const Region& a, const Region& b, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return booleanOfRegions(BoolOp::Intersection, a, b, opt, report);
}

Region subtract(const Region& a, const Region& b, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return booleanOfRegions(BoolOp::Difference, a, b, opt, report);
}

Region exclusiveOr(const Region& a, const Region& b, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return booleanOfRegions(BoolOp::Xor, a, b, opt, report);
}

Region unite(const std::vector<Region>& regions, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    // Every region in channel 0, NonZero; each region's bypassed subtrees copied.
    const std::size_t n = regions.size();
    std::vector<const Region*> operands(n);
    for (std::size_t k = 0; k < n; ++k)
        operands[k] = &regions[k];
    const std::vector<std::uint8_t> channels(n, 0);
    const std::vector<std::uint8_t> copy(n, 1);
    const FillRule rule = FillRule::NonZero;
    Report rep;
    Region out = regionOperation(operands.data(), channels.data(), copy.data(), n, opt, false, selectChannel0, &rule, rep);
    if (rep.status == Status::Fallback) {
        // The safe result: the union of the leading regions that could be united
        // pairwise, in order; the status stays Fallback.
        Region acc = n > 0 ? regions[0] : Region();
        for (std::size_t k = 1; k < n; ++k) {
            Report r;
            Region next = booleanOfRegions(BoolOp::Union, acc, regions[k], opt, &r);
            if (r.status == Status::Fallback || r.status == Status::InvalidInput)
                break;
            acc = next;
        }
        out = acc;
        RegionAccess::setTolerance(out, rep.eps);
        RegionAccess::setStatus(out, Status::Fallback);
    }
    setReport(report, rep);
    return out;
}

double intersectionArea(const Region& a, const Region& b, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    // The same arrangement as intersect, its area (the area of the region
    // the intersection returns, so that intersectionArea(a, b) == intersect(a, b).area() bit for
    // bit). The safe result of a Fallback is the smaller of the two areas.
    Report rep;
    const Region r = booleanOfRegions(BoolOp::Intersection, a, b, opt, &rep);
    setReport(report, rep);
    if (rep.status == Status::InvalidInput)
        return 0.0;
    if (rep.status == Status::Fallback)
        return std::min(a.area(), b.area());
    return r.area();
}

bool overlaps(const Region& a, const Region& b, double minArea, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Report rep;
    if (!std::isfinite(minArea)) {   // outside the domain (options.h)
        rep.status = Status::InvalidInput;
        setReport(report, rep);
        return false;
    }
    const double s = intersectionArea(a, b, opt, &rep);
    setReport(report, rep);
    if (rep.status == Status::InvalidInput)
        return false;
    if (rep.status == Status::Fallback)
        return true;
    return s > minArea;
}

} // namespace camclip
