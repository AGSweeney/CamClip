// CamClip v1. SPDX-License-Identifier: MIT
//
// The public offsets of offset.h: offset, offsetRings, isThickerThan,
// erodedArea. The round offset is roundOffset (votes.cpp) on the source set of
// buildOffsetSource (rawcurve.cpp); miter and square corners are added by joins.cpp.
//
// The eps of an offset is that of the box of the region grown by |delta| on every side (design
// 4.1 and options.h: M and X grow by |delta|), or the caller's, raised to the floor of that box.
// The distance used is d = |delta| + bias, bias = 4 eps with safeSide. delta = 0, and
// |delta| up to 3 eps without safeSide, return the region unchanged.

#include <algorithm>
#include <cmath>

#include "core/region_access.h"
#include "offset/offset_impl.h"
#include "core/fpenv.h"

namespace camclip {

namespace detail {

double offsetEps(const Region& region, double delta, const Options& opt)
{
    const Box b = BoxTree::grown(region.bounds(), std::fabs(delta));
    if (b.empty())
        return opt.eps != 0.0 ? opt.eps : region.tolerance();
    const double floorEps = minTolerance(b);
    double eps = opt.eps != 0.0 ? opt.eps : tolerance(b);
    if (!(eps >= floorEps))
        eps = floorEps;
    return eps;
}

} // namespace detail

namespace {

bool validDelta(double delta) { return std::isfinite(delta) && std::fabs(delta) <= kDomainLimit; }

// Whether the region grown by |delta| stays inside the domain (options.h): every coordinate the
// result can have is at most 2^250 in size.
bool grownInDomain(const Region& region, double delta)
{
    const Box b = detail::BoxTree::grown(region.bounds(), std::fabs(delta));
    if (b.empty())
        return true;
    return std::fabs(b.xmin) <= kDomainLimit && std::fabs(b.xmax) <= kDomainLimit &&
           std::fabs(b.ymin) <= kDomainLimit && std::fabs(b.ymax) <= kDomainLimit;
}

Region invalid(Report* report)
{
    if (report) {
        *report = Report();
        report->status = Status::InvalidInput;
    }
    return RegionAccess::adopt(std::vector<Contour>(), 0.0, Status::InvalidInput);
}

Status worse(Status a, Status b)
{
    auto rank = [](Status s) {
        switch (s) {
        case Status::Ok:
            return 0;
        case Status::Repaired:
            return 1;
        case Status::Fallback:
            return 2;
        case Status::InvalidInput:
            return 3;
        }
        return 3;
    };
    return rank(a) >= rank(b) ? a : b;
}

// One offset of a region whose source set is built.
Region offsetWithSource(const Region& region, const detail::OffsetSource& src, double delta,
                        const OffsetOptions& opt, Report& rep)
{
    rep = Report();
    const double eps = detail::offsetEps(region, delta, opt);
    const double bias = opt.safeSide ? 4.0 * eps : 0.0;
    // The region comes back unchanged where that keeps G4 to G6: it is empty, or the offset is
    // without safeSide and |delta| <= 3 eps (R itself lies between grow or shrink by |delta| - 3 eps
    // and by |delta| + 3 eps). With safeSide the distance used is d = |delta| + 4 eps >= 4 eps and
    // the offset is made: the region itself would be closer than |delta| to its own boundary (G4).
    // Without it and |delta| above 3 eps it is made at d = |delta| (before,
    // every |delta| under 4 eps returned the region).
    if (region.empty() || delta == 0.0 || (!opt.safeSide && std::fabs(delta) <= 3.0 * eps)) {
        Region out = region;
        RegionAccess::setTolerance(out, eps);
        RegionAccess::setStatus(out, Status::Ok);
        rep.eps = eps;
        rep.bias = region.empty() ? bias : 0.0;
        return out;
    }
    Region round = detail::roundOffset(region, src, delta, eps, bias, opt.safeSide, opt.check, rep);
    if (!opt.safeSide && rep.status == Status::Repaired && rep.attempt == 0 && rep.doubtfulFaces == 0 &&
        rep.rejectedEdges > 0) {
        // Without safeSide the band of G6 is 3 eps on either side of |delta|, less than the move
        // radius of the noding (4 eps): at a pinch an edge can be drawn up to 4 eps
        // inside the covered ground, and C8 rejects it with a face that is not a sliver. The
        // offset is then made again at d = |delta| + eps, which keeps G6 on both sides (the output
        // is within 3/2 eps + eps / 16 of curves at d, so at most |delta| + 2.57 eps from the source,
        // and it has 4 eps below d as with safeSide); its result is taken where it is clean.
        // Report::bias gives the distance used.
        Report again;
        Region second = detail::roundOffset(region, src, delta, eps, eps, false, opt.check, again);
        if (again.status == Status::Ok) {
            round = std::move(second);
            rep = again;
        }
    }
    if (opt.join == JoinType::Round || rep.status == Status::Fallback ||
        rep.status == Status::InvalidInput)
        return round;
    return detail::cornerJoins(round, src, delta, std::fabs(delta) + rep.bias, opt, rep);
}

} // namespace

Region offset(const Region& region, double delta, const OffsetOptions& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    if (!inDomain(region) || !inDomain(opt) || !validDelta(delta) || !grownInDomain(region, delta) ||
        !(opt.miterLimit >= 1.0) || !std::isfinite(opt.miterLimit))
        return invalid(report);
    detail::OffsetSource src;
    detail::buildOffsetSource(region, src);
    Report rep;
    Region out = offsetWithSource(region, src, delta, opt, rep);
    if (report)
        *report = rep;
    return out;
}

std::vector<Region> offsetRings(const Region& region, double first, double step, int maxCount,
                                const OffsetOptions& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::vector<Region> rings;
    if (!inDomain(region) || !inDomain(opt) || !validDelta(first) || !validDelta(step) ||
        !(opt.miterLimit >= 1.0) || !std::isfinite(opt.miterLimit)) {
        invalid(report);
        return rings;
    }
    // The source is normalised once and its tree built once; ring k is computed
    // from the region itself at -(first + k step), so it is offset(region, -(first + k step))
    // bit for bit.
    detail::OffsetSource src;
    detail::buildOffsetSource(region, src);
    Report total;
    for (int k = 0; k < maxCount; ++k) {
        const double delta = -(first + static_cast<double>(k) * step);
        if (!validDelta(delta) || !grownInDomain(region, delta)) {
            total.status = Status::InvalidInput;
            break;
        }
        Report rep;
        Region ring = offsetWithSource(region, src, delta, opt, rep);
        total.status = worse(total.status, rep.status);
        total.eps = std::fmax(total.eps, rep.eps);
        total.bias = rep.bias;
        total.attempt = std::max(total.attempt, rep.attempt);
        total.maxWeld = std::fmax(total.maxWeld, rep.maxWeld);
        total.chordedArcs += rep.chordedArcs;
        total.fanTies += rep.fanTies;
        total.droppedSlivers += rep.droppedSlivers;
        total.doubtfulFaces += rep.doubtfulFaces;
        total.rejectedEdges += rep.rejectedEdges;
        if (ring.empty())
            break;
        rings.push_back(std::move(ring));
    }
    if (report)
        *report = total;
    return rings;
}

bool isThickerThan(const Region& region, double t, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    OffsetOptions o;
    o.eps = opt.eps;
    return !offset(region, -t / 2.0, o, report).empty();
}

double erodedArea(const Region& region, double t, const Options& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    OffsetOptions o;
    o.eps = opt.eps;
    return offset(region, -t / 2.0, o, report).area();
}

} // namespace camclip
