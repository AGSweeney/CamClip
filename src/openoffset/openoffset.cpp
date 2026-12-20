// CamClip v1. SPDX-License-Identifier: MIT
//
// offsetOpen: the region within halfWidth of a set of
// open paths, bands and points, as the round offset (offset_impl.h) of the source of
// openoffset_impl.h at d = halfWidth + bias, grown (side +1, the right of every source loop).
//
// Why the facts of the offset (offset_impl.h) hold for this source. They are statements about the distance from
// the point set S of the paths, and every loop of the source lies on S: an open path walked there
// and back covers its own points twice, a band its own points twice, a point itself. Fact 1: a
// point at distance exactly d from S has its nearest point of S inside a segment (it is on that
// segment's offset, on one of the two walks, which between them offset every segment to both
// sides), at an interior vertex (it is in the wedge between the two normals on the side where the
// path turns away from it, which is the side whose walk turns there towards the offset: the join
// of that walk), or at an end of an open path (it is on the half-turn cap there, the join of the
// cusp of the walk at that end; step 1 makes a join at every cusp). So every border
// point lies on the raw curve. Facts 2 and 3 are local to each raw piece and its own source
// segment. Fact 4: every raw loop lies within d of S and can be shrunk onto its own source loop
// through covered points; the source loops have winding number 0 everywhere (each segment is
// walked once each way), so in a clear face the raw winding number is 0, the expected number of
// a grow. A one-point path is the circle of radius d about the point, its source on its left.
//
// Miter and square joins (OffsetOptions::join) add their corner polygons at every
// vertex of the walks convex towards the right, the caps excepted: ends stay round (the header
// declares round ends).
//
// The eps of the operation is that of the box of the paths grown by halfWidth. halfWidth = 0, and
// halfWidth up to 3 eps without safeSide, give an empty region (the band of G6 then holds the
// empty set: its inner bound grow(paths, halfWidth - 3 eps) is empty).

#include <algorithm>
#include <cmath>

#include "core/pathops.h"
#include "core/region_access.h"
#include "openoffset/openoffset_impl.h"
#include "core/fpenv.h"

namespace camclip {
namespace detail {

Box openBounds(const Paths& paths)
{
    Box b;
    for (const Path& p : paths) {
        for (const camclip::Vertex& v : p.v)
            extendBox(b, v.p);
        const std::size_t n = segCount(p);
        for (std::size_t i = 0; i < n; ++i) {
            const Seg s = segOf(p, i);
            extendBoxBySeg(b, s.a, s.b, s.bulge);
        }
    }
    return b;
}

double openEps(const Box& bounds, double w, const Options& opt)
{
    const Box b = BoxTree::grown(bounds, std::fabs(w));
    if (b.empty())
        return opt.eps != 0.0 ? opt.eps : 0.0;
    const double floorEps = minTolerance(b);
    double eps = opt.eps != 0.0 ? opt.eps : tolerance(b);
    if (!(eps >= floorEps))
        eps = floorEps;
    return eps;
}

bool normaliseOpen(const Paths& paths, double eps, OpenInput& in)
{
    in = OpenInput();
    for (const Path& p : paths) {
        if (p.v.empty())
            continue;
        Path q;
        int chorded = 0;
        if (normalizePath(p, eps, q, &chorded) == Status::InvalidInput)
            return false;
        in.chordedArcs += chorded;
        if (q.v.empty() || segCount(q) == 0) {
            in.points.push_back(p.v[0].p);
            in.pointTags.push_back(p.v[0].tag);
            continue;
        }
        (q.closed ? in.bands : in.open).push_back(std::move(q));
    }
    return true;
}

void buildOpenSource(const OpenInput& in, OffsetSource& src)
{
    src.seg.clear();
    src.box.clear();
    src.quick.clear();
    src.tag.clear();
    src.loopFirst.clear();
    src.capEnd.clear();
    src.open = true;
    auto put = [&](Point a, Point b, double bulge, const Tag& tag, bool cap) {
        Seg s;
        s.a = a;
        s.b = b;
        s.bulge = bulge;
        src.seg.push_back(s);
        src.box.push_back(segBounds(a, b, bulge));
        src.quick.push_back(quickSeg(s));
        src.tag.push_back(tag);
        src.capEnd.push_back(cap ? 1 : 0);
    };
    auto start = [&]() { src.loopFirst.push_back(static_cast<std::int32_t>(src.seg.size())); };
    for (const Path& p : in.open) {
        const std::size_t m = segCount(p);
        start();
        for (std::size_t j = 0; j < m; ++j) {
            const Seg s = segOf(p, j);
            put(s.a, s.b, s.bulge, p.v[j].tag, j + 1 == m);
        }
        for (std::size_t j = m; j-- > 0;) {
            const Seg s = segOf(p, j);
            put(s.b, s.a, -s.bulge, p.v[j].tag, j == 0);
        }
    }
    for (const Path& p : in.bands) {
        const std::size_t n = segCount(p);
        start();
        for (std::size_t j = 0; j < n; ++j) {
            const Seg s = segOf(p, j);
            put(s.a, s.b, s.bulge, p.v[j].tag, false);
        }
        start();
        for (std::size_t j = n; j-- > 0;) {
            const Seg s = segOf(p, j);
            put(s.b, s.a, -s.bulge, p.v[j].tag, false);
        }
    }
    for (std::size_t i = 0; i < in.points.size(); ++i) {
        start();
        put(in.points[i], in.points[i], 0.0, in.pointTags[i], true);
    }
    src.loopFirst.push_back(static_cast<std::int32_t>(src.seg.size()));
    src.bounds = Box();
    for (const Box& b : src.box)
        extendBox(src.bounds, b);
    if (src.box.empty())
        src.tree.clear();
    else
        src.tree.build(src.box);
}

} // namespace detail

namespace {

Region emptyRegion(double eps, Status status)
{
    return RegionAccess::adopt(std::vector<Contour>(), eps, status);
}

bool inDomainBox(const Box& b)
{
    if (b.empty())
        return true;
    return std::fabs(b.xmin) <= kDomainLimit && std::fabs(b.xmax) <= kDomainLimit &&
           std::fabs(b.ymin) <= kDomainLimit && std::fabs(b.ymax) <= kDomainLimit;
}

} // namespace

Region offsetOpen(const Paths& paths, double halfWidth, const OffsetOptions& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Report rep;
    auto done = [&](Region r) {
        if (report)
            *report = rep;
        return r;
    };
    if (!inDomain(paths) || !inDomain(opt) || !std::isfinite(halfWidth) || halfWidth < 0.0 ||
        halfWidth > kDomainLimit || !(opt.miterLimit >= 1.0) || !std::isfinite(opt.miterLimit)) {
        rep.status = Status::InvalidInput;
        return done(emptyRegion(0.0, Status::InvalidInput));
    }
    const Box bounds = detail::openBounds(paths);
    if (bounds.empty())
        return done(emptyRegion(opt.eps, Status::Ok));
    if (!inDomainBox(detail::BoxTree::grown(bounds, halfWidth))) {
        rep.status = Status::InvalidInput;
        return done(emptyRegion(0.0, Status::InvalidInput));
    }
    const double eps = detail::openEps(bounds, halfWidth, opt);
    rep.eps = eps;
    const double bias = opt.safeSide ? 4.0 * eps : 0.0;
    rep.bias = bias;
    if (halfWidth == 0.0 || (!opt.safeSide && halfWidth <= 3.0 * eps))
        return done(emptyRegion(eps, Status::Ok));
    detail::OpenInput in;
    if (!detail::normaliseOpen(paths, eps, in)) {
        rep = Report();
        rep.status = Status::InvalidInput;
        return done(emptyRegion(0.0, Status::InvalidInput));
    }
    detail::OffsetSource src;
    detail::buildOpenSource(in, src);
    if (src.seg.empty())
        return done(emptyRegion(eps, Status::Ok));
    Region round = detail::roundOffset(Region(), src, halfWidth, eps, bias, opt.safeSide, opt.check, rep);
    if (!opt.safeSide && rep.status == Status::Repaired && rep.attempt == 0 && rep.doubtfulFaces == 0 &&
        rep.rejectedEdges > 0) {
        // The second pass, as offset makes it (offset_impl.h).
        Report again;
        Region second = detail::roundOffset(Region(), src, halfWidth, eps, eps, false, opt.check, again);
        if (again.status == Status::Ok) {
            round = std::move(second);
            rep = again;
        }
    }
    rep.chordedArcs += in.chordedArcs;
    if (opt.join == JoinType::Round || rep.status == Status::Fallback || rep.status == Status::InvalidInput)
        return done(std::move(round));
    Region out = detail::cornerJoins(round, src, halfWidth, halfWidth + rep.bias, opt, rep);
    return done(std::move(out));
}

Region offsetOpen(const Path& path, double halfWidth, const OffsetOptions& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return offsetOpen(Paths(1, path), halfWidth, opt, report);
}

} // namespace camclip
