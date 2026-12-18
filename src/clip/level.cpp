// CamClip v1. SPDX-License-Identifier: MIT
//
// levelIntervalsY and levelIntervalsX: one line across the bounding box
// of the region, clipped by the direct method of clip/clipcore.h at the tolerance of the
// region's box. The region is a closed set, so Inside and Boundary pieces both count, and
// pieces that meet end to end (an Inside piece followed by a stretch along a horizontal edge,
// two Inside pieces cut where the line touches the boundary at a point) are one interval.
// The ends of an interval are the points of the line at the cut positions that the kernel
// found: crossings of the line with lines and arcs of the region, within eps / 8 of both
// (4.4 step 5). A line that only touches the region at a point gives no interval.

#include <cmath>

#include "clip/clipcore.h"
#include "geom/arcmath.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

// vertical = false: the line y = level, intervals in x. true: x = level, intervals in y.
std::vector<Interval> levelIntervals(const Region& region, double level, double minLength,
                                     bool vertical)
{
    std::vector<Interval> out;
    if (region.empty() || !std::isfinite(level) || !std::isfinite(minLength))
        return out;
    if (!inDomain(region) || !(std::fabs(level) <= kDomainLimit)) return out;
    const Box bb = region.bounds();
    const double lo = vertical ? bb.xmin : bb.ymin;
    const double hi = vertical ? bb.xmax : bb.ymax;
    if (!(level >= lo && level <= hi))
        return out;
    const double a0 = vertical ? bb.ymin : bb.xmin;
    const double a1 = vertical ? bb.ymax : bb.xmax;
    const double w = bb.xmax - bb.xmin, h = bb.ymax - bb.ymin;
    const double pad = 0.125 * (w > h ? w : h);

    Path line;
    camclip::Vertex v0, v1;
    if (vertical) {
        v0.p = detail::pt(level, a0 - pad);
        v1.p = detail::pt(level, a1 + pad);
    } else {
        v0.p = detail::pt(a0 - pad, level);
        v1.p = detail::pt(a1 + pad, level);
    }
    line.v.push_back(v0);
    line.v.push_back(v1);

    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    Options opt;
    opt.eps = tolerance(bb);         // the tolerance of the region's work, not of the line
    const detail::ClipFrame frame = detail::clipFrame(bb, line, opt);
    std::vector<detail::ClipSpan> spans;
    detail::clipSpans(table, false, line, frame, spans);

    bool open = false;
    Interval cur;
    double lastEnd = 0.0;
    auto coord = [&](std::size_t seg, double f) {
        const Point p = detail::pathPointAt(line, seg, f);
        return vertical ? p.y : p.x;
    };
    auto flush = [&]() {
        if (open && cur.hi > cur.lo && !(cur.hi - cur.lo < minLength))
            out.push_back(cur);
        open = false;
    };
    for (const detail::ClipSpan& sp : spans) {
        if (sp.side == Side::Outside) {
            flush();
            continue;
        }
        const double a = coord(sp.seg0, sp.f0);
        const double b = coord(sp.seg1, sp.f1);
        if (open && sp.s0 == lastEnd) {
            cur.hi = b;
        } else {
            flush();
            cur.lo = a;
            cur.hi = b;
            open = true;
        }
        lastEnd = sp.s1;
    }
    flush();
    return out;
}

} // namespace

std::vector<Interval> levelIntervalsY(const Region& region, double level, double minLength)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return levelIntervals(region, level, minLength, false);
}

std::vector<Interval> levelIntervalsX(const Region& region, double level, double minLength)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    return levelIntervals(region, level, minLength, true);
}

} // namespace camclip
