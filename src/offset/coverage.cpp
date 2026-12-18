// CamClip v1. SPDX-License-Identifier: MIT
//
// sourceCoverage: for every result segment of kind Offset whose tag names pathId,
// its two ends are projected onto the source segment tag.seg (the foot on a line, the angle on
// an arc: the nearest point of the segment, closestOnSeg) and the interval between the two feet,
// in arc length along source, is collected; the intervals are sorted and merged (touching ones
// too).

#include <algorithm>
#include <cmath>

#include "camclip/offset.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "core/fpenv.h"

namespace camclip {

std::vector<Interval> sourceCoverage(const Region& result, const Path& source, std::int32_t pathId)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    std::vector<Interval> out;
    if (!inDomain(source))
        return out;
    const std::size_t n = detail::segCount(source);
    if (n == 0)
        return out;
    std::vector<double> start(n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Seg s = detail::segOf(source, i);
        start[i + 1] = start[i] + detail::segLength(s.a, s.b, s.bulge);
    }
    for (const Contour& c : result.contours()) {
        const std::size_t m = detail::segCount(c.path);
        for (std::size_t j = 0; j < m; ++j) {
            const Tag& tag = c.path.v[j].tag;
            if (tag.kind != SegKind::Offset || tag.path != pathId || tag.seg < 0 ||
                static_cast<std::size_t>(tag.seg) >= n)
                continue;
            const std::size_t i = static_cast<std::size_t>(tag.seg);
            const detail::Seg s = detail::segOf(source, i);
            const detail::Seg r = detail::segOf(c.path, j);
            const double ta = detail::closestOnSeg(s.a, s.b, s.bulge, r.a).t;
            const double tb = detail::closestOnSeg(s.a, s.b, s.bulge, r.b).t;
            const double len = start[i + 1] - start[i];
            Interval iv;
            iv.lo = start[i] + std::fmin(ta, tb) * len;
            iv.hi = start[i] + std::fmax(ta, tb) * len;
            out.push_back(iv);
        }
    }
    std::sort(out.begin(), out.end(), [](const Interval& a, const Interval& b) {
        return a.lo < b.lo || (a.lo == b.lo && a.hi < b.hi);
    });
    std::size_t w = 0;
    for (std::size_t k = 0; k < out.size(); ++k) {
        if (w > 0 && out[k].lo <= out[w - 1].hi) {
            out[w - 1].hi = std::fmax(out[w - 1].hi, out[k].hi);
            continue;
        }
        out[w++] = out[k];
    }
    out.resize(w);
    return out;
}

} // namespace camclip
