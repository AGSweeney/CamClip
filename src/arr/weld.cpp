// CamClip v1. SPDX-License-Identifier: MIT
//
// Step 2 of noding and R1: welding, exactly. A point takes the nearest
// vertex within eps / 2 (X3 for "within", X4 with weight 0 for "nearest", ties to the smaller
// point in (x, y) order), otherwise it becomes a vertex. Vertices never move, so any two are more
// than eps / 2 apart, in the local frame, exactly (R1).

#include <cmath>

#include "arr/longdouble.h"
#include "arr/noding.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

std::int32_t weldExact(Workspace& ws, Point p, std::uint8_t cls, std::int32_t orig, bool* created)
{
    const double eps = ws.stats.eps;
    // A vertex at p itself is the answer: every other vertex is more than eps / 2 from it
    // (R1), so from p, and it is at distance 0. An identity that stands for the decisions of X3
    // and X4 below, counted as one of X3 (xKernelShortcut; an injected error takes the long way).
    {
        const std::int32_t v = ws.grid.at(ws.arr.vertex, p);
        if (v >= 0 && xKernelShortcut(XFamily::X3)) {
            if (created)
                *created = false;
            return v;
        }
    }
    // The candidates: the grid's vertices within eps of p in doubles. Its error is far below the
    // eps / 2 between that radius and the weld radius (every rounding is at most ulp(X) / 2 <=
    // eps / 64 by the floor of eps), so every vertex within eps / 2 is among them.
    std::vector<std::int32_t>& cand = ws.nearList;
    cand.clear();
    ws.grid.near(ws.arr.vertex, p, eps, -1, cand);
    std::int32_t best = -1;
    for (const std::int32_t v : cand) {
        const Point q = ws.arr.vertex[static_cast<std::size_t>(v)].p;
        if (xWeldCompare(p, q, eps) > 0)
            continue;                                    // farther than eps / 2 (X3)
        if (best < 0) {
            best = v;
            continue;
        }
        const Point b = ws.arr.vertex[static_cast<std::size_t>(best)].p;
        // |p - q|^2 - |p - b|^2: the power comparison of q and b with weight 0 (X4).
        const int s = xConditionSign(XCurve::bisector(q, 0, b, 0, eps), XPoint::at(p));
        if (s < 0 || (s == 0 && lexLess(q, b)))
            best = v;
    }
    if (best >= 0) {
        const Point q = ws.arr.vertex[static_cast<std::size_t>(best)].p;
        const Ld dx = static_cast<Ld>(p.x) - q.x, dy = static_cast<Ld>(p.y) - q.y;
        const double d = static_cast<double>(std::sqrt(dx * dx + dy * dy));
        if (d > ws.stats.maxWeld)
            ws.stats.maxWeld = d;
        if (created)
            *created = false;
        return best;
    }
    Vertex v;
    v.p = p;
    v.j = 0;
    v.orig = orig;
    v.cls = cls;
    const std::int32_t id = static_cast<std::int32_t>(ws.arr.vertex.size());
    ws.arr.vertex.push_back(v);
    ws.grid.insert(ws.arr.vertex, id);
    if (created)
        *created = true;
    return id;
}

} // namespace detail
} // namespace camclip
