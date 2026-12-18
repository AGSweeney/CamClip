// CamClip v1. SPDX-License-Identifier: MIT
//
// boundsInWindow. The answer is the bounding box of the regularised
// intersection of the region R with the window W, the closure of the common interior, which
// is what bounds(intersect(region, makeRegion(rect))) gives (P20): a part of R that meets W
// only along an edge or at a point has no area there and does not count, and a window of no
// area gives the empty box.
//
// The box of a compact set is that of its boundary. The boundary of the regularised R n W is
// made of
//   - the boundary of R in the interior of W: the Inside pieces of the loops of R clipped
//     against W;
//   - the boundary of W in the interior of R: the Inside pieces of the edges of W clipped
//     against R;
//   - the parts where the two boundaries run together with both interiors on the same side:
//     the Boundary pieces of the loops of R whose direction is that of the window edge they
//     run along. Loops of R have their interior on the left (I2), and so does the window
//     taken counter-clockwise; where the directions are opposite, R and W only touch along
//     that edge.
// All of it is found by the direct clip of clip/clipcore.h, with no intersection built. The
// box of the pieces is exact to the cut points (computed crossings, within eps / 8 of both
// curves) and includes the axis extremes of every arc piece.
//
// The part of the window farther from R than its bounding box cannot change the answer, so
// the window is first cut down to the box of R grown by an eighth of its size: the tolerance
// is then that of the region's own work, however large the window is. This also makes a
// window with infinite edges (a half-plane, a quadrant, the whole plane) an ordinary one: its
// infinite edges become finite edges farther than that from R.

#include <cmath>

#include "clip/clipcore.h"
#include "core/region_access.h"
#include "geom/arcmath.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

// Does the segment from a to b, lying along an edge of the window w, have the window's
// interior on its left (the side of the region's interior)?
bool areaBehind(Point a, Point b, double bulge, const Box& w)
{
    const Point m = detail::clipPointOnSeg(a, b, bulge, 0.5);
    const Point d = detail::sub(b, a);
    const double toBottom = std::fabs(m.y - w.ymin), toTop = std::fabs(w.ymax - m.y);
    const double toLeft = std::fabs(m.x - w.xmin), toRight = std::fabs(w.xmax - m.x);
    const double nearest = std::fmin(std::fmin(toBottom, toTop), std::fmin(toLeft, toRight));
    if (nearest == toBottom)
        return d.x >= 0.0;           // the interior of W is above: the edge runs to +x
    if (nearest == toTop)
        return d.x <= 0.0;
    if (nearest == toLeft)
        return d.y <= 0.0;           // the interior of W is to the right: the edge runs to -y
    return d.y >= 0.0;
}

// The Inside pieces of the paths against the table and, with alongWindow, the Boundary
// pieces whose segments have the area of the window behind them.
void addPieces(const detail::SegTable& table, const Paths& paths, const detail::ClipFrame& frame,
               const Box* alongWindow, Box& box)
{
    std::vector<detail::ClipSpan> spans;
    for (const Path& p : paths) {
        detail::clipSpans(table, false, p, frame, spans);
        for (const detail::ClipSpan& sp : spans) {
            if (sp.side == Side::Inside) {
                detail::extendBox(box, detail::pathBounds(detail::spanPath(p, sp)));
                continue;
            }
            if (sp.side != Side::Boundary || alongWindow == nullptr)
                continue;
            const Path piece = detail::spanPath(p, sp);
            for (std::size_t g = 0; g + 1 < piece.v.size(); ++g) {
                const Point a = piece.v[g].p, b = piece.v[g + 1].p;
                const double bulge = piece.v[g].bulge;
                if (areaBehind(a, b, bulge, *alongWindow))
                    detail::extendBoxBySeg(box, a, b, bulge);
            }
        }
    }
}

} // namespace

Box boundsInWindow(const Region& region, const Box& window)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Box none;
    if (region.empty() || window.empty())
        return none;
    if (!inDomain(region)) return none;
    // An infinite edge is a proper bound: {5, -inf, +inf, +inf} is the half-plane x >= 5. Such
    // a window is cut down below like any other, so only a NaN (no set at all) is refused.
    if (std::isnan(window.xmin) || std::isnan(window.xmax) || std::isnan(window.ymin)
        || std::isnan(window.ymax))
        return none;
    if (!(window.xmin < window.xmax) || !(window.ymin < window.ymax))
        return none;                 // a window of no area meets no area of the region
    const Box rb = region.bounds();
    if (!detail::BoxTree::meet(rb, window))
        return none;
    if (window.xmin <= rb.xmin && rb.xmax <= window.xmax && window.ymin <= rb.ymin
        && rb.ymax <= window.ymax)
        return rb;                   // the whole region is inside the window

    // The window cut down to the box of the region grown by an eighth of its size. Its new
    // edges are farther than that from R, so R n W is unchanged.
    const double pad = 0.125 * std::fmax(rb.xmax - rb.xmin, rb.ymax - rb.ymin);
    Box w = window;
    w.xmin = std::fmax(w.xmin, rb.xmin - pad);
    w.ymin = std::fmax(w.ymin, rb.ymin - pad);
    w.xmax = std::fmin(w.xmax, rb.xmax + pad);
    w.ymax = std::fmin(w.ymax, rb.ymax + pad);
    if (!(w.xmin < w.xmax) || !(w.ymin < w.ymax))
        return none;

    Box joint = rb;
    detail::extendBox(joint, w);
    Options opt;
    opt.eps = tolerance(joint);
    const detail::ClipFrame frame = detail::clipFrame(joint, Paths(), opt);

    const Paths loops = region.paths();
    detail::SegTable regionTable;
    regionTable.build(loops);

    Box box;
    // The window's edges against the region: the parts inside it.
    const Path frameLoop = rect(w.xmin, w.ymin, w.xmax, w.ymax);
    addPieces(regionTable, Paths(1, frameLoop), frame, nullptr, box);

    // The region's loops against the window: the parts inside it, and the parts along its
    // edges with both interiors on one side.
    const Region wr = RegionAccess::assemble(Paths(1, frameLoop), std::vector<int>(1, -1), frame.eps);
    detail::SegTable windowTable;
    const Paths windowLoops = wr.paths();
    windowTable.build(windowLoops);
    addPieces(windowTable, loops, frame, &w, box);
    return box;
}

} // namespace camclip
