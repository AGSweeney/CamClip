// CamClip v1. SPDX-License-Identifier: MIT
//
// The drawing of an edge (step 10 of noding, K2),
// made on demand from its exact references: the spoke [v0, b], the part of its piece
// from b to a, and the spoke [a, v1]. Nothing is rounded; the approximation of a joint is for
// output and reports only.

#include <cmath>

#include "arr/noding.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

XPoint edgeJoint(const Workspace& ws, std::int32_t e, int end)
{
    const Edge& E = ws.arr.edge[static_cast<std::size_t>(e)];
    return end == 0 ? xBreakPoint(ws, E.piece, E.v0, E.b) : xBreakPoint(ws, E.piece, E.v1, E.a);
}

Point edgeJointApprox(const Workspace& ws, std::int32_t e, int end)
{
    const XPoint X = edgeJoint(ws, e, end);
    const double eps = ws.stats.eps;
    return pt(xRound(X, 0, eps), xRound(X, 1, eps));
}

int edgePrims(const Workspace& ws, std::int32_t e, XPrim out[3])
{
    const Edge& E = ws.arr.edge[static_cast<std::size_t>(e)];
    const XPieceRec& P = ws.xpiece[static_cast<std::size_t>(E.piece)];
    const XPoint b = edgeJoint(ws, e, 0), a = edgeJoint(ws, e, 1);
    int n = 0;
    out[n++] = XPrim::spoke(ws.arr.vertex[static_cast<std::size_t>(E.v0)].p, b);
    // The curve part from b to a, in the piece's order (b comes first: the visit of v0 is the
    // earlier, step 10); empty when b = a.
    if (xComparePosition(P.x, b, a) != 0) {
        XPiece part = P.x;
        part.s = b;
        part.e = a;
        out[n++] = XPrim::part(part);
    }
    out[n++] = XPrim::spoke(ws.arr.vertex[static_cast<std::size_t>(E.v1)].p, a);
    return n;
}

} // namespace detail
} // namespace camclip
