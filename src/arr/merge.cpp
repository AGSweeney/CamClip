// CamClip v1. SPDX-License-Identifier: MIT
//
// Steps 10, 11 and 14 of noding: the
// sub-edges of the walks, their owners, dw, joints and keys, and the clean-up.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "arr/noding.h"
#include "geom/arcmath.h"
#include "geom/curve.h"

namespace camclip {
namespace detail {

// =============================================================================================
// steps 10, 11 and 14:
// the sub-edges of the walks, their owners, dw and keys, and the clean-up.

namespace {

// The rank of an input segment is its place in the order (channel, path, segment);
// the key of a strut is the least rank of the segments at its two ends (at an input point: the
// input segments that end there; at the far end of a crossing strut: its target). A point with
// no input segment has no rank (INT32_MAX).
void computeRanks(Workspace& ws)
{
    const std::size_t n = ws.xseg.size(), nin = static_cast<std::size_t>(ws.xinputSegs);
    ws.xrank.assign(n, INT32_MAX);
    std::vector<std::int32_t>& order = ws.xscratchA;
    order.resize(nin);
    for (std::size_t i = 0; i < nin; ++i)
        order[i] = static_cast<std::int32_t>(i);
    std::sort(order.begin(), order.end(), [&ws](std::int32_t a, std::int32_t b) {
        const XSeg& s = ws.xseg[static_cast<std::size_t>(a)];
        const XSeg& t = ws.xseg[static_cast<std::size_t>(b)];
        if (s.channel != t.channel)
            return s.channel < t.channel;
        if (s.path != t.path)
            return s.path < t.path;
        return s.seg < t.seg;
    });
    for (std::size_t r = 0; r < nin; ++r)
        ws.xrank[static_cast<std::size_t>(order[r])] = static_cast<std::int32_t>(r);
    std::vector<std::int32_t>& atPoint = ws.xscratchB;
    atPoint.assign(ws.xpoint.size(), INT32_MAX);
    for (std::size_t i = 0; i < nin; ++i) {
        const XSeg& s = ws.xseg[i];
        for (const std::int32_t p : {s.pa, s.pb})
            if (p >= 0)
                atPoint[static_cast<std::size_t>(p)] = std::min(atPoint[static_cast<std::size_t>(p)], ws.xrank[i]);
    }
    for (const XStrut& t : ws.xstrut) {
        std::int32_t key = t.from >= 0 ? atPoint[static_cast<std::size_t>(t.from)] : INT32_MAX;
        if (t.to >= 0)
            key = std::min(key, atPoint[static_cast<std::size_t>(t.to)]);
        if (t.rule == StrutCross && t.target >= 0)
            key = std::min(key, ws.xrank[static_cast<std::size_t>(t.target)]);
        if (t.seg >= 0)
            ws.xrank[static_cast<std::size_t>(t.seg)] = key;
    }
}

} // namespace

bool buildSubEdges(Workspace& ws)
{
    Arrangement& arr = ws.arr;
    arr.edge.clear();
    arr.owner.clear();
    ws.xownerSeg.clear();
    computeRanks(ws);
    std::vector<std::int32_t>& pathKept = ws.xscratchC;   // per input path: 1 if a sub-edge has it
    pathKept.assign(ws.normalized.size(), 0);
    for (std::size_t p = 0; p < ws.xpiece.size(); ++p) {
        const XPieceRec& P = ws.xpiece[p];
        const std::int32_t w0 = ws.xwalkStart[p], w1 = ws.xwalkStart[p + 1];
        for (std::int32_t i = w0; i + 1 < w1; ++i) {
            const XVisit& A = ws.xvisit[static_cast<std::size_t>(i)];
            const XVisit& B = ws.xvisit[static_cast<std::size_t>(i) + 1];
            Edge e;
            e.v0 = A.vertex;
            e.v1 = B.vertex;
            e.curve = P.cls;
            e.piece = static_cast<std::int32_t>(p);
            e.b = A.out;
            e.a = B.in;
            e.key = INT32_MAX;
            e.owner = -1;
            e.dw[0] = e.dw[1] = 0;
            e.flags = 0;
            int sum[2] = {0, 0};
            std::int32_t key = INT32_MAX;
            std::int32_t last = -1;
            for (std::int32_t k = 0; k < P.owners; ++k) {
                const XOwnerRef& r = ws.xowner[static_cast<std::size_t>(P.firstOwner + k)];
                const XSeg& S = ws.xseg[static_cast<std::size_t>(r.seg)];
                Owner o;
                o.tag = S.tag;
                o.next = -1;
                o.channel = S.channel;
                o.dir = r.dir;
                o.role = S.role;
                o.nearAbove = 0;
                const std::int32_t id = static_cast<std::int32_t>(arr.owner.size());
                arr.owner.push_back(o);
                ws.xownerSeg.push_back(r.seg);
                if (last < 0)
                    e.owner = id;
                else
                    arr.owner[static_cast<std::size_t>(last)].next = id;
                last = id;
                if (S.role != Open && S.role != Strut && S.channel < 2)
                    sum[S.channel] += r.dir;
                key = std::min(key, ws.xrank[static_cast<std::size_t>(r.seg)]);
                if (S.path >= 0)
                    pathKept[static_cast<std::size_t>(S.path)] = 1;
            }
            for (int c = 0; c < 2; ++c) {
                if (sum[c] > 32767 || sum[c] < -32767) {
                    ++ws.stats.windingOverflow;
                    return false;
                }
                e.dw[c] = static_cast<std::int16_t>(sum[c]);
            }
            e.key = key;
            arr.edge.push_back(e);
        }
    }
    ws.stats.subEdges = static_cast<int>(arr.edge.size());
    // Paths that vanished under eps (every segment inside one cell): reported, not silent.
    for (std::size_t i = 0; i < ws.normalized.size(); ++i)
        if (segCount(ws.normalized[i]) > 0 && !pathKept[i])
            ++ws.stats.collapsedPaths;
    return true;
}

void cleanUpEdges(Workspace& ws)
{
    Arrangement& arr = ws.arr;
    int live = 0;
    for (Edge& e : arr.edge) {
        bool removable = e.dw[0] == 0 && e.dw[1] == 0;
        for (std::int32_t o = e.owner; removable && o >= 0; o = arr.owner[static_cast<std::size_t>(o)].next) {
            const Role r = arr.owner[static_cast<std::size_t>(o)].role;
            removable = r == Boundary || r == Strut;
        }
        if (removable) {
            e.flags = static_cast<std::uint8_t>(e.flags | EdgeRemoved);
            ++ws.stats.removedEdges;
        } else {
            ++live;
        }
    }
    ws.stats.liveEdges = live;
}

} // namespace detail
} // namespace camclip
