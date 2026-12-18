// CamClip v1. SPDX-License-Identifier: MIT
//
// tidy: a path cleaned for a controller.
//
//   1. Every arc whose sagitta is under minSagitta becomes its chord. The Hausdorff distance
//      of an arc and its chord is its sagitta (any sweep).
//   2. Short segments are absorbed. From a kept vertex v_k the walk deletes v_k+1 .. v_j while
//      the reach R of the segments from v_k to v_j stays under minLength: R bounds the distance
//      from v_k of every point of them (a line: the larger distance of its ends; an arc: the
//      distance of its start plus its length). The segment from v_j to v_j+1 (the receiving
//      segment) then starts at v_k, with its own bulge and tag. Every deleted point is within R
//      of v_k, which stays; the receiving segment is moved by the similarity about its fixed end
//      that takes v_j to v_k, which moves no point of it by more than |v_j - v_k| <= R when it is
//      a line or an arc of at most half a turn (on such an arc no point is farther from the fixed
//      end than the other end). Both ways the distance is under minLength. An arc over half a
//      turn never receives. A noisy stretch that stays inside a small disc goes as a whole,
//      however long it is along the path.
//      The last vertex of an open path (and the anchor of a closed one) is never deleted: if the
//      reach from it of the path back to the last kept vertex before it is short, that vertex is
//      deleted instead and the segment before it, a line or an arc not already moved at its
//      start, ends at the last vertex (a line moved at both ends moves no point by more than the
//      larger move). A closed path is walked from its anchor, the start of its longest segment,
//      back to it.
//      A moved arc whose sagitta is now under minSagitta becomes a line (step 1 again).
//   The two steps add: the result is within minLength + minSagitta of the input both ways.
//   Every reach is rounded upwards (a factor 1 + 2^-50 per step) and the sagitta is compared
//   with the same margin, so that the bound holds for the exact distances and lengths.
//
// Output vertices are input vertices; nothing is computed but bulges set to 0.

#include "camclip/polyline.h"

#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "core/pathops.h"
#include "geom/arcmath.h"

namespace camclip {

namespace {

constexpr double kUp = 1.0 + 0x1p-50;

bool receives(const Vertex& v)
{
    return v.bulge == 0.0 || std::fabs(v.bulge) <= 1.0;
}

// The reach of segment j from the point o: no point of the segment is farther from o.
double reach(const std::vector<Vertex>& V, std::size_t j, Point o)
{
    if (V[j].bulge == 0.0)
        return std::fmax(detail::dist(V[j].p, o), detail::dist(V[j + 1].p, o));
    return detail::dist(V[j].p, o) + detail::segLength(V[j].p, V[j + 1].p, V[j].bulge);
}

// Step 2 on an open sequence; V.front() and V.back() are kept.
std::vector<Vertex> absorbShort(const std::vector<Vertex>& V, double minLength, double minSagitta)
{
    // A moved arc has another chord and so another sagitta: under minSagitta it becomes a line
    // too, as in step 1 (its points move by the move, under minLength, and then by its sagitta,
    // under minSagitta).
    auto flatToLine = [&](Vertex& v, Point end) {
        if (v.bulge != 0.0 && detail::arcSagitta(v.p, end, v.bulge) * kUp < minSagitta)
            v.bulge = 0.0;
    };
    const std::size_t N = V.size();
    std::vector<Vertex> out;
    std::vector<std::size_t> index;
    std::vector<char> moved, endMoved;              // per output segment: start, end moved
    out.reserve(N);
    out.push_back(V[0]);
    index.push_back(0);
    moved.push_back(0);
    endMoved.push_back(0);
    std::size_t k = 0;
    while (k + 1 < N) {
        std::size_t j = k;
        double R = 0.0;
        while (j + 2 < N) {                              // V[j + 1] may be deleted
            const double R1 = std::fmax(R, reach(V, j, V[k].p)) * kUp;
            if (!(R1 < minLength))
                break;
            if (!receives(V[j + 1]) || detail::same(V[k].p, V[j + 2].p))
                break;
            R = R1;
            ++j;
        }
        if (j > k) {
            out.back().bulge = V[j].bulge;
            out.back().tag = V[j].tag;
            moved.back() = 1;
            flatToLine(out.back(), V[j + 1].p);
        } else if (k + 2 < N && out.size() >= 2) {
            // Blocked forward (the segment after it receives nothing: an arc over half a turn,
            // or one that would have no length): a short segment k is absorbed backwards. V[k]
            // goes and the segment before it, a line or an arc of at most half a turn not moved
            // at its start, ends at V[k + 1]: the similarity about its fixed start moves no
            // point of it by more than |V[k] - V[k + 1]|, and every point of segment k is within
            // its reach from V[k + 1]. A segment moved at its end once is
            // not moved there again, so its moves stay under minLength.
            const double Rb = reach(V, k, V[k + 1].p) * kUp;
            const std::size_t b = out.size() - 2;
            const Vertex& before = out[b];
            const bool ok = before.bulge == 0.0 || (std::fabs(before.bulge) <= 1.0 && !moved[b]);
            if (Rb < minLength && ok && !endMoved[b] && !detail::same(before.p, V[k + 1].p)) {
                out.pop_back();
                index.pop_back();
                moved.pop_back();
                endMoved.pop_back();
                endMoved.back() = 1;
                flatToLine(out.back(), V[k + 1].p);
            }
        }
        out.push_back(V[j + 1]);
        index.push_back(j + 1);
        moved.push_back(0);
        endMoved.push_back(0);
        k = j + 1;
    }
    // A short last stretch: the vertex before the end goes, the segment before it ends there.
    const std::size_t m = out.size();
    if (m >= 3) {
        double R = 0.0;
        for (std::size_t j = index[m - 2]; j + 1 < N; ++j)
            R = std::fmax(R, reach(V, j, V[N - 1].p)) * kUp;
        const Vertex& prev = out[m - 3];
        const bool ok = prev.bulge == 0.0 || (std::fabs(prev.bulge) <= 1.0 && !moved[m - 3]);
        if (R < minLength && ok && !endMoved[m - 3] && !detail::same(prev.p, V[N - 1].p)) {
            out.erase(out.end() - 2);
            flatToLine(out[m - 3], V[N - 1].p);
        }
    }
    return out;
}

} // namespace

// A path outside the domain (options.h), or a minLength or minSagitta outside [0, 2^250]
// gives the empty path.
Path tidy(const Path& path, double minLength, double minSagitta)
{
    if (!detail::distanceInDomain(minLength) || !detail::distanceInDomain(minSagitta) ||
        !inDomain(path))
        return Path();
    Path p = path;
    const std::size_t segs = detail::segCount(p);
    for (std::size_t k = 0; k < segs; ++k) {
        Vertex& v = p.v[k];
        if (v.bulge == 0.0)
            continue;
        const detail::Seg s = detail::segOf(p, k);
        if (detail::arcSagitta(s.a, s.b, s.bulge) * kUp < minSagitta)
            v.bulge = 0.0;
    }
    if (!(minLength > 0.0))
        return p;
    // Segments of no length go first, by their start vertex: no point moves, so the bound is
    // untouched, and no later step can be blocked by them. A path that is
    // one point throughout is returned as such (an open path as its last vertex; a loop of one
    // point is left after step 1, as a loop that would be gone).
    {
        const std::size_t n0 = p.v.size();
        std::vector<Vertex> w;
        w.reserve(n0);
        for (std::size_t k = 0; k < n0; ++k) {
            const bool hasSegment = p.closed || k + 1 < n0;
            if (hasSegment && detail::same(p.v[k].p, p.v[(k + 1) % n0].p))
                continue;
            w.push_back(p.v[k]);
        }
        if (w.size() < n0) {
            if (p.closed && w.size() < 2)
                return p;
            p.v = std::move(w);
        }
    }
    if (detail::segCount(p) < 2)
        return p;
    const std::size_t n = p.v.size();
    std::vector<Vertex> V;
    V.reserve(n + 1);
    if (p.closed) {
        std::size_t anchor = 0;
        double longest = -1.0;
        for (std::size_t k = 0; k < n; ++k) {
            const detail::Seg s = detail::segOf(p, k);
            const double l = detail::segLength(s.a, s.b, s.bulge);
            if (l > longest) {
                longest = l;
                anchor = k;
            }
        }
        for (std::size_t c = 0; c <= n; ++c)
            V.push_back(p.v[(anchor + c) % n]);
    } else {
        V = p.v;
    }
    std::vector<Vertex> out = absorbShort(V, minLength, minSagitta);
    if (p.closed) {
        out.pop_back();                                  // the anchor again
        bool arc = false;
        for (const Vertex& v : out)
            arc = arc || v.bulge != 0.0;
        if (out.size() < 2 || (out.size() == 2 && !arc))
            return p;                                    // the loop would be gone
    }
    Path result;
    result.closed = p.closed;
    result.v = std::move(out);
    return result;
}

} // namespace camclip
