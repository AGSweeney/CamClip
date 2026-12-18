// CamClip v1. SPDX-License-Identifier: MIT
//
// clipOpen on the arrangement, the reference implementation (clip_ref.h).

#include "clip/clip_ref.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "arr/topology.h"
#include "camclip/measure.h"
#include "clip/clipcore.h"
#include "geom/arcmath.h"

namespace camclip {
namespace detail {

namespace {

// The fraction of arc length of the point of the segment (a, b, bulge), |bulge| <= 1, nearest to
// p, in [0, 1] (clamped). In the frame of the chord (x along it from its middle, y across it
// towards the arc), the circle's centre is at (0, -(r - h)), r = c (1 + bulge^2) / (4 |bulge|) and
// h = |bulge| c / 2, so r - h = c (1 - bulge^2) / (4 |bulge|); the point of the circle nearest to
// p is on the ray from the centre through p, at the angle psi = atan2(x, y + r - h) from the
// apex, and the fraction is 1/2 + psi / theta, theta = 4 atan |bulge|. Both arguments are taken
// times 4 |bulge| (no radius formed: no overflow for a flat arc, where psi tends to 4 |bulge| x / c,
// the chord's fraction). The projection onto the chord
// is not used: it is not the nearest point off the arc; near the ends of an arc of half a turn, where the
// arc runs across the chord, a vertex 1 eps off the arc moved its fraction by many eps.
double fractionOn(Point a, Point b, double bulge, Point p)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double c2 = dx * dx + dy * dy;
    if (!(c2 > 0.0))
        return 0.0;
    const double c = std::sqrt(c2);
    const double px = p.x - a.x, py = p.y - a.y;
    const double x = (px * dx + py * dy) / c - 0.5 * c;
    double f;
    if (bulge == 0.0) {
        f = 0.5 + x / c;
    } else {
        // A counter-clockwise arc (bulge > 0) lies on the right of a -> b.
        const double right = (px * dy - py * dx) / c;
        const double y = bulge > 0.0 ? right : -right;
        const double beta = std::fabs(bulge);
        const double psi = std::atan2(4.0 * beta * x, 4.0 * beta * y + c * (1.0 - beta * beta));
        const double theta = 4.0 * std::atan(beta);
        f = 0.5 + psi / theta;
    }
    return std::max(0.0, std::min(1.0, f));
}

double segLength(const Path& path, std::size_t j)
{
    Path s;
    s.closed = false;
    s.v.push_back(path.v[j]);
    camclip::Vertex e = path.v[(j + 1) % path.v.size()];
    e.bulge = 0.0;
    s.v.push_back(e);
    return detail::pathLength(s);   // a segment of a path in the domain may be below its floor
}

struct Part {
    std::size_t seg = 0;       // source segment of the path
    double      f0 = 0.0, f1 = 0.0;
    int         side = -1;     // Side as int, -1: not known (an empty walk)
    std::int32_t endVertex = -1;   // the arrangement vertex at its end
};

} // namespace

std::vector<ClipPiece> clipOpenRef(const Paths& paths, const Region& region, const Options& opt,
                                   ClipRefStats* stats)
{
    std::vector<ClipPiece> out;
    ClipRefStats local;
    ClipRefStats& st = stats ? *stats : local;
    if (!inDomain(region) || !inDomain(opt))
        return out;
    const Paths loops = region.paths();
    const Box regionBox = region.bounds();
    for (std::size_t pi = 0; pi < paths.size(); ++pi) {
        const Path& path = paths[pi];
        if (!inDomain(path))
            continue;
        const std::size_t n = path.v.size();
        const std::size_t segs = n < 2 ? 0 : (path.closed ? n : n - 1);
        if (segs == 0)
            continue;
        std::vector<double> len(segs), cum(segs + 1, 0.0);
        for (std::size_t j = 0; j < segs; ++j) {
            len[j] = segLength(path, j);
            cum[j + 1] = cum[j] + len[j];
        }
        if (!(cum[segs] > 0.0))
            continue;
        ++st.paths;
        const ClipFrame frame = clipFrame(regionBox, path, opt);

        // One open path per segment, so that every owner names its source segment.
        Paths segPaths(segs);
        for (std::size_t j = 0; j < segs; ++j) {
            Path& s = segPaths[j];
            s.closed = false;
            s.v.push_back(path.v[j]);
            camclip::Vertex e = path.v[(j + 1) % n];
            e.bulge = 0.0;
            s.v.push_back(e);
        }
        const std::size_t R = loops.size();
        std::vector<NodingPath> np(R + segs);
        for (std::size_t i = 0; i < R; ++i) {
            np[i].path = &loops[i];
            np[i].channel = 0;
            np[i].role = Boundary;
        }
        for (std::size_t j = 0; j < segs; ++j) {
            np[R + j].path = &segPaths[j];
            np[R + j].channel = 1;
            np[R + j].role = Open;
        }
        Workspace& ws = threadWorkspace();
        Topology& t = threadTopology();
        NodingOptions no;
        no.eps = frame.eps;
        if (node(np.data(), np.size(), no, ws) != Status::Ok) {
            ++st.failures;
            endCall(ws);
            continue;
        }
        const Arrangement& A = ws.arr;
        bool labelled = true;
        if (!A.edge.empty())
            labelled = buildFaces(ws, t) && labelPropagate(ws, t);
        if (!labelled) {
            ++st.failures;
            endCall(ws);
            continue;
        }

        // Per segment of xseg: the edges its records are on, with their directions; per edge
        // whether the region's boundary rides on it; per vertex whether a region edge reaches it.
        const std::size_t nseg = static_cast<std::size_t>(ws.xinputSegs);
        std::vector<std::vector<std::pair<std::int32_t, int>>> rides(nseg);
        std::vector<std::uint8_t> regionEdge(A.edge.size(), 0);
        std::vector<std::uint8_t> regionVertex(A.vertex.size(), 0);
        for (std::size_t e = 0; e < A.edge.size(); ++e) {
            const Edge& E = A.edge[e];
            if (E.flags & EdgeRemoved)
                continue;
            ++st.edgesRead;
            for (std::int32_t r = E.owner; r >= 0; r = A.owner[static_cast<std::size_t>(r)].next) {
                const Owner& O = A.owner[static_cast<std::size_t>(r)];
                if (O.channel == 0 && O.role == Boundary)
                    regionEdge[e] = 1;
                const std::int32_t s = ws.xownerSeg[static_cast<std::size_t>(r)];
                if (O.role == Open && s >= 0 && static_cast<std::size_t>(s) < nseg)
                    rides[static_cast<std::size_t>(s)].push_back({static_cast<std::int32_t>(e), O.dir});
            }
            if (regionEdge[e]) {
                regionVertex[static_cast<std::size_t>(E.v0)] = 1;
                regionVertex[static_cast<std::size_t>(E.v1)] = 1;
            }
        }
        // xseg index of (path, segment of the normalised path).
        std::vector<std::vector<std::int32_t>> xsegOf(segs);
        for (std::size_t s = 0; s < nseg; ++s) {
            const XSeg& X = ws.xseg[s];
            if (X.path < static_cast<std::int32_t>(R))
                continue;
            const std::size_t j = static_cast<std::size_t>(X.path) - R;
            std::vector<std::int32_t>& v = xsegOf[j];
            if (v.size() <= static_cast<std::size_t>(X.seg))
                v.resize(static_cast<std::size_t>(X.seg) + 1, -1);
            v[static_cast<std::size_t>(X.seg)] = static_cast<std::int32_t>(s);
        }

        std::vector<Part> parts;
        std::vector<std::uint8_t> used;
        std::vector<std::size_t> trail, estack;
        std::vector<std::int32_t> vstack, verts;
        for (std::size_t j = 0; j < segs; ++j) {
            const Path& N = ws.normalized[R + j];
            const std::size_t m = N.v.size() < 2 ? 0 : N.v.size() - 1;
            std::vector<double> nl(m), ncum(m + 1, 0.0);
            for (std::size_t k = 0; k < m; ++k) {
                nl[k] = segLength(N, k);
                ncum[k + 1] = ncum[k] + nl[k];
            }
            bool any = false;
            for (std::size_t k = 0; k < m; ++k) {
                const std::int32_t s = k < xsegOf[j].size() ? xsegOf[j][k] : -1;
                if (s < 0)
                    continue;
                const XSeg& X = ws.xseg[static_cast<std::size_t>(s)];
                const auto& list = rides[static_cast<std::size_t>(s)];
                if (list.empty()) {
                    ++st.emptyWalks;
                    continue;
                }
                // The walk of the segment (K11): its records, each a directed edge, form one walk
                // from the owner of its start point to the owner of its end point (not
                // always the vertices X.va and X.vb the points were welded to, a later
                // vertex can own a welded point). A walk may pass a vertex more than once (a
                // detour, or an edge run there and back), so it is found as an Euler trail of the
                // records (Hierholzer) from the one vertex with one record more leaving than
                // arriving, not by taking the first record that leaves the current vertex: that can
                // reach the end early and leave a closed part of the walk out.
                trail.clear();
                {
                    auto fromOf = [&](std::size_t q) {
                        const Edge& E = A.edge[static_cast<std::size_t>(list[q].first)];
                        return list[q].second > 0 ? E.v0 : E.v1;
                    };
                    auto toOf = [&](std::size_t q) {
                        const Edge& E = A.edge[static_cast<std::size_t>(list[q].first)];
                        return list[q].second > 0 ? E.v1 : E.v0;
                    };
                    // The start: the vertex whose records leave once more than they arrive (one
                    // such vertex, one the other way, every other balanced: a walk that is not
                    // closed, K11).
                    verts.clear();
                    for (std::size_t q = 0; q < list.size(); ++q) {
                        verts.push_back(fromOf(q));
                        verts.push_back(toOf(q));
                    }
                    std::sort(verts.begin(), verts.end());
                    verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
                    std::int32_t start = -1;
                    int starts = 0, ends = 0, others = 0;
                    for (const std::int32_t v : verts) {
                        int balance = 0;
                        for (std::size_t r = 0; r < list.size(); ++r)
                            balance += (fromOf(r) == v ? 1 : 0) - (toOf(r) == v ? 1 : 0);
                        if (balance == 1) {
                            start = v;
                            ++starts;
                        } else if (balance == -1) {
                            ++ends;
                        } else if (balance != 0) {
                            ++others;
                        }
                    }
                    const bool shape = starts == 1 && ends == 1 && others == 0;
                    if (start < 0)
                        start = X.va;
                    used.assign(list.size(), 0);
                    vstack.assign(1, start);
                    estack.assign(1, list.size());
                    while (!vstack.empty()) {
                        const std::int32_t v = vstack.back();
                        std::size_t found = list.size();
                        for (std::size_t q = 0; q < list.size(); ++q)
                            if (!used[q] && fromOf(q) == v) {
                                found = q;
                                break;
                            }
                        if (found < list.size()) {
                            used[found] = 1;
                            vstack.push_back(toOf(found));
                            estack.push_back(found);
                        } else {
                            if (estack.back() < list.size())
                                trail.push_back(estack.back());
                            vstack.pop_back();
                            estack.pop_back();
                        }
                    }
                    std::reverse(trail.begin(), trail.end());
                    const bool chained = shape && trail.size() == list.size();
                    if (!chained) {
                        ++st.brokenWalks;           // never: K11
                        if (trail.size() != list.size()) {
                            for (std::size_t q = 0; q < list.size(); ++q)
                                if (!used[q])
                                    trail.push_back(q);   // keep every record (in list order)
                        }
                    }
                }
                double tPrev = 0.0;
                std::size_t taken = 0;
                for (const std::size_t found : trail) {
                    ++taken;
                    const std::int32_t e = list[found].first;
                    const Edge& E = A.edge[static_cast<std::size_t>(e)];
                    const std::int32_t to = list[found].second > 0 ? E.v1 : E.v0;
                    const bool last = taken == list.size();
                    double tNext = last ? 1.0 : fractionOn(X.a, X.b, X.bulge, A.vertex[static_cast<std::size_t>(to)].p);
                    tNext = std::max(tNext, tPrev);
                    int side;
                    if (regionEdge[static_cast<std::size_t>(e)]) {
                        side = static_cast<int>(Side::Boundary);
                    } else {
                        const std::int32_t cyc = t.cycleOf[2 * static_cast<std::size_t>(e)];
                        side = t.label[2 * static_cast<std::size_t>(cyc)] != 0 ? static_cast<int>(Side::Inside)
                                                                                 : static_cast<int>(Side::Outside);
                    }
                    const double total = ncum[m];
                    auto orig = [&](double tt) {
                        if (k + 1 == m && tt >= 1.0)
                            return 1.0;
                        return total > 0.0 ? (ncum[k] + tt * nl[k]) / total : 0.0;
                    };
                    Part p;
                    p.seg = j;
                    p.f0 = orig(tPrev);
                    p.f1 = orig(tNext);
                    p.side = side;
                    p.endVertex = to;
                    parts.push_back(p);
                    any = true;
                    tPrev = tNext;
                }
            }
            if (!any) {
                Part p;
                p.seg = j;
                p.f0 = 0.0;
                p.f1 = 1.0;
                p.side = -1;
                parts.push_back(p);
            }
        }
        endCall(ws);

        // Parts of no known side go to their neighbour before (or after, at the start).
        for (std::size_t q = 0; q < parts.size(); ++q)
            if (parts[q].side < 0) {
                if (q > 0) {
                    parts[q].side = parts[q - 1].side;
                } else {
                    for (std::size_t r = 1; r < parts.size(); ++r)
                        if (parts[r].side >= 0) {
                            parts[q].side = parts[r].side;
                            break;
                        }
                }
                if (parts[q].side < 0)
                    parts[q].side = static_cast<int>(Side::Outside);
                if (q > 0)
                    parts[q].endVertex = -1;   // joined to the one before
            }
        // Join: same side, and not at a vertex the region's boundary reaches unless both
        // are Boundary.
        std::size_t q = 0;
        while (q < parts.size()) {
            std::size_t r = q;
            while (r + 1 < parts.size() && parts[r + 1].side == parts[q].side) {
                const std::int32_t v = parts[r].endVertex;
                const bool cut = v >= 0 && regionVertex[static_cast<std::size_t>(v)] &&
                                 parts[q].side != static_cast<int>(Side::Boundary);
                if (cut)
                    break;
                ++r;
            }
            ClipSpan sp;
            sp.seg0 = parts[q].seg;
            sp.f0 = parts[q].f0;
            sp.seg1 = parts[r].seg;
            sp.f1 = parts[r].f1;
            sp.s0 = q == 0 ? 0.0 : cum[sp.seg0] + sp.f0 * len[sp.seg0];
            sp.s1 = r + 1 == parts.size() ? cum[segs] : cum[sp.seg1] + sp.f1 * len[sp.seg1];
            sp.side = static_cast<Side>(parts[q].side);
            if (q == 0) {
                sp.seg0 = 0;
                sp.f0 = 0.0;
            }
            if (r + 1 == parts.size()) {
                sp.seg1 = segs - 1;
                sp.f1 = 1.0;
            }
            if (sp.s1 > sp.s0 || parts.size() == 1) {
                ClipPiece piece;
                piece.path = spanPath(path, sp);
                piece.side = sp.side;
                piece.source = static_cast<int>(pi);
                piece.s0 = sp.s0;
                piece.s1 = sp.s1;
                out.push_back(std::move(piece));
            }   // else a part of no length between two cuts: nothing to return
            q = r + 1;
        }
    }
    return out;
}

} // namespace detail
} // namespace camclip
