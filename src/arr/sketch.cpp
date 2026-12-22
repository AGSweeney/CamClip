// CamClip v1. SPDX-License-Identifier: MIT
//
// The faces of a loose sketch (camclip/experimental/sketch.h). The strokes are noded as open paths (role Open: they
// add to no winding number), so that noding keeps every edge of the drawing. The faces are then the faces of the
// arrangement itself, not of a fill rule:
//
//   1. buildFaces traces the boundary cycles and the components (C4).
//   2. One ray down from the least vertex v_K of each component K, over every edge but the spokes at v_K. Each
//      crossing below v_K adds its direction to the cycle on the edge's left and takes it from the cycle on its right.
//      For a component L the sums are e_c - e_o, where c is the cycle of L whose face holds v_K and o is the outer
//      cycle of L (the face of L at the foot of the ray), and zero when c = o: the winding numbers of the cycles as
//      loops (Theorem 4), each counted on its own. So the ray of K gives the outer cycle of K (from its own edges: the
//      wedge of v_K that holds the direction down, or the other cycle of K that the sums name), and the inner cycles of
//      the other components that enclose K.
//   3. Each inner cycle is a face. The outer cycle of K belongs to the face of the innermost cycle that encloses K: the
//      one of a component enclosed by one cycle fewer (the cycles of the components nest, as their drawings do not
//      meet). The outer cycles of the components that nothing encloses belong to the unbounded face.
//   4. Each face is extracted on its own (extractRegion, with its number as the label), with the output check and C5.
//
// An edge with the same face on both sides (a dangling stroke, a bridge between two loops) bounds nothing and is never a
// boundary dart of the extraction. A failed check (C4, a ray through a drawing, sums that are not e_c - e_o, cycles that
// do not nest, C5, a kernel error) fails the attempt: noding at 16 eps next, then Status::Fallback and no faces.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "arr/topology.h"
#include "camclip/experimental/sketch.h"
#include "camclip/query.h"
#include "core/fpenv.h"
#include "core/threadstate.h"
#include "core/region_access.h"

namespace camclip {
namespace detail {
namespace {

bool liveEdge(const Edge& e) { return (e.flags & EdgeRemoved) == 0; }

struct SketchTestState {
    bool wholeExtraction = false;
};

bool selectFace(const std::int32_t* w, const void* ctx)
{
    return w[0] == *static_cast<const std::int32_t*>(ctx);
}

struct RaySums {
    std::vector<long long>    sum;       // per cycle
    std::vector<std::int32_t> touched;   // cycles whose sum was changed
};

// Step 2 for the component whose least vertex is v: the nonzero sums per cycle, appended to out as (cycle, sum).
// False if the ray passes through a counted primitive.
bool raySums(const Workspace& ws, Topology& t, std::int32_t v, RaySums& R,
             std::vector<std::pair<std::int32_t, long long>>& out)
{
    const Arrangement& arr = ws.arr;
    const Point y = arr.vertex[static_cast<std::size_t>(v)].p;
    t.column.clear();
    if (!t.tree.empty())
        t.tree.column(y.x, [&t](std::int32_t e) { t.column.push_back(e); });
    bool ok = true;
    for (const std::int32_t e : t.column) {
        const Edge& E = arr.edge[static_cast<std::size_t>(e)];
        if (!liveEdge(E) || t.edgeBox[static_cast<std::size_t>(e)].ymin > y.y)
            continue;
        const std::int32_t left = t.cycleOf[2 * static_cast<std::size_t>(e)];
        const std::int32_t right = t.cycleOf[2 * static_cast<std::size_t>(e) + 1];
        if (left == right)
            continue;                    // bounds nothing: its crossings cancel
        XPrim pr[3];
        const int n = topoPrims(ws, t, e, pr);
        for (int i = 0; i < n; ++i) {
            if ((i == 0 && E.v0 == v) || (i == n - 1 && E.v1 == v))
                continue;                // a spoke at v itself
            const double hb = t.jointX[2 * static_cast<std::size_t>(e)], ha = t.jointX[2 * static_cast<std::size_t>(e) + 1];
            const double vx0 = arr.vertex[static_cast<std::size_t>(E.v0)].p.x, vx1 = arr.vertex[static_cast<std::size_t>(E.v1)].p.x;
            const double h0 = i == 0 ? vx0 : i == n - 1 ? vx1 : hb;
            const double h1 = i == 0 ? hb : ha;
            int side = 0;
            const int dir = primRayCrossHint(pr[i], i == n - 1, y, h0, h1, &side);
            if (dir == 0)
                continue;
            if (side == 2) {
                ok = false;
                continue;
            }
            if (side <= 0)
                continue;                // above v
            for (const std::int32_t c : {left, right}) {
                if (R.sum[static_cast<std::size_t>(c)] == 0)
                    R.touched.push_back(c);
                R.sum[static_cast<std::size_t>(c)] += c == left ? dir : -dir;
            }
        }
    }
    for (const std::int32_t c : R.touched) {
        if (R.sum[static_cast<std::size_t>(c)] != 0)
            out.emplace_back(c, R.sum[static_cast<std::size_t>(c)]);
        R.sum[static_cast<std::size_t>(c)] = 0;
    }
    R.touched.clear();
    return ok;
}

// Steps 2 and 3: the face number of every cycle in t.label (channel 0; 0 the unbounded face, 1 .. faces the inner
// cycles in cycle order) and the inner cycles in face order. False if a check failed.
bool numberFaces(const Workspace& ws, Topology& t, std::vector<std::int32_t>& faceCycle)
{
    const Arrangement& arr = ws.arr;
    const std::size_t nc = t.cycleDart.size(), nk = t.compVertex.size();
    RaySums R;
    R.sum.assign(nc, 0);
    std::vector<std::int32_t> outer(nk, -1);
    std::vector<std::vector<std::int32_t>> enclosing(nk);
    std::vector<std::pair<std::int32_t, long long>> sums;
    for (std::size_t k = 0; k < nk; ++k) {
        const std::int32_t v = t.compVertex[k];
        sums.clear();
        if (!raySums(ws, t, v, R, sums))
            return false;
        // The sums of each component: none, or +1 and -1 on two of its cycles.
        std::sort(sums.begin(), sums.end(), [&t](const std::pair<std::int32_t, long long>& a,
                                                const std::pair<std::int32_t, long long>& b) {
            const std::int32_t ka = t.cycleComp[static_cast<std::size_t>(a.first)];
            const std::int32_t kb = t.cycleComp[static_cast<std::size_t>(b.first)];
            return ka != kb ? ka < kb : a.first < b.first;
        });
        const std::int32_t entry = downWedgeEntry(ws, v);
        if (entry < 0)
            return false;
        const std::int32_t wedge = t.cycleOf[static_cast<std::size_t>(arr.fan[static_cast<std::size_t>(entry)])];
        outer[k] = wedge;
        for (std::size_t i = 0; i < sums.size();) {
            const std::int32_t comp = t.cycleComp[static_cast<std::size_t>(sums[i].first)];
            if (i + 1 >= sums.size() || t.cycleComp[static_cast<std::size_t>(sums[i + 1].first)] != comp ||
                (i + 2 < sums.size() && t.cycleComp[static_cast<std::size_t>(sums[i + 2].first)] == comp) ||
                sums[i].second + sums[i + 1].second != 0 || (sums[i].second != 1 && sums[i].second != -1))
                return false;
            const std::int32_t a = sums[i].first, b = sums[i + 1].first;
            if (comp == static_cast<std::int32_t>(k)) {
                // The wedge of v is an inner cycle of K: the other cycle named is the outer one.
                if (a != wedge && b != wedge)
                    return false;
                outer[k] = a == wedge ? b : a;
            } else {
                enclosing[k].push_back(a);   // both: which of them is the outer cycle of its component is known
                enclosing[k].push_back(b);   // once every ray is taken
            }
            i += 2;
        }
    }
    // The inner cycles and their numbers.
    std::vector<std::uint8_t> isOuter(nc, 0);
    for (std::size_t k = 0; k < nk; ++k)
        isOuter[static_cast<std::size_t>(outer[k])] = 1;
    t.label.assign(2 * nc, 0);
    faceCycle.clear();
    for (std::size_t c = 0; c < nc; ++c)
        if (!isOuter[c]) {
            faceCycle.push_back(static_cast<std::int32_t>(c));
            t.label[2 * c] = static_cast<std::int32_t>(faceCycle.size());
        }
    // Each pair of sums of another component: its outer cycle and the inner cycle that encloses K.
    for (std::size_t k = 0; k < nk; ++k) {
        std::vector<std::int32_t>& E = enclosing[k];
        std::size_t n = 0;
        for (std::size_t i = 0; i < E.size(); i += 2) {
            const bool oa = isOuter[static_cast<std::size_t>(E[i])] != 0, ob = isOuter[static_cast<std::size_t>(E[i + 1])] != 0;
            if (oa == ob)
                return false;
            E[n++] = oa ? E[i + 1] : E[i];
        }
        E.resize(n);
    }
    for (std::size_t k = 0; k < nk; ++k) {
        const std::vector<std::int32_t>& E = enclosing[k];
        std::int32_t inner = -1;
        for (const std::int32_t c : E) {
            const std::size_t L = static_cast<std::size_t>(t.cycleComp[static_cast<std::size_t>(c)]);
            if (enclosing[L].size() + 1 == E.size()) {
                if (inner >= 0)
                    return false;        // two innermost cycles: they do not nest
                inner = c;
            } else if (enclosing[L].size() + 1 > E.size()) {
                return false;
            }
        }
        if (!E.empty() && inner < 0)
            return false;
        t.label[2 * static_cast<std::size_t>(outer[k])] = inner < 0 ? 0 : t.label[2 * static_cast<std::size_t>(inner)];
    }
    return true;
}

} // namespace

void setSketchWholeExtractionForTest(bool on) { perThread<SketchTestState>().wholeExtraction = on; }

namespace {

struct FaceOrder {
    double x, y;
    std::size_t index;
};

} // namespace
} // namespace detail

namespace experimental {
namespace {

// One pass: the faces of the strokes as they are, and their free ends.
SketchFaces facesOnce(const Paths& sketch, const Options& opt, Report* report)
{
    SketchFaces out;
    Report rep;
    if (!inDomain(opt)) {
        out.status = rep.status = Status::InvalidInput;
        if (report)
            *report = rep;
        return out;
    }
    std::vector<detail::NodingPath> np;
    np.reserve(sketch.size());
    for (const Path& p : sketch) {
        detail::NodingPath n;
        n.path = &p;
        n.channel = 0;
        n.role = detail::Open;
        np.push_back(n);
    }
    detail::Workspace& ws = detail::threadWorkspace();
    detail::Topology& t = detail::threadTopology();
    double eps0 = opt.eps;
    bool done = false;
    std::vector<std::int32_t> faceCycle;
    for (int attempt = 0; attempt < 2 && !done; ++attempt) {
        detail::NodingOptions no;
        no.eps = attempt == 0 ? opt.eps : eps0;
        no.epsScale = attempt == 0 ? 1.0 : 16.0;
        const Status st = detail::node(np.data(), np.size(), no, ws);
        if (attempt == 0)
            eps0 = ws.stats.eps;
        rep = Report();
        detail::addToReport(ws.stats, rep);
        out = SketchFaces();
        out.eps = ws.stats.eps;
        if (st == Status::InvalidInput && ws.stats.kernelErrors == 0 && ws.stats.moveDefects == 0) {
            out.status = rep.status = Status::InvalidInput;
            done = true;
            break;
        }
        if (st == Status::InvalidInput)
            continue;
        if (ws.arr.vertex.empty()) {
            done = true;
            break;
        }
        const long long kernelErrors0 = detail::xKernelErrors();
        bool ok = detail::buildFaces(ws, t) && detail::numberFaces(ws, t, faceCycle);
        const Status status = attempt == 0 ? Status::Ok : Status::Repaired;
        std::vector<Region> faces;
        if (ok && detail::perThread<detail::SketchTestState>().wholeExtraction) {
            // For the tests: each face by a selection over the whole arrangement.
            for (std::size_t f = 0; ok && f < faceCycle.size(); ++f) {
                const std::int32_t id = static_cast<std::int32_t>(f + 1);
                Region r;
                ok = detail::extractRegion(ws, t, detail::selectFace, &id, status, r);
                if (ok && !r.empty())
                    faces.push_back(std::move(r));
            }
        } else if (ok) {
            // Each face from its own darts and cycles (in increasing order, by a counting sort on the face number),
            // so that the extraction of all faces is linear in the arrangement.
            const std::size_t nf = faceCycle.size(), nc = t.cycleDart.size(), ne = ws.arr.edge.size();
            std::vector<std::int32_t> dartStart(nf + 2, 0), cycleStart(nf + 2, 0);
            for (std::size_t d = 0; d < 2 * ne; ++d)
                if (detail::liveEdge(ws.arr.edge[d / 2]))
                    ++dartStart[static_cast<std::size_t>(t.label[2 * static_cast<std::size_t>(t.cycleOf[d])]) + 1];
            for (std::size_t c = 0; c < nc; ++c)
                ++cycleStart[static_cast<std::size_t>(t.label[2 * c]) + 1];
            for (std::size_t f = 0; f <= nf; ++f) {
                dartStart[f + 1] += dartStart[f];
                cycleStart[f + 1] += cycleStart[f];
            }
            std::vector<std::int32_t> darts(static_cast<std::size_t>(dartStart[nf + 1])),
                cycles(static_cast<std::size_t>(cycleStart[nf + 1]));
            {
                std::vector<std::int32_t> at(dartStart.begin(), dartStart.end() - 1), atc(cycleStart.begin(), cycleStart.end() - 1);
                for (std::size_t d = 0; d < 2 * ne; ++d)
                    if (detail::liveEdge(ws.arr.edge[d / 2]))
                        darts[static_cast<std::size_t>(at[static_cast<std::size_t>(t.label[2 * static_cast<std::size_t>(t.cycleOf[d])])]++)] =
                            static_cast<std::int32_t>(d);
                for (std::size_t c = 0; c < nc; ++c)
                    cycles[static_cast<std::size_t>(atc[static_cast<std::size_t>(t.label[2 * c])]++)] = static_cast<std::int32_t>(c);
            }
            std::vector<std::uint8_t> sel(nc, 0);
            detail::prepareExtractSubsets(ws);
            for (std::size_t f = 1; ok && f <= nf; ++f) {
                for (std::int32_t i = cycleStart[f]; i < cycleStart[f + 1]; ++i)
                    sel[static_cast<std::size_t>(cycles[static_cast<std::size_t>(i)])] = 1;
                const detail::ExtractSubset sub{sel.data(), darts.data() + dartStart[f],
                                                static_cast<std::size_t>(dartStart[f + 1] - dartStart[f])};
                Region r;
                ok = detail::extractRegion(ws, t, nullptr, nullptr, status, r, &sub);
                for (std::int32_t i = cycleStart[f]; i < cycleStart[f + 1]; ++i)
                    sel[static_cast<std::size_t>(cycles[static_cast<std::size_t>(i)])] = 0;
                if (ok && !r.empty())
                    faces.push_back(std::move(r));
            }
        }
        if (ok && detail::xKernelErrors() != kernelErrors0)
            ok = false;
        if (!ok)
            continue;
        // The faces in the order of the least point of their outer loops.
        std::vector<detail::FaceOrder> order;
        order.reserve(faces.size());
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const Box b = faces[i].bounds();
            order.push_back({b.xmin, b.ymin, i});
        }
        std::sort(order.begin(), order.end(), [](const detail::FaceOrder& a, const detail::FaceOrder& b) {
            return a.x != b.x ? a.x < b.x : a.y != b.y ? a.y < b.y : a.index < b.index;
        });
        out.faces.reserve(faces.size());
        for (const detail::FaceOrder& o : order)
            out.faces.push_back(std::move(faces[o.index]));
        const detail::Arrangement& arr = ws.arr;
        for (std::size_t v = 0; v + 1 < arr.fanStart.size(); ++v)
            if (arr.fanStart[v + 1] - arr.fanStart[v] == 1) {
                const detail::Vertex& V = arr.vertex[v];
                out.freeEnds.push_back(V.orig >= 0 ? arr.original[static_cast<std::size_t>(V.orig)]
                                                   : Point{V.p.x + arr.origin.x, V.p.y + arr.origin.y});
            }
        std::sort(out.freeEnds.begin(), out.freeEnds.end(),
                  [](Point a, Point b) { return a.x != b.x ? a.x < b.x : a.y < b.y; });
        out.status = rep.status = status;
        rep.attempt = attempt == 0 ? 0 : 2;
        rep.droppedSlivers += t.stats.droppedSlivers;
        done = true;
    }
    if (!done) {
        out = SketchFaces();
        out.eps = eps0;
        out.status = rep.status = Status::Fallback;
        rep.attempt = 3;
    }
    if (report)
        *report = rep;
    if (t.bytes() > detail::workspaceLimit)
        t.release();
    detail::endCall(ws);
    return out;
}

// The stroke and the end of it that a free end is: an end of an open path at that point, the nearest within 2 eps if
// none is exactly there. end: 0 the start, 1 the end. False if none.
bool strokeOfEnd(const Paths& sketch, Point p, double eps, std::size_t& path, int& end)
{
    double best = 2 * eps;
    bool found = false;
    for (std::size_t i = 0; i < sketch.size(); ++i) {
        const Path& P = sketch[i];
        if (P.closed || P.v.size() < 2)
            continue;
        for (int e = 0; e < 2; ++e) {
            const Point q = e == 0 ? P.v.front().p : P.v.back().p;
            const double d = std::hypot(q.x - p.x, q.y - p.y);
            if (d <= best && (!found || d < best)) {
                best = d;
                path = i;
                end = e;
                found = true;
                if (d == 0)
                    return true;
            }
        }
    }
    return found;
}

struct FreeEnd {
    Point       p;
    std::size_t path = 0;
    int         end = 0;
    bool        known = false;
    bool        used = false;
};

} // namespace

SketchFaces sketchFaces(const Paths& sketch, const SketchOptions& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    Options base;
    base.eps = opt.eps;
    if (!(opt.snap >= 0.0 && opt.snap <= std::ldexp(1.0, 250))) {
        SketchFaces out;
        out.status = Status::InvalidInput;
        if (report) {
            *report = Report();
            report->status = Status::InvalidInput;
        }
        return out;
    }
    SketchFaces first = facesOnce(sketch, base, report);
    if (opt.snap == 0.0 || first.freeEnds.empty() || (first.status != Status::Ok && first.status != Status::Repaired))
        return first;
    // The free ends and their strokes.
    std::vector<FreeEnd> ends;
    for (const Point p : first.freeEnds) {
        FreeEnd f;
        f.p = p;
        f.known = strokeOfEnd(sketch, p, first.eps, f.path, f.end);
        ends.push_back(f);
    }
    // Pairs of free ends within snap, nearest first (a sweep over x: the ends are ordered by x), each end once. The two
    // ends of one line are not a pair: they would close nothing.
    struct Pair {
        double d;
        std::size_t a, b;
    };
    std::vector<Pair> pairs;
    for (std::size_t i = 0; i < ends.size(); ++i)
        for (std::size_t j = i + 1; j < ends.size() && ends[j].p.x - ends[i].p.x <= opt.snap; ++j) {
            const double d = std::hypot(ends[j].p.x - ends[i].p.x, ends[j].p.y - ends[i].p.y);
            if (d > opt.snap || d == 0.0)
                continue;
            if (ends[i].known && ends[j].known && ends[i].path == ends[j].path && sketch[ends[i].path].v.size() == 2 &&
                sketch[ends[i].path].v[0].bulge == 0.0)
                continue;
            pairs.push_back({d, i, j});
        }
    std::sort(pairs.begin(), pairs.end(), [](const Pair& x, const Pair& y) {
        return x.d != y.d ? x.d < y.d : x.a != y.a ? x.a < y.a : x.b < y.b;
    });
    Paths closures;
    auto addLine = [&closures](Point a, Point b) {
        Path l;
        l.v.push_back(Vertex{a, 0.0, Tag()});
        l.v.push_back(Vertex{b, 0.0, Tag()});
        closures.push_back(l);
    };
    for (const Pair& q : pairs)
        if (!ends[q.a].used && !ends[q.b].used) {
            ends[q.a].used = ends[q.b].used = true;
            addLine(ends[q.a].p, ends[q.b].p);
        }
    // Each end left free to the nearest point of a stroke within snap: its own stroke without the segment it ends.
    const Locator index(sketch);
    for (FreeEnd& f : ends) {
        if (f.used)
            continue;
        Nearest best;
        best.distance = opt.snap;
        bool found = false;
        for (const int i : index.pathsWithin(f.p, opt.snap)) {
            const Path& P = sketch[static_cast<std::size_t>(i)];
            Nearest n;
            if (f.known && static_cast<std::size_t>(i) == f.path) {
                if (P.v.size() < 3)
                    continue;
                Path rest;
                rest.v.assign(f.end == 0 ? P.v.begin() + 1 : P.v.begin(), f.end == 0 ? P.v.end() : P.v.end() - 1);
                n = nearest(rest, f.p);
            } else {
                n = nearest(P, f.p);
            }
            if (n.distance > first.eps && n.distance <= best.distance && (!found || n.distance < best.distance)) {
                best = n;
                found = true;
            }
        }
        if (found) {
            f.used = true;
            addLine(f.p, best.point);
        }
    }
    if (closures.empty())
        return first;
    Paths all = sketch;
    all.insert(all.end(), closures.begin(), closures.end());
    SketchFaces out = facesOnce(all, base, report);
    out.closures = std::move(closures);
    return out;
}

int faceAt(const SketchFaces& sketch, Point p)
{
    const detail::ExtendedPrecision precision;
    for (std::size_t i = 0; i < sketch.faces.size(); ++i) {
        const Box b = sketch.faces[i].bounds();
        if (p.x < b.xmin || p.x > b.xmax || p.y < b.ymin || p.y > b.ymax)
            continue;
        if (locate(sketch.faces[i], p, 0.0) == Location::Inside)
            return static_cast<int>(i);
    }
    return -1;
}

} // namespace experimental
} // namespace camclip
