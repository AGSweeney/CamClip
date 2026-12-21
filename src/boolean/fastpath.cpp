// CamClip v1. SPDX-License-Identifier: MIT
//
// The fast path of booleans on regions. See fastpath.h.

#include "boolean/fastpath.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

#include "camclip/measure.h"
#include "camclip/query.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "core/threadstate.h"
#include "geom/arcmath.h"
#include "geom/primdist.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

namespace {

std::int32_t findRoot(std::vector<std::int32_t>& uf, std::int32_t a)
{
    while (uf[static_cast<std::size_t>(a)] != a) {
        uf[static_cast<std::size_t>(a)] = uf[static_cast<std::size_t>(uf[static_cast<std::size_t>(a)])];
        a = uf[static_cast<std::size_t>(a)];
    }
    return a;
}

} // namespace

bool mayBypass(const Region& operand, std::int32_t first, std::int32_t last, double eps)
{
    if (operand.status() == Status::Fallback)
        return false;
    if (operand.tolerance() == eps)
        return true;
    // Another eps: every loop must hold the rules at eps itself. The strict form of 3.2 holds
    // exactly when normalizePath at eps leaves the loop as it is, bit for bit (it is that rule);
    // G12 is |area| > eps * length, with the length (a sum of rounded terms) taken with a margin
    // of 2^-30 against its rounding, so that a loop near the bound enters.
    const std::vector<Contour>& c = operand.contours();
    Path out;
    for (std::int32_t i = first; i < last; ++i) {
        const Path& P = c[static_cast<std::size_t>(i)].path;
        double used = 0.0;
        if (normalizePath(P, eps, out, nullptr, &used) != Status::Ok || used != eps || out.v.size() != P.v.size())
            return false;
        for (std::size_t j = 0; j < P.v.size(); ++j)
            if (!(out.v[j].p.x == P.v[j].p.x && out.v[j].p.y == P.v[j].p.y && out.v[j].bulge == P.v[j].bulge))
                return false;
        if (!(std::fabs(c[static_cast<std::size_t>(i)].area) > eps * pathLength(P) * (1.0 + 0x1p-30)))
            return false;
    }
    return true;
}

void bypassPartition(const Region* const* operands, std::size_t count, double eps, bool none,
                     std::vector<Subtree>& subtrees, std::vector<std::uint8_t>& enters)
{
    subtrees.clear();
    enters.clear();
    std::vector<Box> boxes;
    for (std::size_t k = 0; k < count; ++k) {
        const std::vector<Contour>& c = operands[k]->contours();
        const std::size_t n = c.size();
        std::size_t i = 0;
        while (i < n) {
            std::size_t j = i + 1;
            while (j < n && c[j].depth > 0)
                ++j;
            Subtree s;
            s.operand = static_cast<std::int32_t>(k);
            s.first = static_cast<std::int32_t>(i);
            s.last = static_cast<std::int32_t>(j);
            subtrees.push_back(s);
            boxes.push_back(c[i].bounds);
            i = j;
        }
    }
    const std::size_t m = subtrees.size();
    enters.assign(m, 0);
    if (m == 0)
        return;
    // Pairs whose boxes, each grown by g, meet: the same-operand pairs join components, a pair
    // of two operands makes both enter.
    const double g = 4.0 * eps;
    std::vector<std::int32_t> uf(m);
    std::iota(uf.begin(), uf.end(), 0);
    std::vector<std::uint8_t> cross(m, 0);
    auto pair = [&](std::int32_t a, std::int32_t b) {
        const Subtree& A = subtrees[static_cast<std::size_t>(a)];
        const Subtree& B = subtrees[static_cast<std::size_t>(b)];
        if (A.operand != B.operand) {
            cross[static_cast<std::size_t>(a)] = 1;
            cross[static_cast<std::size_t>(b)] = 1;
        } else {
            const std::int32_t ra = findRoot(uf, a), rb = findRoot(uf, b);
            if (ra != rb)
                uf[static_cast<std::size_t>(ra < rb ? rb : ra)] = ra < rb ? ra : rb;
        }
        return true;
    };
    if (m < 48) {
        for (std::size_t a = 0; a < m; ++a)
            for (std::size_t b = a + 1; b < m; ++b)
                if (BoxTree::meet(BoxTree::grown(boxes[a], g), BoxTree::grown(boxes[b], g)))
                    pair(static_cast<std::int32_t>(a), static_cast<std::int32_t>(b));
    } else {
        BoxTree tree;
        tree.build(boxes);
        tree.selfJoin(g, pair);
    }
    // A subtree that may not be bypassed (item 4 of fastpath.h: a Fallback operand, or another
    // eps whose rules the subtree does not hold) enters; the closure takes in what touches it.
    for (std::size_t a = 0; a < m; ++a)
        if (none || !mayBypass(*operands[static_cast<std::size_t>(subtrees[a].operand)], subtrees[a].first, subtrees[a].last, eps))
            cross[a] = 1;
    std::vector<std::uint8_t> rootEnters(m, 0);
    for (std::size_t a = 0; a < m; ++a)
        if (cross[a])
            rootEnters[static_cast<std::size_t>(findRoot(uf, static_cast<std::int32_t>(a)))] = 1;
    for (std::size_t a = 0; a < m; ++a)
        enters[a] = rootEnters[static_cast<std::size_t>(findRoot(uf, static_cast<std::int32_t>(a)))];
}

Region withCopiedSubtrees(const Region& arrangement, const Region* const* operands,
                          const std::vector<Subtree>& copy)
{
    Region out = arrangement;
    if (copy.empty())
        return out;
    std::vector<Contour>& c = RegionAccess::contours(out);
    const std::size_t base = c.size();
    const std::vector<Contour>& arr = arrangement.contours();
    for (const Subtree& s : copy) {
        const std::vector<Contour>& src = operands[static_cast<std::size_t>(s.operand)]->contours();
        // The innermost loop of the arrangement's result that holds the subtree (fastpath.h 3):
        // its first vertex is on no loop of that result, so locate with tol 0 decides it.
        const Point p = src[static_cast<std::size_t>(s.first)].path.v[0].p;
        int parent = -1;
        int depth = -1;
        for (std::size_t i = 0; i < base; ++i) {
            const Box& b = arr[i].bounds;
            if (p.x < b.xmin || p.x > b.xmax || p.y < b.ymin || p.y > b.ymax)
                continue;
            if (arr[i].depth > depth && locateLoop(arr[i].path, p, 0.0) == Location::Inside) {
                parent = static_cast<int>(i);
                depth = arr[i].depth;
            }
        }
        const int offset = static_cast<int>(c.size()) - s.first;
        for (std::int32_t k = s.first; k < s.last; ++k) {
            Contour x = src[static_cast<std::size_t>(k)];
            x.parent = k == s.first ? parent : x.parent + offset;
            c.push_back(std::move(x));
        }
    }
    RegionAccess::finish(out);
    return out;
}

namespace {
struct SeparatedState {
    bool disabled = false;
    long count = 0;
};
SeparatedState& separatedState()
{
    return perThread<SeparatedState>();
}
} // namespace

void setSeparatedForTest(bool enabled) { separatedState().disabled = !enabled; }
bool separatedEnabled() { return !separatedState().disabled; }
long& separatedCount() { return separatedState().count; }

bool separatedOperands(const Region* const* operands, const std::uint8_t* channelOf, std::size_t count, double eps,
                       bool (*select)(const std::int32_t* w, const void* ctx), const void* ctx, Region& out)
{
    if (count < 2 || !(eps > 0.0))
        return false;
    const double gap = 8.0 * eps;
    std::size_t loops = 0;
    for (std::size_t k = 0; k < count; ++k) {
        if (channelOf[k] > 1)
            return false;
        loops += operands[k]->size();
    }
    if (loops == 0)
        return false;
    // Item 1, for every two operands whose grown boxes meet: the segments of the one with fewer
    // segments that come near the other's box go into a tree; those of the other are taken one by
    // one against it, and the first pair not apart ends the test.
    std::vector<Seg> seg;
    std::vector<Box> box;
    BoxTree tree;
    for (std::size_t i = 0; i < count; ++i)
        for (std::size_t j = i + 1; j < count; ++j) {
            const Region *ri = operands[i], *rj = operands[j];
            if (ri->empty() || rj->empty() || !BoxTree::meet(BoxTree::grown(ri->bounds(), gap), BoxTree::grown(rj->bounds(), gap)))
                continue;
            if (ri->segmentCount() > rj->segmentCount())
                std::swap(ri, rj);
            const Box Ki = BoxTree::grown(ri->bounds(), gap), Kj = BoxTree::grown(rj->bounds(), gap);
            seg.clear();
            box.clear();
            for (const Contour& c : ri->contours()) {
                if (!BoxTree::meet(BoxTree::grown(c.bounds, gap), Kj))
                    continue;
                const std::size_t m = c.path.v.size();
                for (std::size_t k = 0; k < m; ++k) {
                    const Seg s{c.path.v[k].p, c.path.v[(k + 1) % m].p, c.path.v[k].bulge};
                    const Box b = BoxTree::grown(segBounds(s.a, s.b, s.bulge), gap);
                    if (!BoxTree::meet(b, Kj))
                        continue;
                    seg.push_back(s);
                    box.push_back(b);
                }
            }
            if (seg.empty())
                continue;
            tree.build(box.data(), box.size());
            for (const Contour& c : rj->contours()) {
                if (!BoxTree::meet(BoxTree::grown(c.bounds, gap), Ki))
                    continue;
                const std::size_t m = c.path.v.size();
                for (std::size_t k = 0; k < m; ++k) {
                    const Seg s{c.path.v[k].p, c.path.v[(k + 1) % m].p, c.path.v[k].bulge};
                    const Box b = BoxTree::grown(segBounds(s.a, s.b, s.bulge), gap);
                    if (!BoxTree::meet(b, Ki))
                        continue;
                    bool apart = true;
                    tree.overlaps(b, [&](std::int32_t q) {
                        apart = distSegSeg(s, seg[static_cast<std::size_t>(q)]) > gap;
                        return apart;
                    });
                    if (!apart)
                        return false;
                }
            }
        }
    // Item 4.
    for (std::size_t k = 0; k < count; ++k)
        if (!mayBypass(*operands[k], 0, static_cast<std::int32_t>(operands[k]->size()), eps))
            return false;
    // Item 5: no operand has a vertex twice (loops that touch, or a loop through one point twice).
    // How such loops are written depends on which side the material is (two touching discs, one
    // pinched hole), so they are left to the arrangement.
    {
        std::vector<std::pair<double, double>> at;
        for (std::size_t k = 0; k < count; ++k) {
            at.clear();
            for (const Contour& c : operands[k]->contours())
                for (const Vertex& v : c.path.v)
                    at.emplace_back(v.p.x, v.p.y);
            std::sort(at.begin(), at.end());
            if (std::adjacent_find(at.begin(), at.end()) != at.end())
                return false;
        }
    }
    // Item 2: the winding of each other operand at a loop's first vertex (1 inside: the number of
    // its loops that hold the vertex is odd).
    auto inside = [](const Region& r, Point p) {
        int n = 0;
        for (const Contour& c : r.contours()) {
            const Box& b = c.bounds;
            if (p.x < b.xmin || p.x > b.xmax || p.y < b.ymin || p.y > b.ymax)
                continue;
            n += locateLoop(c.path, p, 0.0) == Location::Inside ? 1 : 0;
        }
        return (n & 1) != 0;
    };
    Paths kept;
    for (std::size_t k = 0; k < count; ++k)
        for (const Contour& c : operands[k]->contours()) {
            const Point p = c.path.v[0].p;
            std::int32_t w[2] = {0, 0};
            for (std::size_t j = 0; j < count; ++j)
                if (j != k && inside(*operands[j], p))
                    ++w[channelOf[j]];
            ++w[channelOf[k]];
            const bool left = select(w, ctx);
            --w[channelOf[k]];
            if (left != select(w, ctx))
                kept.push_back(c.path);
        }
    // Item 3.
    if (kept.empty()) {
        out = RegionAccess::assemble(kept, {}, eps);
        return out.status() == Status::Ok;
    }
    const Nesting nesting = nestLoops(kept, eps);
    for (std::size_t i = 0; i < kept.size(); ++i)
        if (nesting.crossing[i] || nesting.duplicateOf[i] >= 0)
            return false;                         // never (item 3); the general path then decides
    out = RegionAccess::assemble(kept, nesting.parent, eps);
    if (out.status() != Status::Ok)
        return false;
    // A line is stored with bulge +0.0, as the arrangement stores it (a loop turned the other way
    // has -0.0).
    for (Contour& c : RegionAccess::contours(out))
        for (Vertex& v : c.path.v)
            if (v.bulge == 0.0)
                v.bulge = 0.0;
    return true;
}

} // namespace detail
} // namespace camclip
