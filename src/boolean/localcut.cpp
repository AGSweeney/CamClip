// CamClip v1. SPDX-License-Identifier: MIT
//
// The local difference. See localcut.h.

#include "boolean/localcut.h"

#include <algorithm>
#include <utility>

#include "camclip/query.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "core/threadstate.h"
#include "geom/arcmath.h"
#include "index/boxtree.h"

namespace camclip {
namespace detail {

namespace {

// Under this many segments staying out, the sorting is not worth it.
constexpr std::size_t kLeastKept = 12;

struct LocalCutTestState {
    bool disabled = false;
    LocalCutCounts counts;
};

LocalCutTestState& testState()
{
    return perThread<LocalCutTestState>();
}

bool holds(const Contour& loop, Point p)
{
    const Box& b = loop.bounds;
    return p.x >= b.xmin && p.x <= b.xmax && p.y >= b.ymin && p.y <= b.ymax &&
           locateLoop(loop.path, p, 0.0) == Location::Inside;
}

} // namespace

void setLocalCutForTest(bool enabled) { testState().disabled = !enabled; }
bool localCutEnabled() { return !testState().disabled; }
LocalCutCounts& localCutCounts() { return testState().counts; }

void planLocalCut(const Region& subject, const Region& clip, const std::vector<Subtree>& subtrees,
                  const std::vector<std::uint8_t>& enters, double eps, LocalCut& plan)
{
    plan = LocalCut();
    if (subject.status() == Status::Fallback)
        return;
    const std::vector<Contour>& c = subject.contours();
    const std::size_t n = c.size();
    plan.kind.assign(n, LocalOther);
    Box K;
    std::vector<std::int32_t> loops;             // of the entering subtrees
    std::size_t segments = 0;
    for (std::size_t s = 0; s < subtrees.size(); ++s) {
        if (!enters[s])
            continue;
        const Subtree& T = subtrees[s];
        if (T.operand == 1) {
            extendBox(K, clip.contours()[static_cast<std::size_t>(T.first)].bounds);
            continue;
        }
        for (std::int32_t i = T.first; i < T.last; ++i) {
            loops.push_back(i);
            segments += c[static_cast<std::size_t>(i)].path.v.size();
        }
    }
    if (K.empty() || segments < kLeastKept)
        return;
    const double grow = 32.0 * eps;
    const Box near = BoxTree::grown(K, grow);

    // The boxes of the segments, loop by loop.
    std::vector<std::size_t> at(n + 1, 0);
    std::vector<Box> box;
    box.reserve(segments);
    for (std::size_t i = 0, l = 0; i < n; ++i) {
        at[i] = box.size();
        if (l < loops.size() && loops[l] == static_cast<std::int32_t>(i)) {
            ++l;
            const std::vector<Vertex>& v = c[i].path.v;
            for (std::size_t j = 0; j < v.size(); ++j)
                box.push_back(segBounds(v[j].p, v[j + 1 < v.size() ? j + 1 : 0].p, v[j].bulge));
        }
    }
    at[n] = box.size();

    std::vector<std::int32_t> work;              // entering loops whose neighbours are to be found
    auto enter = [&](std::int32_t i) {
        if (plan.kind[static_cast<std::size_t>(i)] != LocalEnters) {
            plan.kind[static_cast<std::size_t>(i)] = LocalEnters;
            work.push_back(i);
        }
    };
    const Point mid{K.xmin + 0.5 * (K.xmax - K.xmin), K.ymin + 0.5 * (K.ymax - K.ymin)};
    for (const std::int32_t i : loops) {
        const std::size_t k = static_cast<std::size_t>(i);
        bool in = false;
        if (BoxTree::meet(c[k].bounds, near))
            for (std::size_t j = at[k]; !in && j < at[k + 1]; ++j)
                in = BoxTree::meet(box[j], near);
        if (in || !mayBypass(subject, i, i + 1, eps))
            enter(i);
        else
            plan.kind[k] = holds(c[k], mid) ? LocalEncloses : LocalFar;
    }

    // The fixpoint of (a), (b) and (c).
    std::vector<std::size_t> mine, other;
    auto close = [&](std::size_t e, std::size_t f) {
        const Box be = BoxTree::grown(c[e].bounds, grow), bf = BoxTree::grown(c[f].bounds, grow);
        if (!BoxTree::meet(be, c[f].bounds))
            return false;
        mine.clear();
        for (std::size_t j = at[e]; j < at[e + 1]; ++j)
            if (BoxTree::meet(box[j], bf))
                mine.push_back(j);
        if (mine.empty())
            return false;
        other.clear();
        for (std::size_t j = at[f]; j < at[f + 1]; ++j)
            if (BoxTree::meet(box[j], be))
                other.push_back(j);
        for (const std::size_t a : mine) {
            const Box ga = BoxTree::grown(box[a], grow);
            for (const std::size_t b : other)
                if (BoxTree::meet(ga, box[b]))
                    return true;
        }
        return false;
    };
    while (!work.empty()) {
        const std::int32_t e = work.back();
        work.pop_back();
        const std::size_t k = static_cast<std::size_t>(e);
        for (std::int32_t p = c[k].parent; p >= 0; p = c[static_cast<std::size_t>(p)].parent)
            if (plan.kind[static_cast<std::size_t>(p)] != LocalEncloses)
                enter(p);                                            // (a)
        for (const std::int32_t f : loops) {
            const std::size_t m = static_cast<std::size_t>(f);
            if (plan.kind[m] == LocalEnters)
                continue;
            bool in = false;
            if (plan.kind[m] == LocalEncloses) {                     // (b)
                std::int32_t p = c[k].parent;
                while (p >= 0 && p != f)
                    p = c[static_cast<std::size_t>(p)].parent;
                in = p != f;
            }
            if (in || close(k, m))                                   // (c)
                enter(f);
        }
    }

    std::size_t kept = 0;
    Box E = K;
    for (const std::int32_t i : loops) {
        const std::size_t k = static_cast<std::size_t>(i);
        if (plan.kind[k] == LocalEnters) {
            extendBox(E, c[k].bounds);
            continue;
        }
        kept += c[k].path.v.size();
        ++plan.kept;
        if (plan.kind[k] == LocalEncloses &&
            (plan.innermost < 0 || c[k].depth > c[static_cast<std::size_t>(plan.innermost)].depth))
            plan.innermost = i;
    }
    if (kept < kLeastKept)
        return;
    if (plan.innermost >= 0 && c[static_cast<std::size_t>(plan.innermost)].depth % 2 == 0) {
        // An eighth of the size away where the box of I has the room; I itself is more than
        // 32 eps - eps / 16 from everything inside it, and so is its box.
        const Box& B = c[static_cast<std::size_t>(plan.innermost)].bounds;
        const double m = std::max(16.0 * eps, 0.125 * std::max(E.xmax - E.xmin, E.ymax - E.ymin));
        const double x0 = std::max(E.xmin - m, B.xmin), x1 = std::min(E.xmax + m, B.xmax);
        const double y0 = std::max(E.ymin - m, B.ymin), y1 = std::min(E.ymax + m, B.ymax);
        if (!(E.xmin - x0 >= 8.0 * eps && x1 - E.xmax >= 8.0 * eps && E.ymin - y0 >= 8.0 * eps && y1 - E.ymax >= 8.0 * eps))
            return;
        plan.standIn = true;
        plan.frame.closed = true;
        plan.frame.v.resize(4);
        plan.frame.v[0].p = Point{x0, y0};
        plan.frame.v[1].p = Point{x1, y0};
        plan.frame.v[2].p = Point{x1, y1};
        plan.frame.v[3].p = Point{x0, y1};
    }
    plan.active = true;
}

bool assembleLocalCut(const Region& arrangement, const Region& subject, const std::vector<Subtree>& copied,
                      const LocalCut& plan, Region& out)
{
    out = arrangement;
    std::vector<Contour>& r = RegionAccess::contours(out);
    const std::vector<Contour>& c = subject.contours();
    if (plan.standIn) {
        // The one loop at the top level, its box that of the frame, bit for bit.
        if (r.empty() || r[0].path.v.size() != 4)
            return false;
        for (std::size_t i = 1; i < r.size(); ++i)
            if (r[i].depth == 0)
                return false;
        const Box& b = r[0].bounds;
        if (!(b.xmin == plan.frame.v[0].p.x && b.ymin == plan.frame.v[0].p.y && b.xmax == plan.frame.v[2].p.x &&
              b.ymax == plan.frame.v[2].p.y))
            return false;
        r.erase(r.begin());
        for (Contour& x : r)
            --x.parent;
    }
    const std::size_t base = r.size();
    std::vector<std::uint8_t> hole;              // per loop: whether it was a hole where it comes from
    for (const Contour& x : r)
        hole.push_back(x.isHole() ? 1 : 0);
    std::vector<int> place(c.size(), -1);
    auto add = [&](std::size_t i, int parent) {
        Contour x = c[i];
        x.parent = parent;
        hole.push_back(x.isHole() ? 1 : 0);
        place[i] = static_cast<int>(r.size());
        r.push_back(std::move(x));
    };
    for (std::size_t i = 0; i < c.size(); ++i)   // the chain, from the top down
        if (plan.kind[i] == LocalEncloses)
            add(i, c[i].parent < 0 ? -1 : place[static_cast<std::size_t>(c[i].parent)]);
    const int inner = plan.innermost < 0 ? -1 : place[static_cast<std::size_t>(plan.innermost)];
    for (std::size_t i = 0; i < base; ++i)
        if (r[i].parent < 0)
            r[i].parent = inner;
    auto innermostHolding = [&](const Contour& loop, int otherwise) {
        int parent = otherwise, depth = -1;
        for (std::size_t i = 0; i < base; ++i)
            if (r[i].depth > depth && holds(r[i], loop.path.v[0].p)) {
                parent = static_cast<int>(i);
                depth = r[i].depth;
            }
        return parent;
    };
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (plan.kind[i] != LocalFar)
            continue;
        const std::int32_t p = c[i].parent;
        const std::uint8_t above = p < 0 ? static_cast<std::uint8_t>(LocalOther) : plan.kind[static_cast<std::size_t>(p)];
        if (above == LocalFar || (above == LocalEncloses && p != plan.innermost))
            add(i, place[static_cast<std::size_t>(p)]);
        else
            add(i, innermostHolding(c[i], p < 0 ? -1 : inner));   // an entering parent is inside I
    }
    for (const Subtree& s : copied)
        for (std::int32_t i = s.first; i < s.last; ++i) {
            const std::size_t k = static_cast<std::size_t>(i);
            add(k, i == s.first ? innermostHolding(c[k], -1) : place[static_cast<std::size_t>(c[k].parent)]);
        }
    // Item 4: every loop on its side.
    for (std::size_t i = 0; i < r.size(); ++i) {
        int depth = 0;
        for (int p = r[i].parent; p >= 0; p = r[static_cast<std::size_t>(p)].parent)
            ++depth;
        if ((depth & 1) != hole[i])
            return false;
    }
    RegionAccess::finish(out);
    return out.status() != Status::InvalidInput;
}

} // namespace detail
} // namespace camclip
