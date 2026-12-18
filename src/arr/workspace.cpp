// CamClip v1. SPDX-License-Identifier: MIT

#include "arr/workspace.h"

#include <algorithm>
#include <cmath>

#include "geom/arcmath.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

template <class T> std::size_t capacityBytes(const std::vector<T>& v)
{
    return v.capacity() * sizeof(T);
}

template <class T> void freeVector(std::vector<T>& v)
{
    std::vector<T>().swap(v);
}

inline std::uint64_t mix(std::uint64_t x)
{
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

const double kCellLimit = 4.0e18;        // |cell index| below 2^62

} // namespace

// ---- WeldGrid

void WeldGrid::reset(double cell, std::size_t expected)
{
    m_cell = cell;
    m_inv = 1.0 / cell;                  // cell is a power of two: exact
    std::size_t size = 64;
    while (size < 2 * expected + 16)
        size *= 2;
    m_slot.assign(size, Slot());
    m_bits.assign(size / 64, 0);
    m_next.clear();
    m_used = 0;
}

void WeldGrid::clear()
{
    for (Slot& s : m_slot)
        s = Slot();
    std::fill(m_bits.begin(), m_bits.end(), 0);
    m_next.clear();
    m_used = 0;
}

void WeldGrid::rebuildBits()
{
    m_bits.assign(m_slot.size() / 64, 0);
    for (std::size_t i = 0; i < m_slot.size(); ++i)
        if (m_slot[i].head >= 0)
            m_bits[i >> 6] |= std::uint64_t(1) << (i & 63);
}

std::int64_t WeldGrid::cellOf(double v) const
{
    double q = std::floor(v * m_inv);
    if (q > kCellLimit)
        q = kCellLimit;
    if (q < -kCellLimit)
        q = -kCellLimit;
    return static_cast<std::int64_t>(q);
}

std::size_t WeldGrid::slotOf(std::int64_t cx, std::int64_t cy) const
{
    const std::uint64_t h = mix(static_cast<std::uint64_t>(cx) * 0x9e3779b97f4a7c15ULL ^
                                mix(static_cast<std::uint64_t>(cy)));
    return static_cast<std::size_t>(h) & (m_slot.size() - 1);
}

std::int32_t WeldGrid::headOf(std::int64_t cx, std::int64_t cy) const
{
    if (m_slot.empty())
        return -1;
    std::size_t i = slotOf(cx, cy);
    if (!occupied(i))
        return -1;                       // the home slot is empty: no such cell
    const std::size_t mask = m_slot.size() - 1;
    for (;;) {
        const Slot& s = m_slot[i];
        if (s.head < 0)
            return -1;
        if (s.cx == cx && s.cy == cy)
            return s.head;
        i = (i + 1) & mask;
    }
}

void WeldGrid::near(const std::vector<Vertex>& vertex, Point p, double radius, std::int32_t self,
                    std::vector<std::int32_t>& out) const
{
    if (!finite(p) || m_slot.empty())
        return;
    const double reach = radius + std::ldexp(m_cell, -8);
    const std::int64_t x0 = cellOf(p.x - reach), x1 = cellOf(p.x + reach);
    const std::int64_t y0 = cellOf(p.y - reach), y1 = cellOf(p.y + reach);
    const double r = reach / m_cell;
    // p in cell units, for skipping the cells that lie wholly beyond the reach: a cell is
    // skipped when the distance from p to its square, in cell units, exceeds r by more than the
    // rounding of these few operations (2^-20 of r + 2); every vertex the test below would
    // accept lies in a cell that is visited.
    const double ux0 = p.x * m_inv, uy0 = p.y * m_inv;
    const double slack = r * 0x1p-20 + 2.0;
    // Beyond 2^50 cells from the frame's origin the cell numbers are not exact doubles: no skip.
    const double limit = std::fabs(ux0) < 0x1p50 && std::fabs(uy0) < 0x1p50 ? (r + slack) * (r + slack) : HUGE_VAL;
    for (std::int64_t cx = x0; cx <= x1; ++cx) {
        const double gx0 = static_cast<double>(cx), gx = ux0 < gx0 ? gx0 - ux0 : (ux0 > gx0 + 1.0 ? ux0 - gx0 - 1.0 : 0.0);
        for (std::int64_t cy = y0; cy <= y1; ++cy) {
            const double gy0 = static_cast<double>(cy), gy = uy0 < gy0 ? gy0 - uy0 : (uy0 > gy0 + 1.0 ? uy0 - gy0 - 1.0 : 0.0);
            if (gx * gx + gy * gy > limit)
                continue;
            for (std::int32_t v = headOf(cx, cy); v >= 0; v = m_next[static_cast<std::size_t>(v)]) {
                if (v == self)
                    continue;
                const Point w = vertex[static_cast<std::size_t>(v)].p;
                const double ux = (w.x - p.x) / m_cell, uy = (w.y - p.y) / m_cell;
                if (ux * ux + uy * uy <= r * r)
                    out.push_back(v);
            }
        }
    }
}

std::int32_t WeldGrid::at(const std::vector<Vertex>& vertex, Point p) const
{
    if (!finite(p) || m_slot.empty())
        return -1;
    for (std::int32_t v = headOf(cellOf(p.x), cellOf(p.y)); v >= 0; v = m_next[static_cast<std::size_t>(v)]) {
        const Point w = vertex[static_cast<std::size_t>(v)].p;
        if (w.x == p.x && w.y == p.y)
            return v;
    }
    return -1;
}

void WeldGrid::grow()
{
    // The two tables alternate, so that a warm workspace reuses the capacity of both.
    std::vector<Slot>& old = m_spare;
    old.swap(m_slot);
    m_slot.assign(old.size() * 2, Slot());
    const std::size_t mask = m_slot.size() - 1;
    for (const Slot& s : old) {
        if (s.head < 0)
            continue;
        std::size_t i = slotOf(s.cx, s.cy);
        while (m_slot[i].head >= 0)
            i = (i + 1) & mask;
        m_slot[i] = s;
    }
    rebuildBits();
}

void WeldGrid::insert(const std::vector<Vertex>& vertex, std::int32_t id)
{
    if (m_slot.empty()) {
        m_slot.assign(64, Slot());
        m_bits.assign(1, 0);
    }
    if (m_next.size() <= static_cast<std::size_t>(id))
        m_next.resize(static_cast<std::size_t>(id) + 1, -1);
    const Point p = vertex[static_cast<std::size_t>(id)].p;
    if (!finite(p))
        return;
    if (2 * (m_used + 1) > m_slot.size())
        grow();
    const std::int64_t cx = cellOf(p.x), cy = cellOf(p.y);
    const std::size_t mask = m_slot.size() - 1;
    std::size_t i = slotOf(cx, cy);
    for (;;) {
        Slot& s = m_slot[i];
        if (s.head < 0) {
            s.cx = cx;
            s.cy = cy;
            s.head = id;
            m_bits[i >> 6] |= std::uint64_t(1) << (i & 63);
            m_next[static_cast<std::size_t>(id)] = -1;
            ++m_used;
            return;
        }
        if (s.cx == cx && s.cy == cy) {
            m_next[static_cast<std::size_t>(id)] = s.head;
            s.head = id;
            return;
        }
        i = (i + 1) & mask;
    }
}

std::size_t WeldGrid::bytes() const
{
    return capacityBytes(m_slot) + capacityBytes(m_spare) + capacityBytes(m_next) + capacityBytes(m_bits);
}

void WeldGrid::release()
{
    freeVector(m_slot);
    freeVector(m_spare);
    freeVector(m_next);
    freeVector(m_bits);
    m_used = 0;
}

// ---- The scratch of the moves

void XMoveScratch::clear()
{
    adjStart.clear();
    adj.clear();
    segEdgeStart.clear();
    segEdge.clear();
    segEdgeDir.clear();
    order.clear();
    vStamp.clear();
    vBest.clear();
    vPar.clear();
    vDist.clear();
    queue.clear();
    eStamp.clear();
    eInside.clear();
    heap.clear();
    path.clear();
    pathDir.clear();
    recs.clear();
    segs.clear();
    dirs.clear();
    chain.clear();
    chainExt.clear();
    chainDir.clear();
    chainExtDir.clear();
    recWant.clear();
    recHave.clear();
    regions.clear();
    regionBoxes.clear();
    regionIds.clear();
    segRegion.clear();
    cacheTag.clear();
    cacheVal.clear();
    primAt.clear();
    primN.clear();
    prims.clear();
}

std::size_t XMoveScratch::bytes() const
{
    return capacityBytes(adjStart) + capacityBytes(adj) + capacityBytes(segEdgeStart) + capacityBytes(segEdge) +
           capacityBytes(segEdgeDir) + capacityBytes(order) + capacityBytes(vStamp) + capacityBytes(vBest) +
           capacityBytes(vPar) + capacityBytes(vDist) + capacityBytes(queue) + capacityBytes(eStamp) +
           capacityBytes(eInside) + capacityBytes(heap) + capacityBytes(path) + capacityBytes(pathDir) +
           capacityBytes(recs) + capacityBytes(segs) + capacityBytes(dirs) + capacityBytes(chain) +
           capacityBytes(chainExt) + capacityBytes(chainDir) + capacityBytes(chainExtDir) + capacityBytes(recWant) +
           capacityBytes(recHave) + capacityBytes(regions) +
           capacityBytes(regionBoxes) + capacityBytes(regionIds) + capacityBytes(segRegion) + capacityBytes(cacheTag) +
           capacityBytes(cacheVal) + capacityBytes(primAt) + capacityBytes(primN) + capacityBytes(prims);
}

void XMoveScratch::release()
{
    freeVector(adjStart);
    freeVector(adj);
    freeVector(segEdgeStart);
    freeVector(segEdge);
    freeVector(segEdgeDir);
    freeVector(order);
    freeVector(vStamp);
    freeVector(vBest);
    freeVector(vPar);
    freeVector(vDist);
    freeVector(queue);
    freeVector(eStamp);
    freeVector(eInside);
    freeVector(heap);
    freeVector(path);
    freeVector(pathDir);
    freeVector(recs);
    freeVector(segs);
    freeVector(dirs);
    freeVector(chain);
    freeVector(chainExt);
    freeVector(chainDir);
    freeVector(chainExtDir);
    freeVector(recWant);
    freeVector(recHave);
    freeVector(regions);
    freeVector(regionBoxes);
    freeVector(regionIds);
    freeVector(segRegion);
    freeVector(cacheTag);
    freeVector(cacheVal);
    freeVector(primAt);
    freeVector(primN);
    freeVector(prims);
}

// ---- Workspace

void Workspace::clear()
{
    arr.eps = 0.0;
    arr.origin = Point();
    arr.original.clear();
    arr.vertex.clear();
    arr.curve.clear();
    arr.owner.clear();
    arr.edge.clear();
    arr.fanStart.clear();
    arr.fan.clear();
    arr.face.clear();
    arr.wind.clear();
    arr.mark.clear();
    // The paths go to the pool with their capacity (clearing the vector would free them).
    while (!normalized.empty()) {
        normalized.back().v.clear();
        pathPool.push_back(std::move(normalized.back()));
        normalized.pop_back();
    }
    grid.clear();
    nearGrid.clear();
    normSplit.clear();
    normKept.clear();
    inputChannel.clear();
    inputRole.clear();
    firstPathVertex.clear();
    pathVertex.clear();
    nearList.clear();
    scratchP.clear();
    xpoint.clear();
    xpointOfRow.clear();
    xseg.clear();
    xstrut.clear();
    xclass.clear();
    xclassSeg.clear();
    xpiece.clear();
    xowner.clear();
    xstar.clear();
    xpairs.clear();
    xbox.clear();
    xscratchA.clear();
    xscratchB.clear();
    xscratchC.clear();
    xscratchPairs.clear();
    xcopyOf.clear();
    xpairCount.clear();
    xpairSorted.clear();
    xnearStart.clear();
    xnear.clear();
    xstarStart.clear();
    xstarAt.clear();
    xvisit.clear();
    xwalkStart.clear();
    xrank.clear();
    xruns.clear();
    xvbox.clear();
    fanScratch.clear();
    xownerSeg.clear();
    xmove.clear();
    xmv.clear();
    xtree.clear();
    xvtree.clear();
    xinputSegs = 0;
    stats = NodingStats();
}

std::size_t Workspace::bytes() const
{
    std::size_t b = 0;
    b += capacityBytes(arr.original);
    b += capacityBytes(arr.vertex);
    b += capacityBytes(arr.curve);
    b += capacityBytes(arr.owner);
    b += capacityBytes(arr.edge);
    b += capacityBytes(arr.fanStart);
    b += capacityBytes(arr.fan);
    b += capacityBytes(arr.face);
    b += capacityBytes(arr.wind);
    b += capacityBytes(arr.mark);
    b += capacityBytes(normalized);
    for (const Path& p : normalized)
        b += capacityBytes(p.v);
    b += capacityBytes(pathPool);
    for (const Path& p : pathPool)
        b += capacityBytes(p.v);
    b += grid.bytes();
    b += nearGrid.bytes();
    b += capacityBytes(normSplit);
    b += capacityBytes(normKept);
    b += capacityBytes(inputChannel);
    b += capacityBytes(inputRole);
    b += capacityBytes(firstPathVertex);
    b += capacityBytes(pathVertex);
    b += capacityBytes(nearList);
    b += capacityBytes(scratchP);
    b += capacityBytes(xpoint);
    b += capacityBytes(xpointOfRow);
    b += capacityBytes(xseg);
    b += capacityBytes(xstrut);
    b += capacityBytes(xclass);
    b += capacityBytes(xclassSeg);
    b += capacityBytes(xpiece);
    b += capacityBytes(xowner);
    b += capacityBytes(xstar);
    b += capacityBytes(xpairs);
    b += capacityBytes(xbox);
    b += capacityBytes(xscratchA);
    b += capacityBytes(xscratchB);
    b += capacityBytes(xscratchC);
    b += capacityBytes(xscratchPairs);
    b += capacityBytes(xcopyOf);
    b += capacityBytes(xpairCount);
    b += capacityBytes(xpairSorted);
    b += capacityBytes(xnearStart);
    b += capacityBytes(xnear);
    b += capacityBytes(xstarStart);
    b += capacityBytes(xstarAt);
    b += capacityBytes(xvisit);
    b += capacityBytes(xwalkStart);
    b += capacityBytes(xrank);
    b += capacityBytes(xruns);
    b += capacityBytes(xvbox);
    b += capacityBytes(fanScratch);
    b += capacityBytes(xownerSeg);
    b += capacityBytes(xmove);
    b += xmv.bytes();
    // A tree holds about one box, one item and one slot per leaf, and 1/15 more boxes.
    b += xtree.size() * (sizeof(Box) * 16 / 15 + 2 * sizeof(std::int32_t));
    b += xvtree.size() * (sizeof(Box) * 16 / 15 + 2 * sizeof(std::int32_t));
    return b;
}

void Workspace::release()
{
    clear();
    freeVector(arr.original);
    freeVector(arr.vertex);
    freeVector(arr.curve);
    freeVector(arr.owner);
    freeVector(arr.edge);
    freeVector(arr.fanStart);
    freeVector(arr.fan);
    freeVector(arr.face);
    freeVector(arr.wind);
    freeVector(arr.mark);
    freeVector(normalized);
    freeVector(pathPool);
    grid.release();
    nearGrid.release();
    freeVector(normSplit);
    freeVector(normKept);
    freeVector(inputChannel);
    freeVector(inputRole);
    freeVector(firstPathVertex);
    freeVector(pathVertex);
    freeVector(nearList);
    freeVector(scratchP);
    freeVector(xpoint);
    freeVector(xpointOfRow);
    freeVector(xseg);
    freeVector(xstrut);
    freeVector(xclass);
    freeVector(xclassSeg);
    freeVector(xpiece);
    freeVector(xowner);
    freeVector(xstar);
    freeVector(xpairs);
    freeVector(xbox);
    freeVector(xscratchA);
    freeVector(xscratchB);
    freeVector(xscratchC);
    freeVector(xscratchPairs);
    freeVector(xcopyOf);
    freeVector(xpairCount);
    freeVector(xpairSorted);
    freeVector(xnearStart);
    freeVector(xnear);
    freeVector(xstarStart);
    freeVector(xstarAt);
    freeVector(xvisit);
    freeVector(xwalkStart);
    freeVector(xrank);
    freeVector(xruns);
    freeVector(xvbox);
    freeVector(fanScratch);
    freeVector(xownerSeg);
    freeVector(xmove);
    xmv.release();
    xtree = BoxTree();
    xvtree = BoxTree();
}

Workspace& threadWorkspace()
{
    return perThread<Workspace>();
}

bool endCall(Workspace& ws, std::size_t limit)
{
    if (ws.bytes() <= limit)
        return false;
    ws.release();
    return true;
}

void sortPairs(Workspace& ws, std::vector<std::pair<std::int32_t, std::int32_t>>& v, std::size_t count)
{
    const std::size_t n = v.size();
    if (n < 64 || count > 4 * n + 1024) {
        std::sort(v.begin(), v.end());
        return;
    }
    std::vector<std::int32_t>& start = ws.xpairCount;
    start.assign(count + 1, 0);
    for (const auto& p : v)
        ++start[static_cast<std::size_t>(p.first) + 1];
    for (std::size_t a = 0; a < count; ++a)
        start[a + 1] += start[a];
    std::vector<std::pair<std::int32_t, std::int32_t>>& out = ws.xpairSorted;
    out.resize(n);
    for (const auto& p : v)
        out[static_cast<std::size_t>(start[static_cast<std::size_t>(p.first)]++)] = p;
    // start[a] is now the end of the run of a: each run sorted by b.
    std::size_t lo = 0;
    for (std::size_t a = 0; a < count; ++a) {
        const std::size_t hi = static_cast<std::size_t>(start[a]);
        if (hi - lo > 1)
            std::sort(out.begin() + static_cast<std::ptrdiff_t>(lo), out.begin() + static_cast<std::ptrdiff_t>(hi));
        lo = hi;
    }
    // Copied back, not swapped: each buffer stays with its vector, so a warm run allocates nothing
    // whatever the library's growth policy (a swap moved buffers between the callers' vectors,
    // and with libc++ one of them was then too small in a warm run; G4.13).
    std::copy(out.begin(), out.end(), v.begin());
}

} // namespace detail
} // namespace camclip
