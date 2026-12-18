// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Layered prismatic solids (camclip/layered_solid.h; docs/geometry3d.md section 2.4, V15 to
// V19, V26, V27).

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <new>
#include <utility>
#include <vector>

#include "camclip/layered_solid.h"
#include "core/fpenv.h"
#include "geometry3/exact3.h"
#include "geometry3/nested3.h"
#include "layered/solid3.h"

namespace camclip {

namespace detail3 {

namespace {
// Scalars only: thread-local objects have no destructor in this library (t_threads T1).
thread_local std::int64_t t_faultSlab = -1;
thread_local int t_faultStatus = 0;
thread_local bool t_faultBadAlloc = false;
} // namespace

void setLayeredFaultForTest(const LayeredFaultForTest& fault)
{
    t_faultSlab = fault.slab;
    t_faultStatus = static_cast<int>(fault.status);
    t_faultBadAlloc = fault.badAlloc;
}

LayeredFaultForTest layeredFaultForTest()
{
    LayeredFaultForTest f;
    f.slab = t_faultSlab;
    f.status = static_cast<Status>(t_faultStatus);
    f.badAlloc = t_faultBadAlloc;
    return f;
}

} // namespace detail3

namespace {

using detail3::absorb;
using detail3::refusePlanar;

template <class T>
Result3<T> refused(Status3 st, Reason3 why, std::int64_t slab = -1)
{
    Result3<T> r;
    r.status = st;
    r.reason = why;
    r.slab = slab;
    return r;
}

template <class T, class U>
Result3<T> carry(const Result3<U>& from)
{
    Result3<T> r;
    static_cast<Result3Info&>(r) = static_cast<const Result3Info&>(from);
    return r;
}

// A level of the domain: finite with |z| <= 2^250.
bool levelOk(double z, Reason3& why)
{
    if (!std::isfinite(z)) {
        why = Reason3::NonFinite;
        return false;
    }
    if (std::fabs(z) > kDomainLimit) {
        why = Reason3::OutsideDomain;
        return false;
    }
    return true;
}

bool usable(const Region& r) { return r.status() == Status::Ok || r.status() == Status::Repaired; }

bool sameTag(const Tag& a, const Tag& b)
{
    return a.path == b.path && a.seg == b.seg && a.user == b.user && a.kind == b.kind &&
           a.flags == b.flags && a.reserved == b.reserved;
}

std::int64_t regionBytes(const Region& r)
{
    std::int64_t n = 0;
    for (const Contour& c : r.contours())
        n += static_cast<std::int64_t>(sizeof(Contour)) +
             static_cast<std::int64_t>(c.path.v.size()) * static_cast<std::int64_t>(sizeof(Vertex));
    return n;
}

std::int64_t slabBytes(const Region& r) { return static_cast<std::int64_t>(sizeof(Slab3)) + regionBytes(r); }

// Whether two touching slabs with these regions are one slab: equal regions with the same
// status, so a Repaired region is never merged into an Ok one (or the reverse).
bool mergeable(const Region& a, const Region& b) { return a.status() == b.status() && equalRegions(a, b); }

void growBox(Box& box, const Region& r)
{
    if (r.empty())
        return;
    const Box b = r.bounds();
    if (box.empty()) {
        box = b;
        return;
    }
    box.xmin = std::min(box.xmin, b.xmin);
    box.ymin = std::min(box.ymin, b.ymin);
    box.xmax = std::max(box.xmax, b.xmax);
    box.ymax = std::max(box.ymax, b.ymax);
}

// The tolerances of an operation whose box of work is the XY box (section 4.1): false, with the
// refusal in info, for a box or caller eps outside the domain.
bool operationTolerance(const Box& box, const Options3& opt, Result3Info& info)
{
    Box3 b3;
    if (!box.empty()) {
        b3.xmin = box.xmin;
        b3.ymin = box.ymin;
        b3.zmin = 0.0;
        b3.xmax = box.xmax;
        b3.ymax = box.ymax;
        b3.zmax = 0.0;
    }
    const Result3<Tolerance3> t = tolerances3(b3, opt);
    if (!t.hasValue()) {
        info.status = t.status;
        info.reason = t.reason;
        return false;
    }
    info.tolerance = *t.value;
    return true;
}

// Appends the slab [lo, hi) of r to out, merged with the last slab when they touch and their
// regions are mergeable. False when the cap on slabs refuses a new slab.
bool appendSlab(std::vector<Slab3>& out, double lo, double hi, const Region& r, const Limits3& limits,
                bool& merged)
{
    merged = false;
    if (!out.empty() && out.back().zHigh == lo && mergeable(out.back().region, r)) {
        out.back().zHigh = hi;
        merged = true;
        return true;
    }
    if (limits.slabs > 0 && static_cast<std::int64_t>(out.size()) >= limits.slabs)
        return false;
    Slab3 s;
    s.zLow = lo;
    s.zHigh = hi;
    s.region = r;
    out.push_back(std::move(s));
    return true;
}

bool appendSlab(std::vector<Slab3>& out, double lo, double hi, Region&& r, const Limits3& limits,
                bool& merged)
{
    merged = false;
    if (!out.empty() && out.back().zHigh == lo && mergeable(out.back().region, r)) {
        out.back().zHigh = hi;
        merged = true;
        return true;
    }
    if (limits.slabs > 0 && static_cast<std::int64_t>(out.size()) >= limits.slabs)
        return false;
    Slab3 s;
    s.zLow = lo;
    s.zHigh = hi;
    s.region = std::move(r);
    out.push_back(std::move(s));
    return true;
}

// The index of the slab with zLow <= z < zHigh, or -1.
std::ptrdiff_t slabAt(const std::vector<Slab3>& s, double z)
{
    const auto it = std::upper_bound(s.begin(), s.end(), z,
                                     [](double v, const Slab3& x) { return v < x.zLow; });
    if (it == s.begin())
        return -1;
    const std::ptrdiff_t i = std::distance(s.begin(), it) - 1;
    return z < s[static_cast<std::size_t>(i)].zHigh ? i : -1;
}

// The index of the first slab with zHigh > z (s.size() if none).
std::size_t firstAbove(const std::vector<Slab3>& s, double z)
{
    const auto it = std::upper_bound(s.begin(), s.end(), z,
                                     [](double v, const Slab3& x) { return v < x.zHigh; });
    return static_cast<std::size_t>(std::distance(s.begin(), it));
}

// What one interval of a Boolean needs.
enum class Need { Nothing, TakeA, TakeB, Planar };

Need need(BoolOp op, const Region* ra, const Region* rb)
{
    const bool a = ra != nullptr, b = rb != nullptr;
    switch (op) {
    case BoolOp::Union:
        if (!a && !b)
            return Need::Nothing;
        if (!b)
            return Need::TakeA;
        if (!a)
            return Need::TakeB;
        return equalRegions(*ra, *rb) ? Need::TakeA : Need::Planar;
    case BoolOp::Intersection:
        if (!a || !b)
            return Need::Nothing;
        return equalRegions(*ra, *rb) ? Need::TakeA : Need::Planar;
    case BoolOp::Difference:
        if (!a)
            return Need::Nothing;
        if (!b)
            return Need::TakeA;
        return equalRegions(*ra, *rb) ? Need::Nothing : Need::Planar;
    case BoolOp::Xor:
        if (!a && !b)
            return Need::Nothing;
        if (!b)
            return Need::TakeA;
        if (!a)
            return Need::TakeB;
        return equalRegions(*ra, *rb) ? Need::Nothing : Need::Planar;
    }
    return Need::Nothing;
}

} // namespace

// ---- Data.

bool equalRegions(const Region& a, const Region& b) noexcept
{
    if (&a == &b)
        return true;
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Contour& ca = a[i];
        const Contour& cb = b[i];
        // Parents and depths are not compared: in a region (every Region holds the invariants of
        // its section 3.4) they follow from the points and bulges of its contours.
        if (ca.path.closed != cb.path.closed || ca.path.v.size() != cb.path.v.size())
            return false;
        for (std::size_t k = 0; k < ca.path.v.size(); ++k) {
            const Vertex& va = ca.path.v[k];
            const Vertex& vb = cb.path.v[k];
            if (!(va.p.x == vb.p.x && va.p.y == vb.p.y && va.bulge == vb.bulge && sameTag(va.tag, vb.tag)))
                return false;
        }
    }
    return true;
}

bool operator==(const LayeredSolid& a, const LayeredSolid& b) noexcept
{
    if (a.frame() != b.frame() || a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Slab3& x = a.slabs()[i];
        const Slab3& y = b.slabs()[i];
        if (!(x.zLow == y.zLow && x.zHigh == y.zHigh && equalRegions(x.region, y.region)))
            return false;
    }
    return true;
}

std::int64_t storedBytes(const LayeredSolid& solid) noexcept
{
    std::int64_t n = 0;
    for (const Slab3& s : solid.slabs())
        n += slabBytes(s.region);
    return n;
}

// ---- Building.

Result3<LayeredSolid> makeLayeredSolid(const Frame3& frame, const std::vector<Slab3>& slabs,
                                       const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = Reason3::None;
    for (std::size_t i = 0; i < slabs.size(); ++i) {
        const Slab3& s = slabs[i];
        const std::int64_t idx = static_cast<std::int64_t>(i);
        if (!levelOk(s.zLow, why) || !levelOk(s.zHigh, why))
            return refused<LayeredSolid>(Status3::InvalidInput, why, idx);
        if (!(s.zLow < s.zHigh))
            return refused<LayeredSolid>(Status3::InvalidInput, Reason3::BadParameter, idx);
        if (i > 0 && !(slabs[i - 1].zHigh <= s.zLow))
            return refused<LayeredSolid>(Status3::InvalidInput, Reason3::NotSorted, idx);
        if (!usable(s.region))
            return refused<LayeredSolid>(Status3::InvalidInput, Reason3::UnusableRegion, idx);
        if (!s.region.empty() && !inDomain(s.region))
            return refused<LayeredSolid>(Status3::InvalidInput, Reason3::OutsideDomain, idx);
    }
    // The slabs and bytes of the result, counted before anything is copied, as appendSlab
    // builds it: a run of touching mergeable regions is one slab holding the first region of
    // the run, and the run ends at the top of its last slab.
    std::int64_t count = 0, bytes = 0;
    const Region* last = nullptr;
    double lastHigh = 0.0;
    for (std::size_t i = 0; i < slabs.size(); ++i) {
        const Slab3& s = slabs[i];
        if (s.region.empty())
            continue;
        if (last != nullptr && lastHigh == s.zLow && mergeable(*last, s.region)) {
            lastHigh = s.zHigh;   // merged: the run grows
            continue;
        }
        ++count;
        bytes += slabBytes(s.region);
        last = &s.region;
        lastHigh = s.zHigh;
        const std::int64_t idx = static_cast<std::int64_t>(i);
        if (limits.slabs > 0 && count > limits.slabs)
            return refused<LayeredSolid>(Status3::ResourceLimit, Reason3::None, idx);
        if (limits.bytes > 0 && bytes > limits.bytes)
            return refused<LayeredSolid>(Status3::ResourceLimit, Reason3::None, idx);
    }
    Box box;
    for (const Slab3& s : slabs)
        growBox(box, s.region);
    Result3<LayeredSolid> res;
    res.status = Status3::Ok;
    if (!operationTolerance(box, Options3(), res))
        return res;
    std::vector<Slab3> out;
    out.reserve(static_cast<std::size_t>(count));
    const Limits3 none;
    for (const Slab3& s : slabs) {
        if (s.region.empty())
            continue;
        bool merged = false;
        appendSlab(out, s.zLow, s.zHigh, s.region, none, merged);
    }
    res.value = LayeredSolidAccess::make(frame, std::move(out));
    return res;
}

Result3<LayeredSolid> extrude(const Region& region, double low, double high, const Frame3& frame,
                              const Limits3& limits)
{
    Slab3 s;
    s.zLow = low;
    s.zHigh = high;
    // Checked as makeLayeredSolid checks, without copying the region first.
    Reason3 why = Reason3::None;
    if (!levelOk(low, why) || !levelOk(high, why))
        return refused<LayeredSolid>(Status3::InvalidInput, why, 0);
    if (!(low < high))
        return refused<LayeredSolid>(Status3::InvalidInput, Reason3::BadParameter, 0);
    s.region = region;
    return makeLayeredSolid(frame, std::vector<Slab3>{std::move(s)}, limits);
}

// ---- Queries.

Result3<Region> sectionAt(const LayeredSolid& solid, double z)
{
    Reason3 why = Reason3::None;
    if (!levelOk(z, why))
        return refused<Region>(Status3::InvalidInput, why);
    Result3<Region> res;
    res.status = Status3::Ok;
    const std::ptrdiff_t i = slabAt(solid.slabs(), z);
    res.value = i < 0 ? Region() : solid.slabs()[static_cast<std::size_t>(i)].region;
    return res;
}

Result3<Region> sectionBelow(const LayeredSolid& solid, double z)
{
    Reason3 why = Reason3::None;
    if (!levelOk(z, why))
        return refused<Region>(Status3::InvalidInput, why);
    Result3<Region> res;
    res.status = Status3::Ok;
    const std::vector<Slab3>& s = solid.slabs();
    // The first slab with zHigh >= z holds z in (zLow, zHigh] if any does.
    const auto it = std::lower_bound(s.begin(), s.end(), z,
                                     [](const Slab3& x, double v) { return x.zHigh < v; });
    if (it != s.end() && it->zLow < z)
        res.value = it->region;
    else
        res.value = Region();
    return res;
}

namespace {

// The regions a planar union of a query takes at once: d distinct regions are united in
// ceil(log16 d) rounds (one round for d <= 16), each round uniting groups of up to 16 results of
// the round before. One union of many regions whose edges overlap costs about the cube of their
// number; groups keep each union small.
constexpr std::size_t kUnionGroup = 16;

// The planar calls of one query, in order, for the test hook.
struct QueryWork {
    detail3::LayeredFaultForTest fault;
    std::int64_t call = 0;
};

// The report of the next planar call of a query, through the test hook. The call index is
// returned (the operation of its NestedReport).
std::int64_t queryCall(QueryWork& w, Report& rep)
{
    const std::int64_t k = w.call++;
    if (w.fault.slab == k) {
        if (w.fault.badAlloc)
            throw std::bad_alloc();
        rep.status = w.fault.status;
    }
    return k;
}

void refuseCap(Result3<Region>& res)
{
    res.value.reset();
    res.status = Status3::ResourceLimit;
    res.reason = Reason3::None;
}

// The union of the regions of the slabs from first on, into res: the stored region when they
// are all equal, otherwise the planar unions of kUnionGroup. Caps: limits.slabs on the slabs
// selected, limits.bytes on the regions entering the union (before any planar work) and on the
// union. A selected region whose status is Repaired makes the status Repaired.
void shadow(const LayeredSolid& solid, std::size_t first, const Limits3& limits, QueryWork& work,
            Result3<Region>& res)
{
    const std::vector<Slab3>& s = solid.slabs();
    if (limits.slabs > 0 && static_cast<std::int64_t>(s.size() - first) > limits.slabs) {
        refuseCap(res);
        return;
    }
    std::vector<std::size_t> distinct;
    bool repaired = false;
    std::int64_t bytes = 0;
    for (std::size_t i = first; i < s.size(); ++i) {
        repaired = repaired || s[i].region.status() == Status::Repaired;
        bool seen = false;
        for (std::size_t d : distinct) {
            if (equalRegions(s[d].region, s[i].region)) {
                seen = true;
                break;
            }
        }
        if (!seen) {
            distinct.push_back(i);
            bytes += regionBytes(s[i].region);
        }
    }
    if (limits.bytes > 0 && bytes > limits.bytes) {
        refuseCap(res);
        return;
    }
    if (distinct.empty()) {
        res.value = Region();
        return;
    }
    if (repaired && res.status == Status3::Ok)
        res.status = Status3::Repaired;
    if (distinct.size() == 1) {
        res.value = s[distinct.front()].region;   // bit for bit
        return;
    }
    std::vector<Region> parts;
    parts.reserve(distinct.size());
    for (std::size_t d : distinct) {
        if (!inDomain(s[d].region)) {
            refusePlanar(res, static_cast<std::int64_t>(d), -1);
            return;
        }
        parts.push_back(s[d].region);
    }
    Options o;
    o.eps = detail3::nestedEps(res.tolerance.length);
    while (parts.size() > 1) {
        std::vector<Region> next;
        next.reserve((parts.size() + kUnionGroup - 1) / kUnionGroup);
        for (std::size_t g = 0; g < parts.size(); g += kUnionGroup) {
            const std::size_t end = std::min(parts.size(), g + kUnionGroup);
            if (end - g == 1) {
                next.push_back(std::move(parts[g]));
                continue;
            }
            std::vector<Region> group;
            group.reserve(end - g);
            for (std::size_t k = g; k < end; ++k) {
                if (!inDomain(parts[k])) {
                    refusePlanar(res, -1, work.call);
                    return;
                }
                group.push_back(std::move(parts[k]));
            }
            Report rep;
            Region u = unite(group, o, &rep);
            const std::int64_t call = queryCall(work, rep);
            if (!absorb(res, rep, -1, call))
                return;
            next.push_back(std::move(u));
        }
        parts.swap(next);
    }
    if (limits.bytes > 0 && regionBytes(parts.front()) > limits.bytes) {
        refuseCap(res);
        return;
    }
    res.value = std::move(parts.front());
}

} // namespace

Result3<Region> materialAbove(const LayeredSolid& solid, double z, const Options3& opt,
                              const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = Reason3::None;
    if (!levelOk(z, why))
        return refused<Region>(Status3::InvalidInput, why);
    const std::size_t first = firstAbove(solid.slabs(), z);
    Box box;
    for (std::size_t i = first; i < solid.size(); ++i)
        growBox(box, solid.slabs()[i].region);
    Result3<Region> res;
    res.status = Status3::Ok;
    if (!operationTolerance(box, opt, res))
        return res;
    QueryWork work;
    work.fault = detail3::layeredFaultForTest();
    shadow(solid, first, limits, work, res);
    return res;
}

Result3<Region> airAbove(const LayeredSolid& solid, double z, const Region& window, const Options3& opt,
                         const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    Reason3 why = Reason3::None;
    if (!levelOk(z, why))
        return refused<Region>(Status3::InvalidInput, why);
    if (!usable(window))
        return refused<Region>(Status3::InvalidInput, Reason3::UnusableRegion);
    if (!window.empty() && !inDomain(window))
        return refused<Region>(Status3::InvalidInput, Reason3::OutsideDomain);
    const std::size_t first = firstAbove(solid.slabs(), z);
    Box box;
    growBox(box, window);
    for (std::size_t i = first; i < solid.size(); ++i)
        growBox(box, solid.slabs()[i].region);
    Result3<Region> res;
    res.status = Status3::Ok;
    if (!operationTolerance(box, opt, res))
        return res;
    if (window.empty()) {
        res.value = Region();
        return res;
    }
    if (limits.bytes > 0 && regionBytes(window) > limits.bytes) {
        refuseCap(res);
        return res;
    }
    QueryWork work;
    work.fault = detail3::layeredFaultForTest();
    shadow(solid, first, limits, work, res);
    if (!res.hasValue())
        return res;
    if (res.value->empty()) {
        res.value = window;
        return res;
    }
    if (!inDomain(*res.value)) {
        refusePlanar(res, -1, work.call);
        return res;
    }
    Options o;
    o.eps = detail3::nestedEps(res.tolerance.length);
    Report rep;
    Region air = subtract(window, *res.value, o, &rep);
    const std::int64_t call = queryCall(work, rep);
    if (!absorb(res, rep, -1, call))
        return res;
    if (limits.bytes > 0 && regionBytes(air) > limits.bytes) {
        refuseCap(res);
        return res;
    }
    res.value = std::move(air);
    return res;
}

Result3<double> volume(const LayeredSolid& solid)
{
    const detail::ExtendedPrecision precision;
    Result3<double> res;
    res.status = Status3::Ok;
    // A (zHigh - zLow) = A zHigh - A zLow: two exact products per slab, summed exactly and
    // rounded once.
    std::vector<detail3::Term3> terms;
    terms.reserve(2 * solid.size());
    for (const Slab3& s : solid.slabs()) {
        const double a = s.region.area();
        terms.push_back(detail3::term(1, a, s.zHigh));
        terms.push_back(detail3::term(-1, a, s.zLow));
    }
    res.value = detail3::roundedSumAny(terms.data(), terms.size());
    return res;
}

// ---- Booleans.

Result3<LayeredSolid> boolean(BoolOp op, const LayeredSolid& a, const LayeredSolid& b,
                              const Options3& opt, const Limits3& limits)
{
    const detail::ExtendedPrecision precision;
    if (a.frame() != b.frame())
        return refused<LayeredSolid>(Status3::InvalidInput, Reason3::FrameMismatch);
    const std::vector<Slab3>& sa = a.slabs();
    const std::vector<Slab3>& sb = b.slabs();
    Box box;
    for (const Slab3& s : sa)
        growBox(box, s.region);
    for (const Slab3& s : sb)
        growBox(box, s.region);
    Result3<LayeredSolid> res;
    res.status = Status3::Ok;
    if (!operationTolerance(box, opt, res))
        return res;
    Options planar;
    planar.eps = detail3::nestedEps(res.tolerance.length);

    // The common refinement: every level of both operands, sorted, equal doubles once. No level
    // is formed: each is a stored level of an operand.
    std::vector<double> la, lb, levels;
    la.reserve(2 * sa.size());
    lb.reserve(2 * sb.size());
    for (const Slab3& s : sa) {
        if (la.empty() || la.back() != s.zLow)
            la.push_back(s.zLow);
        la.push_back(s.zHigh);
    }
    for (const Slab3& s : sb) {
        if (lb.empty() || lb.back() != s.zLow)
            lb.push_back(s.zLow);
        lb.push_back(s.zHigh);
    }
    levels.reserve(la.size() + lb.size());
    std::merge(la.begin(), la.end(), lb.begin(), lb.end(), std::back_inserter(levels));
    levels.erase(std::unique(levels.begin(), levels.end(), [](double x, double y) { return x == y; }),
                 levels.end());

    const detail3::LayeredFaultForTest fault = detail3::layeredFaultForTest();
    std::vector<Slab3> out;
    std::int64_t bytes = 0;
    std::size_t ia = 0, ib = 0;
    for (std::size_t k = 0; k + 1 < levels.size(); ++k) {
        const double lo = levels[k], hi = levels[k + 1];
        const std::int64_t slab = static_cast<std::int64_t>(k);
        while (ia < sa.size() && sa[ia].zHigh <= lo)
            ++ia;
        while (ib < sb.size() && sb[ib].zHigh <= lo)
            ++ib;
        // An interval of the refinement lies inside a slab or outside it: no level of the slab
        // is strictly inside the interval.
        const Region* ra = ia < sa.size() && sa[ia].zLow <= lo ? &sa[ia].region : nullptr;
        const Region* rb = ib < sb.size() && sb[ib].zLow <= lo ? &sb[ib].region : nullptr;
        if (ra == nullptr && rb == nullptr)
            continue;
        const Need what = need(op, ra, rb);
        const bool faulty = fault.slab == slab;
        if (faulty && fault.badAlloc)
            throw std::bad_alloc();
        bool merged = false, stored = true;
        if (what == Need::Planar) {
            if (!inDomain(*ra) || !inDomain(*rb)) {
                refusePlanar(res, slab, -1);
                return res;
            }
            Report rep;
            Region r = boolean(op, *ra, *rb, planar, &rep);
            if (faulty)
                rep.status = fault.status;
            if (!absorb(res, rep, slab, -1))
                return res;
            if (r.empty())
                continue;
            if (!usable(r)) {
                res.status = Status3::NumericFailure;
                res.reason = Reason3::NestedInvalidInput;
                res.slab = slab;
                return res;
            }
            stored = appendSlab(out, lo, hi, std::move(r), limits, merged);
        } else {
            if (faulty) {
                Report rep;
                rep.eps = res.tolerance.length;
                rep.status = fault.status;
                if (!absorb(res, rep, slab, -1))
                    return res;
            }
            if (what == Need::Nothing)
                continue;
            stored = appendSlab(out, lo, hi, what == Need::TakeA ? *ra : *rb, limits, merged);
        }
        if (!stored) {
            res.value.reset();
            res.status = Status3::ResourceLimit;
            res.reason = Reason3::None;
            res.slab = slab;
            return res;
        }
        if (!merged)
            bytes += slabBytes(out.back().region);
        // The byte cap is checked after each slab: the temporary result exceeds it by at most
        // the slab just stored, and the published result never does.
        if (limits.bytes > 0 && bytes > limits.bytes) {
            res.status = Status3::ResourceLimit;
            res.reason = Reason3::None;
            res.slab = slab;
            return res;
        }
    }
    // Publication: the complete result, after every slab has passed.
    res.value = LayeredSolidAccess::make(a.frame(), std::move(out));
    return res;
}

Result3<LayeredSolid> unite(const LayeredSolid& a, const LayeredSolid& b, const Options3& opt,
                            const Limits3& limits)
{
    return boolean(BoolOp::Union, a, b, opt, limits);
}

Result3<LayeredSolid> intersect(const LayeredSolid& a, const LayeredSolid& b, const Options3& opt,
                                const Limits3& limits)
{
    return boolean(BoolOp::Intersection, a, b, opt, limits);
}

Result3<LayeredSolid> subtract(const LayeredSolid& a, const LayeredSolid& b, const Options3& opt,
                               const Limits3& limits)
{
    return boolean(BoolOp::Difference, a, b, opt, limits);
}

Result3<LayeredSolid> exclusiveOr(const LayeredSolid& a, const LayeredSolid& b, const Options3& opt,
                                  const Limits3& limits)
{
    return boolean(BoolOp::Xor, a, b, opt, limits);
}

Result3<std::size_t> applyBoolean(LayeredSolid& solid, BoolOp op, const LayeredSolid& other,
                                  const Options3& opt, const Limits3& limits)
{
    Result3<LayeredSolid> r = boolean(op, solid, other, opt, limits);
    Result3<std::size_t> out = carry<std::size_t>(r);
    if (r.hasValue()) {
        // The swap does not allocate: nothing can fail after it.
        LayeredSolidAccess::slabs(solid).swap(LayeredSolidAccess::slabs(*r.value));
        out.value = solid.size();
    }
    return out;
}

} // namespace camclip
