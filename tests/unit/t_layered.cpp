// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Layered prismatic solids (camclip/layered_solid.h; docs/geometry3d.md V15 to V19, V26, V27).
//
//   V15.1 every published solid holds the slab invariants: sorted, disjoint, zLow < zHigh, every
//         region nonempty with status Ok or Repaired, no two touching slabs with equal regions
//   V15.2 makeLayeredSolid drops empty regions and merges touching equal regions only; levels one
//         ulp apart stay distinct slabs; unsorted and overlapping slabs are refused
//   V15.3 no level is computed: every level of a Boolean's result is a level of an operand
//   V16.1 sectionAt and sectionBelow select the slab of the half-open rule and return its region
//         bit for bit, queried below, at and above every level (nextafter), against a linear scan
//   V16.2 the separated-slab fixture: footprints on [0, 1) and [2, 3): sectionAt(1.5) empty,
//         materialAbove(1.5) the footprint; sectionAt(3) empty, sectionBelow(3) the footprint
//   V16.3 materialAbove: the selected slabs exactly (bit for bit for one distinct region); points
//         farther than 4 eps from the selected regions' curves classified exactly; every
//         boundary point within 4 eps of a selected curve
//   V16.4 airAbove: the same against window minus the selection, 8 eps
//   V16.5 many distinct regions (17 to 400; L = ceil(log16 d) rounds of unions): membership
//         exact away from 4 L eps (airAbove 4 (L + 1) eps), boundaries within those distances
//   V17.1 volume: the exact sum of the stored areas times the thicknesses rounded once (within
//         2^-53 |V| + 2^-1075 of it, against a big-integer oracle in the test), and within the
//         V17 bound of the exact areas (prisms, cylinders, rings, slabs one ulp thick, volumes
//         below 2^-1022)
//   V17.2 inclusion-exclusion: |V(A u B) + V(A n B) - V(A) - V(B)| within the sum over the
//         refinement of t (16 eps P + 32 pi eps^2 C) plus the V17 bounds of the four volumes
//   V17.3 sums below 2^-1022 rounded once to the nearest double, ties to even
//   V18.1 Booleans: every point farther than 4 eps from the operands' curves at its level has
//         the Boolean of the operands' memberships (disjoint, touching, nested, overlapping,
//         coincident, through holes, thin floors, empty operands, random stacks)
//   V18.2 every boundary point of a result slab within 4 eps of an operand curve at that level
//   V18.3 closed forms: volumes of the fixtures exactly (integer rectangles) or within the V17
//         bound; zero-volume contacts discarded; empty operands and equal regions algebraic;
//         Booleans and queries at scales 2^-250 to 2^-196 exact
//   V19.1 an injected Fallback or InvalidInput in any slab: no value, the slab named,
//         applyBoolean leaves the solid unchanged; an injected Repaired: the value, Repaired
//   V19.2 an injected std::bad_alloc in a middle slab: applyBoolean leaves the solid unchanged
//   V19.3 caps on slabs and bytes: refused (ResourceLimit) one below the count, accepted at it
//   V19.4 every planar report kept with its slab
//   V19.5 materialAbove and airAbove: an injected Fallback or InvalidInput in any planar call
//         gives no value, Repaired the value; an allocation failure propagates; caps on the
//         selected slabs and the bytes refused below, accepted at the count
//   V26   determinism, and 8 threads at once give the results of one bit for bit
//   V27   invalid requests and valid empty results differ; frames; reason texts

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <new>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "camclip/camclip3d.h"
#include "check.h"
#include "gen.h"
#include "real.h"

// The fault hook of the solid operations (V19), a region's status set directly (V15.2) and the
// exact sums of the volume (V17.3).
#include "core/region_access.h"
#include "geometry3/exact3.h"
#include "layered/solid3.h"

using namespace camclip;
using camclip::test::DD;
using camclip::test::Rng;

namespace {

constexpr double kU = 0x1p-53;
const double kPi = 3.14159265358979323846;
const double kInf = std::numeric_limits<double>::infinity();

// ---- Worst cases with their reproducing input (as t_path3).

std::string g_case;
std::map<std::string, std::pair<double, std::string>> g_worst;

void setCase(const char* section, std::uint64_t seed, long c)
{
    char buf[160];
    std::snprintf(buf, sizeof buf, "%s seed %llu case %ld", section, static_cast<unsigned long long>(seed), c);
    g_case = buf;
    camclip::test::setContext(g_case);
}

bool GW(const char* id, double measured, double bound)
{
    const bool ok = GUARANTEE(id, measured, bound);
    double f = bound > 0.0 ? measured / bound : (measured == 0.0 ? 0.0 : HUGE_VAL);
    if (std::isnan(f))
        f = HUGE_VAL;
    auto it = g_worst.find(id);
    if (it == g_worst.end() || f > it->second.first)
        g_worst[id] = {f, g_case};
    return ok;
}

void printWorst()
{
    for (const auto& kv : g_worst)
        std::printf("WORST %s: %.4f of the bound at %s\n", kv.first.c_str(), kv.second.first, kv.second.second.c_str());
}

// ---- Shapes.

Region rectR(double x0, double y0, double x1, double y1) { return makeRegion(rect(x0, y0, x1, y1)); }
Region discR(double cx, double cy, double r) { return makeRegion(circle(Point{cx, cy}, r)); }

LayeredSolid solidOf(const Result3<LayeredSolid>& r)
{
    CHECK(r.hasValue());
    return r.hasValue() ? *r.value : LayeredSolid();
}

LayeredSolid prism(const Region& r, double lo, double hi, const Frame3& f = Frame3())
{
    return solidOf(extrude(r, lo, hi, f));
}

// ---- Independent references (a linear scan of the slabs).

const Region* oracleAt(const LayeredSolid& s, double z)
{
    for (const Slab3& x : s.slabs())
        if (x.zLow <= z && z < x.zHigh)
            return &x.region;
    return nullptr;
}

const Region* oracleBelow(const LayeredSolid& s, double z)
{
    for (const Slab3& x : s.slabs())
        if (x.zLow < z && z <= x.zHigh)
            return &x.region;
    return nullptr;
}

std::vector<const Region*> oracleAbove(const LayeredSolid& s, double z)
{
    std::vector<const Region*> out;
    for (const Slab3& x : s.slabs())
        if (x.zHigh > z)
            out.push_back(&x.region);
    return out;
}

std::vector<double> levelsOf(const LayeredSolid& s)
{
    std::vector<double> l;
    for (const Slab3& x : s.slabs()) {
        l.push_back(x.zLow);
        l.push_back(x.zHigh);
    }
    std::sort(l.begin(), l.end());
    l.erase(std::unique(l.begin(), l.end()), l.end());
    return l;
}

// Below, at and above every level.
std::vector<double> queryLevels(const std::vector<double>& levels)
{
    std::vector<double> q;
    for (double z : levels) {
        q.push_back(std::nextafter(z, -kInf));
        q.push_back(z);
        q.push_back(std::nextafter(z, kInf));
    }
    if (!levels.empty())
        q.push_back(levels.front() - 1.0);
    return q;
}

// ---- V15.1: the invariants of every solid the tests see.

long g_invSolids = 0, g_invWrong = 0;

long invariantsWrong(const LayeredSolid& s)
{
    long wrong = 0;
    const std::vector<Slab3>& v = s.slabs();
    for (std::size_t i = 0; i < v.size(); ++i) {
        wrong += v[i].zLow < v[i].zHigh ? 0 : 1;
        wrong += v[i].region.empty() ? 1 : 0;
        wrong += (v[i].region.status() == Status::Ok || v[i].region.status() == Status::Repaired) ? 0 : 1;
        wrong += std::isfinite(v[i].zLow) && std::isfinite(v[i].zHigh) ? 0 : 1;
        if (i > 0) {
            wrong += v[i - 1].zHigh <= v[i].zLow ? 0 : 1;
            if (v[i - 1].zHigh == v[i].zLow)
                wrong += equalRegions(v[i - 1].region, v[i].region) &&
                                 v[i - 1].region.status() == v[i].region.status()
                             ? 1
                             : 0;
        }
    }
    return wrong;
}

void noteSolid(const LayeredSolid& s)
{
    ++g_invSolids;
    const long w = invariantsWrong(s);
    if (w != 0)
        CHECK_MSG(false, "slab invariants violated");
    g_invWrong += w;
}

// ---- Exact sums of products of doubles (an independent big-integer oracle).

struct Big {                                  // a natural number, base 2^32, little-endian
    std::vector<std::uint32_t> d;
};

void addShifted(Big& acc, const std::uint32_t* limbs, int n, long shift)
{
    const long q = shift / 32;
    const int r = static_cast<int>(shift % 32);
    std::vector<std::uint32_t> part(static_cast<std::size_t>(n + 1), 0u);
    for (int i = 0; i < n; ++i) {
        const std::uint64_t v = static_cast<std::uint64_t>(limbs[i]) << r;
        part[static_cast<std::size_t>(i)] |= static_cast<std::uint32_t>(v & 0xffffffffu);
        part[static_cast<std::size_t>(i + 1)] |= static_cast<std::uint32_t>(v >> 32);
    }
    const std::size_t need = static_cast<std::size_t>(q) + part.size() + 2;
    if (acc.d.size() < need)
        acc.d.resize(need, 0u);
    std::uint64_t carry = 0;
    for (std::size_t i = static_cast<std::size_t>(q); i < acc.d.size(); ++i) {
        const std::size_t j = i - static_cast<std::size_t>(q);
        const std::uint64_t a = j < part.size() ? part[j] : 0u;
        if (j >= part.size() && carry == 0)
            break;
        const std::uint64_t s = static_cast<std::uint64_t>(acc.d[i]) + a + carry;
        acc.d[i] = static_cast<std::uint32_t>(s & 0xffffffffu);
        carry = s >> 32;
    }
}

int compareBig(const Big& a, const Big& b)
{
    const std::size_t n = std::max(a.d.size(), b.d.size());
    for (std::size_t i = n; i-- > 0;) {
        const std::uint32_t x = i < a.d.size() ? a.d[i] : 0u, y = i < b.d.size() ? b.d[i] : 0u;
        if (x != y)
            return x > y ? 1 : -1;
    }
    return 0;
}

Big subtractBig(const Big& a, const Big& b)   // a >= b
{
    Big r = a;
    std::int64_t borrow = 0;
    for (std::size_t i = 0; i < r.d.size(); ++i) {
        std::int64_t v = static_cast<std::int64_t>(r.d[i]) - borrow - (i < b.d.size() ? static_cast<std::int64_t>(b.d[i]) : 0);
        borrow = v < 0 ? 1 : 0;
        if (v < 0)
            v += static_cast<std::int64_t>(1) << 32;
        r.d[i] = static_cast<std::uint32_t>(v);
    }
    return r;
}

// The value times 2^e as a double (64 leading bits, then one rounding): enough for a measurement.
double bigToDouble(const Big& a, long e)
{
    std::size_t top = a.d.size();
    while (top > 0 && a.d[top - 1] == 0)
        --top;
    if (top == 0)
        return 0.0;
    double v = 0.0;
    const std::size_t lo = top >= 3 ? top - 3 : 0;
    for (std::size_t i = top; i-- > lo;)
        v = v * 4294967296.0 + static_cast<double>(a.d[i]);
    return std::ldexp(v, static_cast<int>(e + 32 * static_cast<long>(lo)));
}

struct Product {
    int sign = 1;
    double a = 0.0, b = 1.0;
};

// The exact sum of sign a b over the products, as a double (sign included).
double exactSum(const std::vector<Product>& ps)
{
    struct T {
        int sign;
        std::uint32_t limbs[4];
        long e;
    };
    std::vector<T> ts;
    long emin = 0;
    bool any = false;
    for (const Product& p : ps) {
        if (p.a == 0.0 || p.b == 0.0)
            continue;
        int ea = 0, eb = 0;
        const double fa = std::frexp(std::fabs(p.a), &ea), fb = std::frexp(std::fabs(p.b), &eb);
        const std::uint64_t ma = static_cast<std::uint64_t>(std::ldexp(fa, 53));
        const std::uint64_t mb = static_cast<std::uint64_t>(std::ldexp(fb, 53));
        // ma mb in four 32-bit limbs.
        const std::uint64_t a0 = ma & 0xffffffffu, a1 = ma >> 32, b0 = mb & 0xffffffffu, b1 = mb >> 32;
        std::uint64_t acc[4] = {0, 0, 0, 0};
        const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
        acc[0] = p00 & 0xffffffffu;
        std::uint64_t mid = (p00 >> 32) + (p01 & 0xffffffffu) + (p10 & 0xffffffffu);
        acc[1] = mid & 0xffffffffu;
        std::uint64_t hi = (mid >> 32) + (p01 >> 32) + (p10 >> 32) + p11;
        acc[2] = hi & 0xffffffffu;
        acc[3] = hi >> 32;
        T t;
        t.sign = p.sign * ((p.a < 0.0) != (p.b < 0.0) ? -1 : 1);
        for (int i = 0; i < 4; ++i)
            t.limbs[i] = static_cast<std::uint32_t>(acc[i]);
        t.e = static_cast<long>(ea) - 53 + static_cast<long>(eb) - 53;
        if (!any || t.e < emin)
            emin = t.e;
        any = true;
        ts.push_back(t);
    }
    if (!any)
        return 0.0;
    Big pos, neg;
    for (const T& t : ts)
        addShifted(t.sign > 0 ? pos : neg, t.limbs, 4, t.e - emin);
    const int c = compareBig(pos, neg);
    if (c == 0)
        return 0.0;
    return c > 0 ? bigToDouble(subtractBig(pos, neg), emin) : -bigToDouble(subtractBig(neg, pos), emin);
}

// ---- Region measures for the bounds.

double perimeter(const Region& r)
{
    double p = 0.0;
    for (const Contour& c : r.contours())
        p += length(c.path);
    return p;
}

// The sizes S of the arc terms of G11, bounded above: r^2 (|sweep| + 1) per arc.
double arcSizes(const Region& r)
{
    double s = 0.0;
    for (const Contour& c : r.contours())
        for (std::size_t i = 0; i < c.path.segmentCount(); ++i) {
            ArcInfo a;
            if (arcOf(c.path, i, a))
                s += a.radius * a.radius * (std::fabs(a.sweep) + 1.0);
        }
    return s;
}

double contourAreas(const Region& r)
{
    double s = 0.0;
    for (const Contour& c : r.contours())
        s += std::fabs(c.area);
    return s;
}

// The V17 bound of a computed volume, with the stored areas standing for the exact ones
// (within G11 of them, far below this bound's 1e-13).
double volumeBound(const LayeredSolid& s, double v)
{
    double b = 0.0;
    for (const Slab3& x : s.slabs()) {
        const double t = x.zHigh - x.zLow;
        b += t * (1e-13 * (contourAreas(x.region) + arcSizes(x.region)) + 0x1p-1074);
    }
    return (b + kU * std::fabs(v) + 0x1p-1074) * (1.0 + 0x1p-40);
}

// Points along the boundary of a region: 16 per contour.
std::vector<Point> boundarySamples(const Region& r)
{
    std::vector<Point> pts;
    for (const Contour& c : r.contours()) {
        const double len = length(c.path);
        for (int j = 0; j < 16; ++j)
            pts.push_back(pointAt(c.path, len * j / 16.0));
    }
    return pts;
}

double distanceToAny(const std::vector<const Region*>& rs, Point p)
{
    double d = kInf;
    for (const Region* r : rs)
        if (r != nullptr && !r->empty())
            d = std::min(d, distance(*r, p));
    return d;
}

bool inside(const Region* r, Point p) { return r != nullptr && locate(*r, p, 0.0) == Location::Inside; }

bool farFrom(const std::vector<const Region*>& rs, Point p, double rho)
{
    for (const Region* r : rs)
        if (r != nullptr && !r->empty() && locate(*r, p, rho) == Location::OnBoundary)
            return false;
    return true;
}

bool boolOf(BoolOp op, bool a, bool b)
{
    switch (op) {
    case BoolOp::Union: return a || b;
    case BoolOp::Intersection: return a && b;
    case BoolOp::Difference: return a && !b;
    case BoolOp::Xor: return a != b;
    }
    return false;
}

const char* opName(BoolOp op)
{
    switch (op) {
    case BoolOp::Union: return "union";
    case BoolOp::Intersection: return "intersection";
    case BoolOp::Difference: return "difference";
    case BoolOp::Xor: return "xor";
    }
    return "?";
}

// ---- Random solids.

struct Pool {
    std::vector<Region> regions;
    std::vector<double> levels;
};

Pool makePool()
{
    Pool p;
    p.regions.push_back(rectR(0, 0, 10, 10));
    p.regions.push_back(rectR(2, 2, 8, 8));
    p.regions.push_back(rectR(5, 0, 12, 6));
    p.regions.push_back(discR(5, 5, 3));
    p.regions.push_back(discR(8, 3, 2.5));
    p.regions.push_back(subtract(rectR(0, 0, 10, 10), discR(5, 5, 2)));          // a through hole
    p.regions.push_back(unite(rectR(0, 0, 3, 3), rectR(6, 6, 9, 9)));           // two islands
    p.regions.push_back(subtract(rectR(-1, -1, 11, 11), rectR(1, 1, 9, 9)));    // a frame
    p.regions.push_back(unite(p.regions[7], rectR(4, 4, 6, 6)));                // an island in a hole
    const double base[] = {-2, -1, 0, 0.5, 1, 2, 3, 4, 5, 7};
    for (double z : base)
        p.levels.push_back(z);
    // Adjacent representable levels.
    p.levels.push_back(std::nextafter(1.0, 2.0));
    p.levels.push_back(std::nextafter(1.0, 0.0));
    p.levels.push_back(std::nextafter(3.0, 4.0));
    p.levels.push_back(std::nextafter(0.0, 1.0));
    p.levels.push_back(std::nextafter(std::nextafter(0.0, 1.0), 1.0));
    std::sort(p.levels.begin(), p.levels.end());
    return p;
}

// A region of general position: a rectangle, a disc or a turned polygon with random doubles,
// or one with a hole.
Region randomRegion(Rng& rng)
{
    const int kind = rng.range(0, 3);
    const Point c{rng.uniform(1, 9), rng.uniform(1, 9)};
    if (kind == 0)
        return rectR(c.x - rng.uniform(0.5, 4), c.y - rng.uniform(0.5, 4), c.x + rng.uniform(0.5, 4), c.y + rng.uniform(0.5, 4));
    if (kind == 1)
        return discR(c.x, c.y, rng.uniform(0.5, 4.5));
    if (kind == 2)
        return makeRegion(camclip::test::genRegularPolygon(rng.range(3, 9), c, rng.uniform(1, 5), rng.uniform(0, 6.28)));
    return subtract(discR(c.x, c.y, rng.uniform(2.5, 5)), discR(c.x + rng.uniform(-1, 1), c.y + rng.uniform(-1, 1), rng.uniform(0.3, 1.4)));
}

LayeredSolid randomSolid(Rng& rng, const Pool& pool)
{
    std::vector<double> lv;
    for (double z : pool.levels)
        if (rng.coin(0.45))
            lv.push_back(z);
    std::vector<Slab3> slabs;
    for (std::size_t i = 0; i + 1 < lv.size(); ++i) {
        if (!rng.coin(0.7))
            continue;
        Slab3 s;
        s.zLow = lv[i];
        s.zHigh = lv[i + 1];
        if (!slabs.empty() && rng.coin(0.3)) {
            s.region = slabs.back().region;                    // equal regions on touching slabs
        } else if (rng.coin(0.4)) {
            s.region = randomRegion(rng);
        } else {
            const std::size_t pick = static_cast<std::size_t>(rng.range(0, static_cast<int>(pool.regions.size()) - 1));
            s.region = pool.regions[pick];
        }
        if (s.region.status() != Status::Ok && s.region.status() != Status::Repaired)
            continue;
        slabs.push_back(s);
    }
    return solidOf(makeLayeredSolid(Frame3(), slabs));
}

// ---- V15.2 and V16: building and queries.

// Regions with the points of one square that differ only in their bulges, only in their tags,
// or only in their status are not equal regions (equalRegions), are not merged, and take the
// planar path of a Boolean. The number of wrong answers.
long equalDistinctions()
{
    long wrong = 0;
    const Region plain = rectR(0, 0, 2, 2);
    Path arcs = rect(0, 0, 2, 2);
    for (Vertex& v : arcs.v)
        v.bulge = 0.2;
    Path tagged = rect(0, 0, 2, 2);
    for (Vertex& v : tagged.v)
        v.tag.user = 7;
    const Region bulged = makeRegion(arcs), retagged = makeRegion(tagged);
    // The precondition: the same points in the same order.
    auto samePoints = [](const Region& a, const Region& b) {
        if (a.size() != b.size())
            return false;
        for (std::size_t i = 0; i < a.size(); ++i) {
            if (a[i].path.v.size() != b[i].path.v.size())
                return false;
            for (std::size_t k = 0; k < a[i].path.v.size(); ++k)
                if (!(a[i].path.v[k].p.x == b[i].path.v[k].p.x && a[i].path.v[k].p.y == b[i].path.v[k].p.y))
                    return false;
        }
        return true;
    };
    wrong += samePoints(plain, bulged) && samePoints(plain, retagged) ? 0 : 1;
    wrong += equalRegions(plain, rectR(0, 0, 2, 2)) ? 0 : 1;
    for (const Region* other : {&bulged, &retagged}) {
        wrong += equalRegions(plain, *other) || equalRegions(*other, plain) ? 1 : 0;
        const Result3<LayeredSolid> two = makeLayeredSolid(Frame3(), {{0, 1, plain}, {1, 2, *other}});
        wrong += two.hasValue() && two.value->size() == 2 ? 0 : 1;
        const LayeredSolid a = prism(plain, 0, 1), b = prism(*other, 0, 1);
        const Result3<LayeredSolid> u = unite(a, prism(*other, 1, 2));
        wrong += u.hasValue() && u.value->size() == 2 ? 0 : 1;
        // Not decided algebraically: each Boolean makes its planar call.
        for (BoolOp op : {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor}) {
            const Result3<LayeredSolid> r = boolean(op, a, b);
            wrong += r.hasValue() && r.nested.size() == 1 ? 0 : 1;
        }
    }
    // Arcs change the point set: the exclusive or holds the lunes.
    const Result3<LayeredSolid> x = exclusiveOr(prism(plain, 0, 1), prism(bulged, 0, 1));
    wrong += x.hasValue() && !x.value->empty() && *volume(*x.value).value > 0.1 ? 0 : 1;
    // Equal data with another status: two slabs, each section with its own status.
    Region repaired = plain;
    RegionAccess::setStatus(repaired, Status::Repaired);
    wrong += equalRegions(plain, repaired) ? 0 : 1;
    const Result3<LayeredSolid> st = makeLayeredSolid(Frame3(), {{0, 1, plain}, {1, 2, repaired}, {2, 3, repaired}});
    wrong += st.hasValue() && st.value->size() == 2 ? 0 : 1;
    if (st.hasValue() && st.value->size() == 2) {
        noteSolid(*st.value);
        wrong += sectionAt(*st.value, 0.5).value->status() == Status::Ok ? 0 : 1;
        wrong += sectionAt(*st.value, 1.5).value->status() == Status::Repaired ? 0 : 1;
        wrong += st.value->top() == 3.0 ? 0 : 1;
        const Result3<Region> m = materialAbove(*st.value, 0.5);
        wrong += m.hasValue() && m.status == Status3::Repaired && equalRegions(*m.value, plain) ? 0 : 1;
        const Result3<Region> m2 = materialAbove(prism(plain, 0, 1), 0.5);
        wrong += m2.hasValue() && m2.status == Status3::Ok ? 0 : 1;
    }
    if (wrong != 0)
        std::printf("V15.2: %ld wrong in the distinctions of equalRegions\n", wrong);
    return wrong;
}

void t15Build()
{
    setCase("t15Build", 0, 0);
    long wrong = 0;
    const Region sq = rectR(0, 0, 1, 1), big = rectR(0, 0, 2, 2);
    const double z1 = 1.0, z2 = std::nextafter(1.0, 2.0);
    // Touching equal regions merge; an empty region is dropped; levels one ulp apart stay distinct.
    std::vector<Slab3> in = {{0.0, 0.5, sq}, {0.5, z1, sq}, {z1, z2, big}, {z2, 2.0, sq}, {2.0, 3.0, Region()}, {3.0, 4.0, sq}};
    const Result3<LayeredSolid> s = makeLayeredSolid(Frame3(), in);
    wrong += s.hasValue() && s.value->size() == 4 ? 0 : 1;
    if (s.hasValue() && s.value->size() == 4) {
        const std::vector<Slab3>& v = s.value->slabs();
        wrong += v[0].zLow == 0.0 && v[0].zHigh == z1 && equalRegions(v[0].region, sq) ? 0 : 1;
        wrong += v[1].zLow == z1 && v[1].zHigh == z2 && equalRegions(v[1].region, big) ? 0 : 1;
        wrong += v[2].zLow == z2 && v[2].zHigh == 2.0 ? 0 : 1;
        wrong += v[3].zLow == 3.0 && v[3].zHigh == 4.0 ? 0 : 1;
        // Queries at the adjacent doubles.
        const Result3<Region> a = sectionAt(*s.value, std::nextafter(z1, 0.0));
        const Result3<Region> b = sectionAt(*s.value, z1);
        const Result3<Region> c = sectionAt(*s.value, z2);
        wrong += a.hasValue() && equalRegions(*a.value, sq) ? 0 : 1;
        wrong += b.hasValue() && equalRegions(*b.value, big) ? 0 : 1;
        wrong += c.hasValue() && equalRegions(*c.value, sq) ? 0 : 1;
        const Result3<Region> d = sectionBelow(*s.value, z2);
        wrong += d.hasValue() && equalRegions(*d.value, big) ? 0 : 1;
        noteSolid(*s.value);
    }
    // Equal geometry built twice is equal data and merges.
    const Result3<LayeredSolid> twice = makeLayeredSolid(Frame3(), {{0, 1, rectR(0, 0, 1, 1)}, {1, 2, rectR(0, 0, 1, 1)}});
    wrong += twice.hasValue() && twice.value->size() == 1 && twice.value->top() == 2.0 ? 0 : 1;
    // Equal regions with a gap between them stay two slabs.
    const Result3<LayeredSolid> gap = makeLayeredSolid(Frame3(), {{0, 1, sq}, {z2, 2, sq}});
    wrong += gap.hasValue() && gap.value->size() == 2 ? 0 : 1;
    // Refusals.
    const Result3<LayeredSolid> unsorted = makeLayeredSolid(Frame3(), {{1, 2, sq}, {0, 1, sq}});
    wrong += !unsorted.hasValue() && unsorted.status == Status3::InvalidInput && unsorted.reason == Reason3::NotSorted &&
                     unsorted.slab == 1
                 ? 0
                 : 1;
    const Result3<LayeredSolid> overlap = makeLayeredSolid(Frame3(), {{0, 2, sq}, {z1, 3, big}});
    wrong += !overlap.hasValue() && overlap.reason == Reason3::NotSorted ? 0 : 1;
    const Result3<LayeredSolid> flat = makeLayeredSolid(Frame3(), {{1, 1, sq}});
    wrong += !flat.hasValue() && flat.reason == Reason3::BadParameter ? 0 : 1;
    // A run of three touching equal regions is one slab.
    const Result3<LayeredSolid> three = makeLayeredSolid(Frame3(), {{0, 1, sq}, {1, 2, sq}, {2, 3, sq}});
    wrong += three.hasValue() && three.value->size() == 1 && three.value->bottom() == 0.0 && three.value->top() == 3.0 ? 0 : 1;
    wrong += equalDistinctions();
    GW("V15.2 building: drops, merges, distinct adjacent levels, refusals (wrong)", static_cast<double>(wrong), 0.0);
}

void t16Separated()
{
    setCase("t16Separated", 0, 0);
    long wrong = 0;
    const Region fp = discR(0, 0, 5);
    const LayeredSolid s = solidOf(makeLayeredSolid(Frame3(), {{0, 1, fp}, {2, 3, fp}}));
    noteSolid(s);
    wrong += s.size() == 2 ? 0 : 1;
    const Result3<Region> sec = sectionAt(s, 1.5);
    const Result3<Region> above = materialAbove(s, 1.5);
    wrong += sec.status == Status3::Ok && sec.hasValue() && sec.value->empty() ? 0 : 1;
    wrong += above.status == Status3::Ok && above.hasValue() && equalRegions(*above.value, fp) ? 0 : 1;
    const Result3<Region> top = sectionAt(s, 3.0), below = sectionBelow(s, 3.0);
    wrong += top.hasValue() && top.value->empty() ? 0 : 1;
    wrong += below.hasValue() && equalRegions(*below.value, fp) ? 0 : 1;
    wrong += sectionAt(s, 0.0).value.value_or(Region()).empty() ? 1 : 0;
    wrong += sectionAt(s, std::nextafter(0.0, -1.0)).value.value_or(fp).empty() ? 0 : 1;
    wrong += sectionAt(s, 1.0).value.value_or(fp).empty() ? 0 : 1;
    wrong += sectionBelow(s, 1.0).value.value_or(Region()).empty() ? 1 : 0;
    wrong += sectionBelow(s, 0.0).value.value_or(fp).empty() ? 0 : 1;
    wrong += materialAbove(s, 3.0).value.value_or(fp).empty() ? 0 : 1;
    wrong += materialAbove(s, std::nextafter(3.0, 0.0)).value.value_or(Region()).empty() ? 1 : 0;
    wrong += materialAbove(s, -100.0).value.value_or(Region()).empty() ? 1 : 0;
    // airAbove over a window larger than the footprint: the window minus the footprint.
    const Region win = rectR(-10, -10, 10, 10);
    const Result3<Region> air = airAbove(s, 1.5, win);
    const double want = 400.0 - kPi * 25.0;
    wrong += air.hasValue() && std::fabs(air.value->area() - want) <= 1e-9 * want ? 0 : 1;
    const Result3<Region> air2 = airAbove(s, 3.0, win);
    wrong += air2.hasValue() && equalRegions(*air2.value, win) ? 0 : 1;
    std::printf("V16.2: sectionAt(1.5) %s, materialAbove(1.5) area %.15g (pi 25 = %.15g)\n",
                sec.hasValue() && sec.value->empty() ? "empty" : "NOT EMPTY", above.hasValue() ? above.value->area() : -1.0,
                kPi * 25.0);
    GW("V16.2 separated slabs: sectionAt empty, materialAbove the footprint (wrong)", static_cast<double>(wrong), 0.0);
}

void t16Queries(std::uint64_t seed, long count, const Pool& pool)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setCase("t16Queries", seed, c);
        Rng r = rng.fork(static_cast<std::uint64_t>(c));
        const LayeredSolid s = randomSolid(r, pool);
        noteSolid(s);
        long wrong = 0;
        const std::vector<double> qs = queryLevels(levelsOf(s));
        for (double z : qs) {
            const Result3<Region> at = sectionAt(s, z), below = sectionBelow(s, z);
            const Region* oa = oracleAt(s, z);
            const Region* ob = oracleBelow(s, z);
            wrong += at.status == Status3::Ok && at.hasValue() &&
                             (oa ? equalRegions(*at.value, *oa) : at.value->empty())
                         ? 0
                         : 1;
            wrong += below.status == Status3::Ok && below.hasValue() &&
                             (ob ? equalRegions(*below.value, *ob) : below.value->empty())
                         ? 0
                         : 1;
        }
        GW("V16.1 sectionAt and sectionBelow below, at and above every level (wrong)", static_cast<double>(wrong), 0.0);
        // materialAbove and airAbove at a few of the levels.
        const Region window = rectR(-3, -2, 13, 12);
        for (int j = 0; j < 4 && !qs.empty(); ++j) {
            const double z = qs[static_cast<std::size_t>(r.range(0, static_cast<int>(qs.size()) - 1))];
            const std::vector<const Region*> sel = oracleAbove(s, z);
            const Result3<Region> m = materialAbove(s, z);
            const Result3<Region> air = airAbove(s, z, window);
            if (!CHECK(m.hasValue() && air.hasValue()))
                continue;
            const double eps = m.tolerance.length;
            bool allEqual = !sel.empty();
            for (const Region* x : sel)
                allEqual = allEqual && equalRegions(*x, *sel.front());
            long mw = 0;
            if (sel.empty())
                mw += m.value->empty() ? 0 : 1;
            else if (allEqual)
                mw += equalRegions(*m.value, *sel.front()) ? 0 : 1;
            // Points away from the selected curves: exact membership.
            std::vector<const Region*> withWin = sel;
            withWin.push_back(&window);
            for (int k = 0; k < 60; ++k) {
                const Point p{r.uniform(-4, 14), r.uniform(-3, 13)};
                if (farFrom(sel, p, 4 * eps)) {
                    bool any = false;
                    for (const Region* x : sel)
                        any = any || inside(x, p);
                    mw += inside(&*m.value, p) == any ? 0 : 1;
                }
                if (farFrom(withWin, p, 8 * air.tolerance.length)) {
                    bool any = false;
                    for (const Region* x : sel)
                        any = any || inside(x, p);
                    mw += inside(&*air.value, p) == (inside(&window, p) && !any) ? 0 : 1;
                }
            }
            GW("V16.3 materialAbove: selection and exact membership away from 4 eps (wrong)", static_cast<double>(mw), 0.0);
            double worst = 0.0;
            for (const Point& p : boundarySamples(*m.value))
                worst = std::max(worst, distanceToAny(sel, p));
            if (!m.value->empty())
                GW("V16.3 materialAbove boundary within 4 eps of a selected curve (eps)", worst / eps, 4.0);
            double worstAir = 0.0;
            for (const Point& p : boundarySamples(*air.value))
                worstAir = std::max(worstAir, distanceToAny(withWin, p));
            if (!air.value->empty())
                GW("V16.4 airAbove boundary within 8 eps of a window or selected curve (eps)",
                   worstAir / air.tolerance.length, 8.0);
        }
    }
}

// ---- V17: volume.

// Twice the error against twice the bound 2^-53 |V| + 2^-1075 (2^-1075 is not a double).
const char* const kV171 = "V17.1 volume: the exact sum of the stored terms rounded once (twice the error, 2^-52 |V| + 2^-1074)";

void t17Volume(std::uint64_t seed, long count, const Pool& pool)
{
    setCase("t17Volume", seed, -1);
    // Fixed solids against closed forms.
    struct Fixed {
        const char* name;
        LayeredSolid s;
        DD exact;           // the exact volume of the exact geometry (polygons: the stored areas are exact)
        double sizes;       // S of G11 for each slab's region (the sizes of its arc terms)
        bool polygon;
    };
    std::vector<Fixed> fx;
    const double ulp1 = std::nextafter(1.0, 2.0) - 1.0;
    fx.push_back({"integer prisms", solidOf(makeLayeredSolid(Frame3(), {{-3, -1, rectR(0, 0, 7, 3)}, {-1, 2.5, rectR(1, 1, 4, 9)}})),
                  DD(21.0 * 2.0 + 24.0 * 3.5), 0.0, true});
    const DD ddPi(3.141592653589793, 1.2246467991473532e-16, 0);
    // A circle is two half arcs: each arc term is a half disc, S = pi r^2.
    fx.push_back({"cylinder", prism(discR(3, -2, 7), -4, 6), ddPi * DD(49.0) * DD(10.0), kPi * 49.0, false});
    fx.push_back({"ring", prism(subtract(discR(0, 0, 10), discR(0, 0, 4)), 0, 0.25), ddPi * DD(84.0) * DD(0.25),
                  kPi * (100.0 + 16.0), false});
    fx.push_back({"one ulp thick", prism(rectR(0, 0, 3, 3), 1.0, 1.0 + ulp1), DD(9.0) * DD(ulp1), 0.0, true});
    // A volume below 2^-1022: area 3 2^-400 times a thickness near 2^-660 (the region itself is
    // inside the planar domain; the product is subnormal and rounds).
    const double side = 0x1p-200, thin = 0x1.123456789abcdp-660;
    fx.push_back({"subnormal volume", prism(rectR(0, 0, side, 3 * side), 0, thin), DD(0.0), 0.0, true});
    long wrong = 0;
    for (const Fixed& f : fx) {
        noteSolid(f.s);
        const Result3<double> v = volume(f.s);
        if (!CHECK(v.hasValue()))
            continue;
        std::vector<Product> ps;
        for (const Slab3& x : f.s.slabs()) {
            ps.push_back({1, x.region.area(), x.zHigh});
            ps.push_back({-1, x.region.area(), x.zLow});
        }
        const double exactStored = exactSum(ps);
        ps.push_back({-1, *v.value, 1.0});
        const double err = std::fabs(exactSum(ps));
        GW(kV171, 2.0 * err, 2.0 * kU * std::fabs(exactStored) + 0x1p-1074);
        double sizeTerm = 0.0;
        for (const Slab3& x : f.s.slabs()) {
            sizeTerm += (x.zHigh - x.zLow) * 1e-13 * (std::fabs(x.region.area()) + f.sizes) + std::ldexp(x.zHigh - x.zLow, -1075);
        }
        const double ref = f.polygon ? exactStored : static_cast<double>(f.exact);
        const double errExact = f.polygon ? err : std::fabs(static_cast<double>(DD(*v.value) - f.exact));
        // Doubled, so that the 2^-1075 of the bound is a double.
        const double bound = 2.0 * sizeTerm + 2.0 * kU * std::fabs(ref) + 0x1p-1074;
        GW("V17.1 volume against the exact geometry (twice the error, twice the V17 bound)", 2.0 * errExact, bound);
        std::printf("V17.1 %s: volume %a (%.17g), exact %.17g, error %.3g, bound %.3g\n", f.name, *v.value, *v.value, ref,
                    errExact, bound);
        if (f.polygon && f.exact.hi != 0.0)
            wrong += *v.value == static_cast<double>(f.exact) ? 0 : 1;
    }
    wrong += volume(LayeredSolid()).value.value_or(1.0) == 0.0 ? 0 : 1;
    GW("V17.1 exact volumes of integer prisms and the empty solid (wrong)", static_cast<double>(wrong), 0.0);
    // Random stacks: the stored terms rounded once.
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setCase("t17Volume", seed, c);
        Rng r = rng.fork(static_cast<std::uint64_t>(c));
        const LayeredSolid s = randomSolid(r, pool);
        const Result3<double> v = volume(s);
        if (!CHECK(v.hasValue()))
            continue;
        std::vector<Product> ps;
        for (const Slab3& x : s.slabs()) {
            ps.push_back({1, x.region.area(), x.zHigh});
            ps.push_back({-1, x.region.area(), x.zLow});
        }
        const double exactStored = exactSum(ps);
        ps.push_back({-1, *v.value, 1.0});
        GW(kV171, 2.0 * std::fabs(exactSum(ps)), 2.0 * kU * std::fabs(exactStored) + 0x1p-1074);
    }
    // Many slabs of every scale: thousands of distinct levels, areas from 2^-100 to 2^100.
    {
        setCase("t17Volume many", seed, 0);
        std::vector<Slab3> slabs;
        Rng r(seed + 99);
        double z = -1000.0;
        for (int i = 0; i < 3000; ++i) {
            const double side = std::ldexp(1.0 + r.uniform(), r.range(-50, 50));
            Slab3 x;
            x.zLow = z;
            z = (i % 7 == 0) ? std::nextafter(z, kInf) : z + r.uniform(0.001, 3.0);
            x.zHigh = z;
            x.region = rectR(0, 0, side, r.uniform(0.5, 2.0) * side);
            slabs.push_back(x);
            if (r.coin(0.3))
                z = z + 1.0;   // a gap
        }
        const LayeredSolid s = solidOf(makeLayeredSolid(Frame3(), slabs));
        noteSolid(s);
        const Result3<double> v = volume(s);
        std::vector<Product> ps;
        for (const Slab3& x : s.slabs()) {
            ps.push_back({1, x.region.area(), x.zHigh});
            ps.push_back({-1, x.region.area(), x.zLow});
        }
        const double exactStored = exactSum(ps);
        ps.push_back({-1, v.value.value_or(0.0), 1.0});
        GW(kV171, 2.0 * std::fabs(exactSum(ps)), 2.0 * kU * std::fabs(exactStored) + 0x1p-1074);
        std::printf("V17.1: %zu slabs, volume %.17g\n", s.size(), v.value.value_or(0.0));
    }
}

// The refinement of two solids' levels with their regions over each interval.
struct Interval3 {
    double lo, hi;
    const Region* a;
    const Region* b;
};

std::vector<Interval3> refinement(const LayeredSolid& a, const LayeredSolid& b)
{
    std::vector<double> l = levelsOf(a), lb = levelsOf(b);
    l.insert(l.end(), lb.begin(), lb.end());
    std::sort(l.begin(), l.end());
    l.erase(std::unique(l.begin(), l.end()), l.end());
    std::vector<Interval3> out;
    for (std::size_t i = 0; i + 1 < l.size(); ++i)
        out.push_back({l[i], l[i + 1], oracleAt(a, l[i]), oracleAt(b, l[i])});
    return out;
}

void t17InclusionExclusion(std::uint64_t seed, long count, const Pool& pool)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setCase("t17InclusionExclusion", seed, c);
        Rng r = rng.fork(static_cast<std::uint64_t>(c));
        const LayeredSolid a = randomSolid(r, pool), b = randomSolid(r, pool);
        const Result3<LayeredSolid> u = unite(a, b), n = intersect(a, b);
        if (!CHECK(u.hasValue() && n.hasValue()))
            continue;
        const double va = *volume(a).value, vb = *volume(b).value;
        const double vu = *volume(*u.value).value, vn = *volume(*n.value).value;
        const double eps = u.tolerance.length;
        double bound = 0.0;
        for (const Interval3& iv : refinement(a, b)) {
            const double t = iv.hi - iv.lo;
            const double P = (iv.a ? perimeter(*iv.a) : 0.0) + (iv.b ? perimeter(*iv.b) : 0.0);
            const double C = static_cast<double>((iv.a ? iv.a->size() : 0) + (iv.b ? iv.b->size() : 0));
            bound += t * (16.0 * eps * P + 32.0 * kPi * eps * eps * C);
        }
        bound += volumeBound(a, va) + volumeBound(b, vb) + volumeBound(*u.value, vu) + volumeBound(*n.value, vn);
        bound *= 1.0 + 0x1p-40;
        const double lhs = std::fabs(((vu + vn) - va) - vb);
        // The sum itself rounds: four values of size at most V, three additions.
        const double sumRounding = 4.0 * kU * (std::fabs(vu) + std::fabs(vn) + std::fabs(va) + std::fabs(vb));
        GW("V17.2 inclusion-exclusion |V(AuB) + V(AnB) - V(A) - V(B)|", lhs, bound + sumRounding);
    }
}

// ---- V18: Booleans.

long g_levelWrong = 0;
long g_memberPoints = 0;

// Every check of a Boolean's result against its operands (V15.3, V18.1, V18.2).
void checkBoolean(BoolOp op, const LayeredSolid& a, const LayeredSolid& b, const Result3<LayeredSolid>& res, Rng& r)
{
    if (!CHECK_MSG(res.hasValue(), opName(op)))
        return;
    const LayeredSolid& s = *res.value;
    noteSolid(s);
    const double eps = res.tolerance.length;
    // V15.3: every level is an operand level.
    std::vector<double> ol = levelsOf(a), lb = levelsOf(b);
    ol.insert(ol.end(), lb.begin(), lb.end());
    for (double z : levelsOf(s))
        g_levelWrong += std::find(ol.begin(), ol.end(), z) != ol.end() ? 0 : 1;
    // V18.1: membership away from the operands' curves, at random points and at levels below,
    // at and above every event.
    std::vector<double> qs = queryLevels(ol);
    for (int k = 0; k < 6; ++k)
        qs.push_back(r.uniform(-3, 8));
    long wrong = 0;
    for (double z : qs) {
        const Region* ra = oracleAt(a, z);
        const Region* rb = oracleAt(b, z);
        const Region* rs = oracleAt(s, z);
        const std::vector<const Region*> ops = {ra, rb};
        std::vector<Point> pts;
        for (int k = 0; k < 12; ++k)
            pts.push_back(Point{r.uniform(-2, 13), r.uniform(-2, 12)});
        // Points just beyond 4 eps of an operand curve, on both sides.
        for (const Region* x : ops) {
            if (x == nullptr || z != std::floor(z))
                continue;
            const std::vector<Point> bs = boundarySamples(*x);
            for (std::size_t k = 0; k < bs.size(); k += 3) {
                const double d = (4.0 + 4.0 * r.uniform()) * eps;
                pts.push_back(Point{bs[k].x + d, bs[k].y});
                pts.push_back(Point{bs[k].x - d, bs[k].y});
                pts.push_back(Point{bs[k].x, bs[k].y + d});
                pts.push_back(Point{bs[k].x, bs[k].y - d});
            }
        }
        for (const Point& p : pts) {
            if (!farFrom(ops, p, 4 * eps))
                continue;
            ++g_memberPoints;
            wrong += inside(rs, p) == boolOf(op, inside(ra, p), inside(rb, p)) ? 0 : 1;
        }
    }
    GW("V18.1 membership away from 4 eps is the Boolean of the operands' (wrong)", static_cast<double>(wrong), 0.0);
    // V18.2: result boundaries near operand curves.
    for (const Slab3& x : s.slabs()) {
        const std::vector<const Region*> ops = {oracleAt(a, x.zLow), oracleAt(b, x.zLow)};
        double worst = 0.0;
        for (const Point& p : boundarySamples(x.region))
            worst = std::max(worst, distanceToAny(ops, p));
        GW("V18.2 result boundary within 4 eps of an operand curve (eps)", eps > 0.0 ? worst / eps : worst, 4.0);
    }
}

void t18Fixed()
{
    setCase("t18Fixed", 0, 0);
    Rng r(20261218);
    long wrong = 0;
    const BoolOp ops[] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};
    struct Case {
        const char* name;
        LayeredSolid a, b;
        double vu, vn, vd, vx;     // exact volumes of union, intersection, difference, xor (NaN: not closed)
    };
    const Region sq = rectR(0, 0, 4, 4);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double ulp0 = std::nextafter(0.0, 1.0);
    std::vector<Case> cs;
    cs.push_back({"disjoint in XY", prism(rectR(0, 0, 2, 2), 0, 1), prism(rectR(3, 3, 5, 5), 0, 1), 8, 0, 4, 8});
    cs.push_back({"disjoint in Z", prism(sq, 0, 1), prism(sq, 2, 3), 32, 0, 16, 32});
    cs.push_back({"touching faces in Z", prism(sq, 0, 1), prism(sq, 1, 2), 32, 0, 16, 32});
    cs.push_back({"touching faces in XY", prism(rectR(0, 0, 1, 1), 0, 1), prism(rectR(1, 0, 2, 1), 0, 1), 2, 0, 1, 2});
    cs.push_back({"touching edges", prism(rectR(0, 0, 1, 1), 0, 1), prism(rectR(1, 1, 2, 2), 1, 2), 2, 0, 1, 2});
    cs.push_back({"nested", prism(rectR(0, 0, 10, 10), 0, 4), prism(rectR(2, 2, 6, 6), 1, 3), 400, 32, 368, 368});
    cs.push_back({"overlapping", prism(rectR(0, 0, 4, 4), 0, 4), prism(rectR(2, 2, 6, 6), 2, 6), 64 + 64 - 8, 8, 56, 112});
    cs.push_back({"coincident", prism(sq, 0, 2), prism(sq, 0, 2), 32, 32, 0, 0});
    cs.push_back({"coincident built twice", prism(rectR(0, 0, 4, 4), 0, 2), prism(rectR(0, 0, 4, 4), 0, 2), 32, 32, 0, 0});
    cs.push_back({"through hole", prism(rectR(0, 0, 10, 10), 0, 5), prism(discR(5, 5, 2), -1, 6), nan, nan, nan, nan});
    cs.push_back({"thin floor", prism(rectR(0, 0, 10, 10), 0, 5), prism(rectR(2, 2, 8, 8), ulp0, 6),
                  500 + 36, 36 * (5 - ulp0), 500 - 36 * (5 - ulp0), nan});
    cs.push_back({"empty and a solid", LayeredSolid(), prism(sq, 0, 2), 32, 0, 0, 32});
    cs.push_back({"a solid and empty", prism(sq, 0, 2), LayeredSolid(), 32, 0, 32, 32});
    cs.push_back({"both empty", LayeredSolid(), LayeredSolid(), 0, 0, 0, 0});
    cs.push_back({"adjacent doubles", prism(sq, 0, 1), prism(rectR(1, 1, 3, 3), std::nextafter(1.0, 0.0), std::nextafter(1.0, 2.0)),
                  nan, nan, nan, nan});
    for (const Case& c : cs) {
        for (BoolOp op : ops) {
            const Result3<LayeredSolid> res = boolean(op, c.a, c.b);
            checkBoolean(op, c.a, c.b, res, r);
            if (!res.hasValue()) {
                ++wrong;
                continue;
            }
            const double want = op == BoolOp::Union ? c.vu : op == BoolOp::Intersection ? c.vn : op == BoolOp::Difference ? c.vd : c.vx;
            const double v = *volume(*res.value).value;
            if (!std::isnan(want)) {
                const bool ok = v == want || std::fabs(v - want) <= volumeBound(*res.value, v);
                if (!ok)
                    std::printf("V18.3 %s %s: volume %.17g, expected %.17g\n", c.name, opName(op), v, want);
                wrong += ok ? 0 : 1;
            }
            // Zero-volume contacts: nothing of zero volume, no empty slab.
            if (want == 0.0)
                wrong += res.value->empty() ? 0 : 1;
        }
    }
    // Algebraic results: bit for bit.
    {
        const LayeredSolid a = prism(discR(0, 0, 3), 0, 2);
        const Result3<LayeredSolid> u1 = unite(a, LayeredSolid()), u2 = unite(LayeredSolid(), a);
        const Result3<LayeredSolid> d1 = subtract(a, LayeredSolid()), x1 = exclusiveOr(LayeredSolid(), a);
        const Result3<LayeredSolid> self = unite(a, a), selfn = intersect(a, a), selfd = subtract(a, a);
        wrong += u1.hasValue() && *u1.value == a && u1.nested.empty() ? 0 : 1;
        wrong += u2.hasValue() && *u2.value == a && u2.nested.empty() ? 0 : 1;
        wrong += d1.hasValue() && *d1.value == a ? 0 : 1;
        wrong += x1.hasValue() && *x1.value == a ? 0 : 1;
        wrong += self.hasValue() && *self.value == a && self.nested.empty() ? 0 : 1;
        wrong += selfn.hasValue() && *selfn.value == a ? 0 : 1;
        wrong += selfd.hasValue() && selfd.value->empty() ? 0 : 1;
        // Touching faces of one region make one slab: the face is no contact.
        const Result3<LayeredSolid> t = unite(prism(sq, 0, 1), prism(sq, 1, 2));
        wrong += t.hasValue() && t.value->size() == 1 && t.value->bottom() == 0.0 && t.value->top() == 2.0 ? 0 : 1;
    }
    // A through hole: every section of the difference has the hole.
    {
        const LayeredSolid block = prism(rectR(0, 0, 10, 10), 0, 5);
        const Result3<LayeredSolid> d = subtract(block, prism(discR(5, 5, 2), -1, 6));
        wrong += d.hasValue() && d.value->size() == 1 && d.value->slabs()[0].region.size() == 2 ? 0 : 1;
        if (d.hasValue()) {
            const double v = *volume(*d.value).value;
            const double want = 500.0 - 5.0 * kPi * 4.0;
            GW("V18.3 through hole volume (V17 bound)", std::fabs(v - want), volumeBound(*d.value, v) + 5.0 * 1e-13 * 2.0 * kPi * 4.0);
            wrong += locate(*sectionAt(*d.value, 2.5).value, Point{5, 5}, 0.0) == Location::Outside ? 0 : 1;
        }
        // A thin floor one ulp thick stays a slab of its own.
        const double ulp0b = std::nextafter(0.0, 1.0);
        const Result3<LayeredSolid> f = subtract(block, prism(rectR(2, 2, 8, 8), ulp0b, 6));
        wrong += f.hasValue() && f.value->size() == 2 && f.value->slabs()[0].zHigh == ulp0b ? 0 : 1;
        if (f.hasValue()) {
            wrong += equalRegions(*sectionAt(*f.value, 0.0).value, block.slabs()[0].region) ? 0 : 1;
            wrong += sectionAt(*f.value, ulp0b).value->size() == 2 ? 0 : 1;
        }
    }
    GW("V18.3 closed forms, contacts and algebraic results (wrong)", static_cast<double>(wrong), 0.0);
}

// V18.3 at the lower end of the domain: two overlapping square prisms of scale S = 2^k down to
// 2^-250 (boxes of work of half diagonal 3 sqrt(2) S and more), where the automatic tolerance
// M 2^-32 is below 2^-250, the smallest eps a caller may give a planar operation. Every
// Boolean, materialAbove and airAbove gives Ok with the exact volume or area (integer squares).
void t18Small()
{
    long wrong = 0;
    for (int k = -250; k <= -196; ++k) {
        setCase("t18Small", 0, k);
        const double S = std::ldexp(1.0, k);
        const LayeredSolid a = prism(rectR(0, 0, 4 * S, 4 * S), 0, 2 * S);
        const LayeredSolid b = prism(rectR(2 * S, 2 * S, 6 * S, 6 * S), S, 3 * S);
        const double S3 = S * S * S;
        const struct {
            BoolOp op;
            double v;
        } want[] = {{BoolOp::Union, 60 * S3}, {BoolOp::Intersection, 4 * S3}, {BoolOp::Difference, 28 * S3},
                    {BoolOp::Xor, 56 * S3}};
        LayeredSolid both;
        for (const auto& w : want) {
            const Result3<LayeredSolid> r = boolean(w.op, a, b);
            wrong += r.hasValue() && r.status == Status3::Ok && *volume(*r.value).value == w.v ? 0 : 1;
            if (w.op == BoolOp::Union && r.hasValue())
                both = *r.value;
        }
        // Two distinct regions above 0: their union, 28 S^2; the air of an 8 S window: 36 S^2.
        const Result3<Region> ma = materialAbove(both, 0.0);
        wrong += ma.hasValue() && ma.status == Status3::Ok && ma.value->area() == 28 * S * S ? 0 : 1;
        const Result3<Region> air = airAbove(both, 0.0, rectR(-S, -S, 7 * S, 7 * S));
        wrong += air.hasValue() && air.status == Status3::Ok && air.value->area() == 36 * S * S ? 0 : 1;
    }
    GW("V18.3 Booleans and queries at the lower end of the domain (scales 2^-250 to 2^-196) exact (wrong)",
       static_cast<double>(wrong), 0.0);
}

void t18Random(std::uint64_t seed, long count, const Pool& pool)
{
    Rng rng(seed);
    const BoolOp ops[] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};
    for (long c = 0; c < count; ++c) {
        setCase("t18Random", seed, c);
        Rng r = rng.fork(static_cast<std::uint64_t>(c));
        const LayeredSolid a = randomSolid(r, pool), b = randomSolid(r, pool);
        const BoolOp op = ops[r.range(0, 3)];
        checkBoolean(op, a, b, boolean(op, a, b), r);
    }
    GW("V15.3 every result level is an operand level (wrong)", static_cast<double>(g_levelWrong), 0.0);
    std::printf("V18.1: %ld points classified away from 4 eps\n", g_memberPoints);
}

// ---- V19: transactions, caps and reports.

void t19Transactions()
{
    setCase("t19Transactions", 0, 0);
    long wrong = 0;
    // Five intervals of work: [0,1) a, [1,2) both, [2,3) a, [3,4) both, [4,5) b.
    const LayeredSolid a = solidOf(makeLayeredSolid(Frame3(), {{0, 3, rectR(0, 0, 6, 6)}, {3, 4, discR(3, 3, 3)}}));
    const LayeredSolid b = solidOf(makeLayeredSolid(Frame3(), {{1, 2, discR(6, 6, 2)}, {3, 5, rectR(2, 2, 8, 8)}}));
    const BoolOp ops[] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};
    long injected = 0;
    for (BoolOp op : ops) {
        const Result3<LayeredSolid> clean = boolean(op, a, b);
        wrong += clean.hasValue() && clean.status == Status3::Ok ? 0 : 1;
        for (std::int64_t k = 0; k < 5; ++k) {
            for (Status st : {Status::Fallback, Status::InvalidInput, Status::Repaired}) {
                detail3::LayeredFaultForTest f;
                f.slab = k;
                f.status = st;
                detail3::setLayeredFaultForTest(f);
                const Result3<LayeredSolid> res = boolean(op, a, b);
                LayeredSolid target = a;
                const Result3<std::size_t> ap = applyBoolean(target, op, b);
                detail3::setLayeredFaultForTest(detail3::LayeredFaultForTest());
                ++injected;
                if (st == Status::Repaired) {
                    wrong += res.hasValue() && res.status == Status3::Repaired && clean.hasValue() && *res.value == *clean.value ? 0 : 1;
                    wrong += ap.hasValue() && clean.hasValue() && target == *clean.value ? 0 : 1;
                    continue;
                }
                const Reason3 want = st == Status::Fallback ? Reason3::NestedFallback : Reason3::NestedInvalidInput;
                wrong += !res.hasValue() && res.status == Status3::NumericFailure && res.reason == want && res.slab == k ? 0 : 1;
                wrong += !ap.hasValue() && ap.slab == k && target == a ? 0 : 1;
                // The failing slab's report is kept, and those before it.
                bool found = false;
                for (const NestedReport& n : res.nested)
                    found = found || (n.slab == k && n.report.status == st);
                wrong += found ? 0 : 1;
            }
        }
    }
    GW("V19.1 an injected failure in any slab publishes nothing and names it (wrong)", static_cast<double>(wrong), 0.0);
    std::printf("V19.1: %ld injected failures\n", injected);
    // An injected allocation failure in the middle slab.
    long allocWrong = 0;
    for (BoolOp op : ops) {
        LayeredSolid target = a;
        const LayeredSolid before = target;
        detail3::LayeredFaultForTest f;
        f.slab = 2;
        f.badAlloc = true;
        detail3::setLayeredFaultForTest(f);
        bool thrown = false;
        try {
            (void)applyBoolean(target, op, b);
        } catch (const std::bad_alloc&) {
            thrown = true;
        }
        detail3::setLayeredFaultForTest(detail3::LayeredFaultForTest());
        allocWrong += thrown && target == before ? 0 : 1;
    }
    GW("V19.2 an allocation failure in a middle slab leaves the solid unchanged (wrong)", static_cast<double>(allocWrong), 0.0);
    // Caps.
    long capWrong = 0;
    for (BoolOp op : ops) {
        const Result3<LayeredSolid> full = boolean(op, a, b);
        if (!full.hasValue() || full.value->empty())
            continue;
        const std::int64_t n = static_cast<std::int64_t>(full.value->size());
        Limits3 lim;
        lim.slabs = n;
        const Result3<LayeredSolid> at = boolean(op, a, b, Options3(), lim);
        capWrong += at.hasValue() && *at.value == *full.value ? 0 : 1;
        lim.slabs = n - 1;
        if (n > 1) {
            LayeredSolid target = a;
            const Result3<std::size_t> below = applyBoolean(target, op, b, Options3(), lim);
            capWrong += !below.hasValue() && below.status == Status3::ResourceLimit && below.slab >= 0 && target == a ? 0 : 1;
        }
        Limits3 lb;
        lb.bytes = storedBytes(*full.value);
        const Result3<LayeredSolid> atB = boolean(op, a, b, Options3(), lb);
        capWrong += atB.hasValue() ? 0 : 1;
        lb.bytes -= 1;
        const Result3<LayeredSolid> belowB = boolean(op, a, b, Options3(), lb);
        capWrong += !belowB.hasValue() && belowB.status == Status3::ResourceLimit ? 0 : 1;
    }
    {
        Limits3 lim;
        lim.slabs = 1;
        const Result3<LayeredSolid> two = makeLayeredSolid(Frame3(), {{0, 1, rectR(0, 0, 1, 1)}, {2, 3, rectR(0, 0, 1, 1)}}, lim);
        capWrong += !two.hasValue() && two.status == Status3::ResourceLimit ? 0 : 1;
        const Result3<LayeredSolid> merged =
            makeLayeredSolid(Frame3(), {{0, 1, rectR(0, 0, 1, 1)}, {1, 3, rectR(0, 0, 1, 1)}}, lim);
        capWrong += merged.hasValue() ? 0 : 1;
        Limits3 lb;
        lb.bytes = storedBytes(prism(rectR(0, 0, 1, 1), 0, 1)) - 1;
        capWrong += !extrude(rectR(0, 0, 1, 1), 0, 1, Frame3(), lb).hasValue() ? 0 : 1;
        // The refusal names the caller's slab beyond the cap.
        capWrong += two.slab == 1 ? 0 : 1;
        // A run of three touching equal regions is counted as the one slab it becomes.
        const Region sq = rectR(0, 0, 2, 2);
        const std::vector<Slab3> run = {{0, 1, sq}, {1, 2, sq}, {2, 3, sq}};
        const Result3<LayeredSolid> one = makeLayeredSolid(Frame3(), run);
        if (CHECK(one.hasValue() && one.value->size() == 1)) {
            const std::int64_t need = storedBytes(*one.value);
            capWrong += makeLayeredSolid(Frame3(), run, lim).hasValue() ? 0 : 1;
            Limits3 lr;
            lr.bytes = need;
            capWrong += makeLayeredSolid(Frame3(), run, lr).hasValue() ? 0 : 1;
            lr.bytes = need - 1;
            const Result3<LayeredSolid> under = makeLayeredSolid(Frame3(), run, lr);
            capWrong += !under.hasValue() && under.status == Status3::ResourceLimit && under.slab == 0 ? 0 : 1;
            // A Boolean whose result slab is merged from three intervals: counted once.
            const LayeredSolid ends = solidOf(makeLayeredSolid(Frame3(), {{0, 1, sq}, {2, 3, sq}}));
            const LayeredSolid middle = prism(sq, 1, 2);
            const Result3<LayeredSolid> u = unite(ends, middle, Options3(), lr);
            capWrong += !u.hasValue() && u.status == Status3::ResourceLimit ? 0 : 1;
            lr.bytes = need;
            const Result3<LayeredSolid> u1 = unite(ends, middle, Options3(), lr);
            capWrong += u1.hasValue() && *u1.value == *one.value ? 0 : 1;
            const Result3<LayeredSolid> u2 = unite(ends, middle, Options3(), lim);
            capWrong += u2.hasValue() && *u2.value == *one.value ? 0 : 1;
        }
    }
    GW("V19.3 caps on slabs and bytes: refused below, accepted at the count (wrong)", static_cast<double>(capWrong), 0.0);
    // Reports.
    long repWrong = 0;
    {
        const Result3<LayeredSolid> res = boolean(BoolOp::Union, a, b);
        // Planar unions in the two intervals covered by both operands, nothing else.
        repWrong += res.nested.size() == 2 && res.nested[0].slab == 1 && res.nested[1].slab == 3 ? 0 : 1;
        repWrong += res.totals.eps == res.tolerance.length ? 0 : 1;
        for (const NestedReport& n : res.nested)
            repWrong += n.report.eps == res.tolerance.length ? 0 : 1;
    }
    GW("V19.4 every planar report kept with its slab (wrong)", static_cast<double>(repWrong), 0.0);
}

// ---- V26: determinism and threads.

void serialise(const LayeredSolid& s, std::vector<double>& out)
{
    out.push_back(static_cast<double>(s.size()));
    for (const Slab3& x : s.slabs()) {
        out.push_back(x.zLow);
        out.push_back(x.zHigh);
        for (const Contour& c : x.region.contours())
            for (const Vertex& v : c.path.v) {
                out.push_back(v.p.x);
                out.push_back(v.p.y);
                out.push_back(v.bulge);
            }
    }
}

std::vector<double> workload(std::uint64_t seed, const Pool& pool)
{
    Rng rng(seed);
    std::vector<double> out;
    const BoolOp ops[] = {BoolOp::Union, BoolOp::Intersection, BoolOp::Difference, BoolOp::Xor};
    for (int c = 0; c < 12; ++c) {
        const LayeredSolid a = randomSolid(rng, pool), b = randomSolid(rng, pool);
        for (BoolOp op : ops) {
            const Result3<LayeredSolid> r = boolean(op, a, b);
            out.push_back(static_cast<double>(r.status));
            if (r.hasValue()) {
                serialise(*r.value, out);
                out.push_back(volume(*r.value).value.value_or(-1.0));
            }
        }
        const Result3<Region> m = materialAbove(a, 0.5);
        out.push_back(m.hasValue() ? m.value->area() : -1.0);
    }
    return out;
}

void t26Threads(std::uint64_t seed, const Pool& pool)
{
    setCase("t26Threads", seed, 0);
    const std::vector<double> one = workload(seed, pool);
    const std::vector<double> again = workload(seed, pool);
    GW("V26 the same calls twice give the same bits (differing)", one == again ? 0.0 : 1.0, 0.0);
    std::vector<std::vector<double>> results(8);
    std::vector<std::thread> threads;
    for (int i = 0; i < 8; ++i)
        threads.emplace_back([&results, &pool, i, seed] {
            for (int rep = 0; rep < 2; ++rep)
                results[static_cast<std::size_t>(i)] = workload(seed, pool);
        });
    for (std::thread& t : threads)
        t.join();
    long differ = 0;
    for (const std::vector<double>& x : results)
        differ += x == one ? 0 : 1;
    GW("V26 8 threads give the results of one (differing)", static_cast<double>(differ), 0.0);
}

// ---- V27: invalid requests, valid empty results, frames.

template <class T>
bool refusedAs(const Result3<T>& r, Status3 st, Reason3 why)
{
    return !r.hasValue() && r.status == st && r.reason == why;
}

void t27Discipline()
{
    setCase("t27Discipline", 0, 0);
    long wrong = 0;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const Region sq = rectR(0, 0, 1, 1);
    const LayeredSolid s = prism(sq, 0, 1);
    wrong += refusedAs(extrude(sq, nan, 1), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
    wrong += refusedAs(extrude(sq, 0, kInf), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
    wrong += refusedAs(extrude(sq, 0, std::nextafter(0x1p250, kInf)), Status3::InvalidInput, Reason3::OutsideDomain) ? 0 : 1;
    wrong += extrude(sq, -0x1p250, 0x1p250).hasValue() ? 0 : 1;
    wrong += refusedAs(extrude(sq, 1, 1), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
    wrong += refusedAs(extrude(sq, 2, 1), Status3::InvalidInput, Reason3::BadParameter) ? 0 : 1;
    // A region a planar operation refused.
    Path bad = rect(0, 0, 1, 1);
    bad.v[1].p.x = nan;
    const Region refusedRegion = makeRegion(bad);
    wrong += refusedRegion.status() == Status::InvalidInput ? 0 : 1;
    wrong += refusedAs(extrude(refusedRegion, 0, 1), Status3::InvalidInput, Reason3::UnusableRegion) ? 0 : 1;
    wrong += refusedAs(airAbove(s, 0, refusedRegion), Status3::InvalidInput, Reason3::UnusableRegion) ? 0 : 1;
    // Queries at invalid levels.
    wrong += refusedAs(sectionAt(s, nan), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
    wrong += refusedAs(sectionBelow(s, -kInf), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
    wrong += refusedAs(materialAbove(s, 0x1p251), Status3::InvalidInput, Reason3::OutsideDomain) ? 0 : 1;
    wrong += refusedAs(airAbove(s, nan, sq), Status3::InvalidInput, Reason3::NonFinite) ? 0 : 1;
    Options3 badEps;
    badEps.eps = -1.0;
    wrong += !materialAbove(s, 0, badEps).hasValue() && materialAbove(s, 0, badEps).status == Status3::InvalidInput ? 0 : 1;
    wrong += !boolean(BoolOp::Union, s, s, badEps).hasValue() ? 0 : 1;
    // Valid empty results.
    const Result3<LayeredSolid> e = extrude(Region(), 0, 1);
    wrong += e.status == Status3::Ok && e.hasValue() && e.value->empty() ? 0 : 1;
    wrong += sectionAt(s, 5).status == Status3::Ok && sectionAt(s, 5).value->empty() ? 0 : 1;
    wrong += materialAbove(s, 1).status == Status3::Ok && materialAbove(s, 1).value->empty() ? 0 : 1;
    wrong += airAbove(s, 0, Region()).status == Status3::Ok && airAbove(s, 0, Region()).value->empty() ? 0 : 1;
    wrong += volume(LayeredSolid()).status == Status3::Ok ? 0 : 1;
    const Result3<LayeredSolid> none = intersect(s, prism(sq, 2, 3));
    wrong += none.status == Status3::Ok && none.hasValue() && none.value->empty() ? 0 : 1;
    // Frames: equal frames built twice work together; different frames are refused, empty ones too.
    const Frame3 f1 = *makeFrame(Point3{1, 2, 3}, Vector3{0, 1, 1}, Vector3{1, 0, 0}).value;
    const Frame3 f1b = *makeFrame(Point3{1, 2, 3}, Vector3{0, 2, 2}, Vector3{3, 0, 0}).value;
    const Frame3 f2 = *makeFrame(Point3{1, 2, 3}, Vector3{0, 1, 1}, Vector3{1, 0, 1e-9}).value;
    const LayeredSolid p1 = prism(sq, 0, 1, f1), p1b = prism(rectR(0.5, 0, 2, 1), 0, 1, f1b), p2 = prism(sq, 0, 1, f2);
    const Result3<LayeredSolid> together = unite(p1, p1b);
    wrong += together.hasValue() && together.value->frame() == f1 && *volume(*together.value).value == 2.0 ? 0 : 1;
    wrong += refusedAs(unite(p1, p2), Status3::InvalidInput, Reason3::FrameMismatch) ? 0 : 1;
    wrong += refusedAs(unite(p1, LayeredSolid()), Status3::InvalidInput, Reason3::FrameMismatch) ? 0 : 1;
    wrong += unite(p1, LayeredSolid(f1)).hasValue() ? 0 : 1;
    LayeredSolid target = p1;
    wrong += !applyBoolean(target, BoolOp::Difference, p2).hasValue() && target == p1 ? 0 : 1;
    // A default Result3 holds nothing; texts exist for the reasons of this header.
    wrong += Result3<LayeredSolid>().hasValue() ? 1 : 0;
    for (Reason3 r : {Reason3::FrameMismatch, Reason3::NotSorted, Reason3::UnusableRegion})
        wrong += std::string(reasonText(r)) == "?" ? 1 : 0;
    GW("V27 invalid requests, valid empty results and frames (wrong)", static_cast<double>(wrong), 0.0);
}

// ---- Repeated queries (timing; caches are added only where this shows the need).

void benchQueries(const Pool& pool)
{
    std::vector<Slab3> slabs;
    for (int i = 0; i < 64; ++i)
        slabs.push_back({static_cast<double>(i), static_cast<double>(i) + 0.5,
                         pool.regions[static_cast<std::size_t>(i) % pool.regions.size()]});
    const LayeredSolid s = solidOf(makeLayeredSolid(Frame3(), slabs));
    const auto t0 = std::chrono::steady_clock::now();
    double acc = 0.0;
    for (int i = 0; i < 20000; ++i)
        acc += static_cast<double>(sectionAt(s, (i % 640) * 0.1).value->size());
    const auto t1 = std::chrono::steady_clock::now();
    for (int i = 0; i < 40; ++i)
        acc += materialAbove(s, i * 1.5).value->area();
    const auto t2 = std::chrono::steady_clock::now();
    for (int i = 0; i < 40; ++i)
        acc += volume(s).value.value_or(0.0);
    const auto t3 = std::chrono::steady_clock::now();
    const double us0 = std::chrono::duration<double, std::micro>(t1 - t0).count() / 20000.0;
    const double us1 = std::chrono::duration<double, std::micro>(t2 - t1).count() / 40.0;
    const double us2 = std::chrono::duration<double, std::micro>(t3 - t2).count() / 40.0;
    std::printf("BENCH 64 slabs: sectionAt %.2f us, materialAbove %.1f us, volume %.1f us (checksum %.6g)\n", us0, us1,
                us2, acc);
}

// ---- V16.5: materialAbove and airAbove over many distinct regions (unions in rounds of 16).

// The rounds of unions of d distinct regions: ceil(log16 d), 0 for d <= 1.
int unionRounds(std::size_t d)
{
    int rounds = 0;
    while (d > 1) {
        d = (d + 15) / 16;
        ++rounds;
    }
    return rounds;
}

void t16Grouped(std::uint64_t seed, long count)
{
    Rng rng(seed);
    for (long c = 0; c < count; ++c) {
        setCase("t16Grouped", seed, c);
        Rng r = rng.fork(static_cast<std::uint64_t>(c));
        const int d = c % 2 == 0 ? r.range(17, 32) : r.range(257, 400);
        std::vector<Slab3> slabs;
        for (int i = 0; i < d; ++i) {
            Region g = randomRegion(r);
            if (g.status() != Status::Ok && g.status() != Status::Repaired)
                continue;
            slabs.push_back({static_cast<double>(i), static_cast<double>(i) + 1.0, g});
        }
        const LayeredSolid s = solidOf(makeLayeredSolid(Frame3(), slabs));
        noteSolid(s);
        std::vector<const Region*> sel;
        for (const Slab3& x : s.slabs()) {
            bool seen = false;
            for (const Region* y : sel)
                seen = seen || equalRegions(*y, x.region);
            if (!seen)
                sel.push_back(&x.region);
        }
        const double L = static_cast<double>(unionRounds(sel.size()));
        const Region window = rectR(-3, -2, 13, 12);
        const Result3<Region> m = materialAbove(s, -1.0);
        const Result3<Region> air = airAbove(s, -1.0, window);
        if (!CHECK(m.hasValue() && air.hasValue()))
            continue;
        const double eps = m.tolerance.length, epsA = air.tolerance.length;
        std::vector<const Region*> withWin = sel;
        withWin.push_back(&window);
        long wrong = 0;
        for (int k = 0; k < 400; ++k) {
            const Point p{r.uniform(-4, 14), r.uniform(-3, 13)};
            bool any = false;
            for (const Region* x : sel)
                any = any || inside(x, p);
            if (farFrom(sel, p, 4 * L * eps))
                wrong += inside(&*m.value, p) == any ? 0 : 1;
            if (farFrom(withWin, p, 4 * (L + 1) * epsA))
                wrong += inside(&*air.value, p) == (inside(&window, p) && !any) ? 0 : 1;
        }
        GW("V16.5 many distinct regions: exact membership away from 4 L eps (wrong)", static_cast<double>(wrong), 0.0);
        double worst = 0.0;
        for (const Point& p : boundarySamples(*m.value))
            worst = std::max(worst, distanceToAny(sel, p));
        GW("V16.5 materialAbove of many regions: boundary within 4 L eps of a selected curve (eps)", worst / eps, 4.0 * L);
        double worstAir = 0.0;
        for (const Point& p : boundarySamples(*air.value))
            worstAir = std::max(worstAir, distanceToAny(withWin, p));
        if (!air.value->empty())
            GW("V16.5 airAbove of many regions: boundary within 4 (L + 1) eps (eps)", worstAir / epsA, 4.0 * (L + 1.0));
    }
}

// ---- V17.3: sums below 2^-1022 rounded once.

void t17Subnormal()
{
    setCase("t17Subnormal", 0, 0);
    using detail3::term;
    struct Case {
        std::vector<detail3::Term3> t;
        double want;
    };
    const double tiny = 0x1p-1074, low = 0x1p-1022;
    const std::vector<Case> cs = {
        {{term(1, 0.5, tiny), term(1, 0x1p-60, tiny)}, tiny},          // just above half an ulp: up
        {{term(1, 0.5, tiny), term(-1, 0x1p-60, tiny)}, 0.0},          // just below: down
        {{term(1, 0.5, tiny)}, 0.0},                                   // a tie: to even (0)
        {{term(1, 1.5, tiny)}, 2 * tiny},                              // a tie: to even (2)
        {{term(1, 2.5, tiny)}, 2 * tiny},
        {{term(-1, 0.75, tiny)}, -tiny},
        {{term(1, 0x1p-80, tiny)}, 0.0},                               // far below 2^-1075
        {{term(1, 0x1.fffffffffffffp-1, low)}, low},                   // (2^53 - 1) 2^-1075: a tie, up to 2^-1022
        {{term(1, 0x1.0000000000001p-1, low)}, 0x1p-1023},             // (2^52 + 1) 2^-1075: a tie, down
        {{term(1, 0x1.0000000000003p-1, low)}, 0x1.0000000000004p-1023},
        {{term(1, 0x1.0000000000003p-1, low), term(1, 0x1p-200, tiny)}, 0x1.0000000000004p-1023},
        {{term(1, 0x1.0000000000001p-1, low), term(1, 0x1p-200, tiny)}, 0x1.0000000000002p-1023},
        {{term(1, 3.0, low), term(-1, 0x1.7ffffffffffffp+1, low)}, 0x1p-1073},   // cancellation into the subnormals: 4 2^-1075
    };
    long wrong = 0;
    for (const Case& c : cs) {
        const double got = detail3::roundedSumAny(c.t.data(), c.t.size());
        if (!(got == c.want && std::signbit(got) == std::signbit(c.want))) {
            ++wrong;
            std::printf("V17.3: got %a, expected %a\n", got, c.want);
        }
    }
    // The same through volume(): a slab of area 1/2 and thickness 2^-1074 holds 2^-1075 (a tie,
    // to 0) and one of area 3/4 holds 3 2^-1076 (up to 2^-1074).
    const LayeredSolid half = prism(rectR(0, 0, 1, 0.5), 0, tiny);
    const LayeredSolid most = prism(rectR(0, 0, 1, 0.75), 0, tiny);
    wrong += *volume(half).value == 0.0 ? 0 : 1;
    wrong += *volume(most).value == tiny ? 0 : 1;
    GW("V17.3 volume sums below 2^-1022 rounded once to nearest, ties to even (wrong)", static_cast<double>(wrong), 0.0);
}

// ---- V19.5: the failure paths and caps of materialAbove and airAbove.

// The bytes of a region as Limits3::bytes counts them for a query.
std::int64_t regionBytesOf(const Region& r)
{
    std::int64_t n = 0;
    for (const Contour& c : r.contours())
        n += static_cast<std::int64_t>(sizeof(Contour)) + static_cast<std::int64_t>(c.path.v.size() * sizeof(Vertex));
    return n;
}

void t19Queries(const Pool& pool)
{
    setCase("t19Queries", 0, 0);
    (void)pool;
    long wrong = 0, injected = 0;
    // Three distinct regions: one union (call 0); airAbove adds the difference (call 1).
    const LayeredSolid s3 =
        solidOf(makeLayeredSolid(Frame3(), {{0, 1, rectR(0, 0, 6, 6)}, {1, 2, discR(6, 6, 2)}, {3, 4, rectR(2, 2, 8, 8)}}));
    // Twenty distinct regions (a stepped pocket): unions of 16 and of 4 (calls 0, 1), then of the
    // two results (call 2); airAbove's difference is call 3.
    std::vector<Slab3> steps;
    for (int i = 0; i < 20; ++i)
        steps.push_back({static_cast<double>(i), static_cast<double>(i + 1), rectR(0, 0, 2 + 0.25 * i, 2)});
    const LayeredSolid s20 = solidOf(makeLayeredSolid(Frame3(), steps));
    const Region win = rectR(-3, -3, 12, 12);
    struct Q {
        const LayeredSolid* s;
        std::int64_t calls;   // of materialAbove; airAbove makes one more
    };
    for (const Q& q : {Q{&s3, 1}, Q{&s20, 3}}) {
        const Result3<Region> cleanM = materialAbove(*q.s, -1.0), cleanA = airAbove(*q.s, -1.0, win);
        wrong += cleanM.hasValue() && cleanM.status == Status3::Ok && cleanA.hasValue() && cleanA.status == Status3::Ok ? 0 : 1;
        wrong += static_cast<std::int64_t>(cleanM.nested.size()) == q.calls &&
                         static_cast<std::int64_t>(cleanA.nested.size()) == q.calls + 1
                     ? 0
                     : 1;
        if (!cleanM.hasValue() || !cleanA.hasValue())
            continue;
        for (std::int64_t k = 0; k <= q.calls + 1; ++k) {
            for (Status st : {Status::Fallback, Status::InvalidInput, Status::Repaired}) {
                detail3::LayeredFaultForTest f;
                f.slab = k;
                f.status = st;
                detail3::setLayeredFaultForTest(f);
                const Result3<Region> m = materialAbove(*q.s, -1.0);
                const Result3<Region> a = airAbove(*q.s, -1.0, win);
                detail3::setLayeredFaultForTest(detail3::LayeredFaultForTest());
                ++injected;
                const Reason3 want = st == Status::Fallback ? Reason3::NestedFallback : Reason3::NestedInvalidInput;
                auto check = [&](const Result3<Region>& r, const Result3<Region>& clean, std::int64_t calls) {
                    if (k >= calls)
                        return r.hasValue() && r.status == Status3::Ok && equalRegions(*r.value, *clean.value);
                    if (st == Status::Repaired)
                        return r.hasValue() && r.status == Status3::Repaired && equalRegions(*r.value, *clean.value);
                    bool found = false;
                    for (const NestedReport& n : r.nested)
                        found = found || (n.slab == -1 && n.operation == k && n.report.status == st);
                    return !r.hasValue() && r.status == Status3::NumericFailure && r.reason == want && found;
                };
                wrong += check(m, cleanM, q.calls) ? 0 : 1;
                wrong += check(a, cleanA, q.calls + 1) ? 0 : 1;
            }
        }
        // An allocation failure in the middle call propagates.
        detail3::LayeredFaultForTest f;
        f.slab = q.calls / 2;
        f.badAlloc = true;
        detail3::setLayeredFaultForTest(f);
        bool thrown = false;
        try {
            (void)materialAbove(*q.s, -1.0);
        } catch (const std::bad_alloc&) {
            thrown = true;
        }
        detail3::setLayeredFaultForTest(detail3::LayeredFaultForTest());
        wrong += thrown ? 0 : 1;
        // Caps: the selected slabs, the bytes of the distinct regions entering the union and of
        // the result (and for airAbove of the window and its result).
        const std::int64_t n = static_cast<std::int64_t>(q.s->size());
        std::int64_t in = 0;
        for (const Slab3& x : q.s->slabs())
            in += regionBytesOf(x.region);
        const std::int64_t needM = std::max(in, regionBytesOf(*cleanM.value));
        const std::int64_t needA = std::max({needM, regionBytesOf(win), regionBytesOf(*cleanA.value)});
        Limits3 lim;
        lim.slabs = n;
        wrong += materialAbove(*q.s, -1.0, Options3(), lim).hasValue() && airAbove(*q.s, -1.0, win, Options3(), lim).hasValue() ? 0 : 1;
        lim.slabs = n - 1;
        wrong += refusedAs(materialAbove(*q.s, -1.0, Options3(), lim), Status3::ResourceLimit, Reason3::None) ? 0 : 1;
        wrong += refusedAs(airAbove(*q.s, -1.0, win, Options3(), lim), Status3::ResourceLimit, Reason3::None) ? 0 : 1;
        wrong += materialAbove(*q.s, 3.5, Options3(), lim).hasValue() ? 0 : 1;   // fewer slabs above 3.5
        Limits3 lb;
        lb.bytes = needM;
        wrong += materialAbove(*q.s, -1.0, Options3(), lb).hasValue() ? 0 : 1;
        lb.bytes = needM - 1;
        wrong += refusedAs(materialAbove(*q.s, -1.0, Options3(), lb), Status3::ResourceLimit, Reason3::None) ? 0 : 1;
        lb.bytes = needA;
        wrong += airAbove(*q.s, -1.0, win, Options3(), lb).hasValue() ? 0 : 1;
        lb.bytes = needA - 1;
        wrong += refusedAs(airAbove(*q.s, -1.0, win, Options3(), lb), Status3::ResourceLimit, Reason3::None) ? 0 : 1;
    }
    GW("V19.5 queries: an injected failure in any planar call gives no value; caps refused below, accepted at (wrong)",
       static_cast<double>(wrong), 0.0);
    std::printf("V19.5: %ld injected failures\n", injected);
}

// Repeated materialAbove over a stepped pocket of n distinct rectangles sharing three edges.
void benchSteps()
{
    for (int n : {256, 1024, 4096}) {
        std::vector<Slab3> slabs;
        for (int i = 0; i < n; ++i)
            slabs.push_back({static_cast<double>(i), static_cast<double>(i + 1), rectR(0, 0, 2 + i * 1e-3, 2)});
        const LayeredSolid s = solidOf(makeLayeredSolid(Frame3(), slabs));
        const auto t0 = std::chrono::steady_clock::now();
        const Result3<Region> m = materialAbove(s, 0.5);
        const auto t1 = std::chrono::steady_clock::now();
        CHECK(m.hasValue() && m.value->size() == 1);
        std::printf("BENCH stepped pocket of %d slabs: materialAbove %.1f ms\n", n,
                    std::chrono::duration<double, std::milli>(t1 - t0).count());
    }
}

} // namespace

int main(int argc, char** argv)
{
    const camclip::test::Args args = camclip::test::parseArgs(argc, argv, 20261417, 400);
    const Pool pool = makePool();
    t15Build();
    t16Separated();
    t16Queries(args.seed, args.count, pool);
    t16Grouped(args.seed + 5, args.count >= 10000 ? 40 : 4);
    t17Volume(args.seed + 1, args.count, pool);
    t17Subnormal();
    t17InclusionExclusion(args.seed + 2, args.count, pool);
    t18Fixed();
    t18Small();
    t18Random(args.seed + 3, args.count, pool);
    t19Transactions();
    t19Queries(pool);
    t26Threads(args.seed + 4, pool);
    t27Discipline();
    setCase("all solids", 0, 0);
    GW("V15.1 slab invariants of every published solid (wrong)", static_cast<double>(g_invWrong), 0.0);
    std::printf("V15.1: %ld solids checked\n", g_invSolids);
    benchQueries(pool);
    benchSteps();
    camclip::test::setContext("");
    printWorst();
    return camclip::test::finish();
}
