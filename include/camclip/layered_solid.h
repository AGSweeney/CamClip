// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Layered prismatic solids (docs/geometry3d.md: half-open slabs and levels section 2.4,
// guarantees V15 to V19, V26 and V27).
//
// Opt-in: camclip/camclip.h does not include this header; camclip/camclip3d.h does.
//
// A LayeredSolid lives in one setup frame (a Frame3); its levels are local z values and its
// regions planar Regions in the local (x, y) of that frame. It is a list of slabs, each a
// half-open interval of levels [zLow, zHigh) with a region, and every published solid holds
// these invariants (V15):
//
//   the slabs are sorted and pairwise disjoint: zLow < zHigh, and zHigh of a slab <= zLow of
//     the next; gaps between slabs are allowed, so several material intervals can lie over one
//     XY point;
//   every region is nonempty and its status is Ok or Repaired;
//   two adjacent slabs (zHigh of one == zLow of the next) never hold equal regions with the
//     same status: such regions there are one slab, holding the region of the lower slab (its
//     tolerance included). Regions are equal when their contours are equal in order: points
//     and bulges equal as doubles, tags equal in every field, the same closed flags
//     (equalRegions); geometry that is equal as a point set but stored differently is kept as
//     two slabs, and so are equal regions whose statuses differ (Ok and Repaired). Two
//     distinct levels are never merged, however close.
//
// A point at level z belongs to the slab with zLow <= z < zHigh. The top level of the solid
// therefore belongs to no slab, and a floor at level f to the slab above it.
//
// Levels are compared as doubles, exactly; no level is ever computed (a midpoint, a rounding):
// every level of a result is a level of an operand. Planar decisions inside a slab are made by
// the planar operations with one length tolerance per operation (section 4.1 of the contracts:
// from the XY box of the operands; levels do not enter).
//
// Every function returns a Result3 (geometry3.h). An operation that builds a solid builds it
// whole in a temporary and publishes it only when every slab has passed (the value is set last;
// applyBoolean swaps it in): a failure, including std::bad_alloc, publishes nothing and leaves
// every operand unchanged. A failure names the slab in Result3Info::slab: for a Boolean the
// index of the interval of the common refinement of the operands' levels (the sorted distinct
// levels of both operands; interval k runs from level k to level k + 1); for makeLayeredSolid
// and extrude the index of the caller's slab, except a refusal of the tolerance of the whole
// XY box (-1); for a query -1, except a selected region outside the planar domain in
// materialAbove and airAbove (PlanarDomain, operation -1): the first selected slab that holds
// it. Every planar Report of the work is kept in Result3Info::nested with that index (for a
// query: slab -1, operation the index of the planar call, in order);
// repairs, chorded arcs and the other counters are summed in totals; a nested Fallback or
// InvalidInput is refused before its geometry is used (NumericFailure).
//
// No function throws except std::bad_alloc; every function is re-entrant and safe to call
// from several threads on shared const inputs.
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "boolean.h"
#include "geometry3.h"
#include "region.h"

namespace camclip {

// One slab: the material of region over the levels [zLow, zHigh).
struct Slab3 {
    double zLow = 0.0;
    double zHigh = 0.0;
    Region region;
};

class LayeredSolid {
public:
    LayeredSolid() = default;                         // empty, in the world frame
    explicit LayeredSolid(const Frame3& frame) : m_frame(frame) {}   // empty, in frame
    const Frame3& frame() const noexcept { return m_frame; }
    const std::vector<Slab3>& slabs() const noexcept { return m_slabs; }
    bool empty() const noexcept { return m_slabs.empty(); }
    std::size_t size() const noexcept { return m_slabs.size(); }
    // The lowest zLow and the highest zHigh (the top); 0 for an empty solid.
    double bottom() const noexcept { return m_slabs.empty() ? 0.0 : m_slabs.front().zLow; }
    double top() const noexcept { return m_slabs.empty() ? 0.0 : m_slabs.back().zHigh; }
    // Equal frames (section 2.1 of the contracts) and equal slabs: levels equal as doubles,
    // regions equal (equalRegions).
    friend bool operator==(const LayeredSolid& a, const LayeredSolid& b) noexcept;
    friend bool operator!=(const LayeredSolid& a, const LayeredSolid& b) noexcept { return !(a == b); }

private:
    friend struct LayeredSolidAccess;
    Frame3 m_frame;
    std::vector<Slab3> m_slabs;
};

// Whether two regions are equal in the sense of the invariants above: the same contours in the
// same order, points and bulges equal as doubles, tags equal in every field, the same closed
// flags (parents and depths follow from these in a region). Equal regions are the same point
// set. Their status and tolerance are not compared.
bool equalRegions(const Region& a, const Region& b) noexcept;

// The bytes a solid's slabs hold as counted by Limits3::bytes: per slab sizeof(Slab3), per
// contour sizeof(Contour) and per vertex sizeof(Vertex) (capacity beyond the size not counted).
std::int64_t storedBytes(const LayeredSolid& solid) noexcept;

// ---- Building.

// The solid of slabs in frame. The slabs must be sorted and disjoint (InvalidInput, NotSorted,
// with the first slab out of order), with finite levels inside the domain (NonFinite,
// OutsideDomain) and zLow < zHigh (BadParameter), regions inside the planar domain
// (OutsideDomain) whose status is Ok or Repaired (UnusableRegion). Slabs with an empty region
// are dropped and touching slabs with equal regions of the same status merged. ResourceLimit,
// with the first caller's slab beyond the cap: the result would have more slabs than
// limits.slabs or more bytes (storedBytes) than limits.bytes (counted on the merged result
// before anything is copied).
Result3<LayeredSolid> makeLayeredSolid(const Frame3& frame, const std::vector<Slab3>& slabs,
                                       const Limits3& limits = Limits3());

// The prism of region over [low, high) in frame: one slab holding region bit for bit (loops,
// arcs and tags preserved). An empty region gives an empty solid (Ok). InvalidInput: a level
// not finite or beyond 2^250, low >= high (BadParameter), a region outside the planar domain
// (OutsideDomain) or whose status is Fallback or InvalidInput (UnusableRegion).
Result3<LayeredSolid> extrude(const Region& region, double low, double high,
                              const Frame3& frame = Frame3(), const Limits3& limits = Limits3());

// ---- Queries. A level z must be finite with |z| <= 2^250 (InvalidInput otherwise).

// The region of the slab with zLow <= z < zHigh, bit for bit, or an empty region (Ok): the
// section at the top of the solid, in a gap and outside the solid is empty.
Result3<Region> sectionAt(const LayeredSolid& solid, double z);
// The region of the slab with zLow < z <= zHigh (the material just below z), bit for bit, or
// empty: sectionBelow(top) is the top face, sectionBelow at a floor the material of the floor.
Result3<Region> sectionBelow(const LayeredSolid& solid, double z);
// The XY shadow of all material at levels >= z: the union of the regions of every slab with
// zHigh > z, including slabs above a gap. One slab, or slabs with equal regions, give the
// stored region bit for bit. d > 1 distinct regions are united in L = ceil(log16 d) rounds of
// planar unions of up to 16 regions each (L = 1 for d <= 16; G3 per round: within 4 L eps).
// Empty above the top. Status Repaired when a selected region's status is Repaired.
// ResourceLimit: more selected slabs than limits.slabs, or more bytes (per contour
// sizeof(Contour), per vertex sizeof(Vertex)) than limits.bytes in the distinct selected
// regions (checked before any planar work) or in the result.
Result3<Region> materialAbove(const LayeredSolid& solid, double z,
                              const Options3& opt = Options3(), const Limits3& limits = Limits3());
// window minus materialAbove(z), for a caller region window in the frame's (x, y) (inside the
// planar domain, OutsideDomain; status Ok or Repaired, UnusableRegion). window bit for bit
// where no material lies above z; otherwise one more planar difference (within 4 (L + 1) eps).
// The caps of materialAbove, and limits.bytes also on the window and on the result.
Result3<Region> airAbove(const LayeredSolid& solid, double z, const Region& window,
                         const Options3& opt = Options3(), const Limits3& limits = Limits3());

// The volume: the sum over the slabs of the stored region area times zHigh - zLow, formed
// exactly from the stored doubles and rounded once to the nearest double, subnormal results
// included (V17): within 2^-53 |V| + 2^-1075 of that exact sum, plus the G11 error of each
// stored area times its thickness.
Result3<double> volume(const LayeredSolid& solid);

// ---- Booleans: regularised volumetric results (V18). Over each interval of the common
// refinement of the operands' levels the region is the planar Boolean of the two regions that
// cover it; an empty operand there is handled algebraically (no planar call: the other region
// bit for bit, or nothing), equal regions likewise (union and intersection: the region;
// difference and exclusive or: nothing); empty results are dropped and touching equal regions
// of the same status merged, so no zero-volume contact (a shared face, a shared edge) survives. InvalidInput:
// operands in different frames (FrameMismatch). ResourceLimit, with the interval: more slabs
// than limits.slabs (checked before a slab is stored) or more bytes than limits.bytes
// (storedBytes of the temporary result, checked after each slab is stored, so the temporary
// result exceeds the cap by at most one slab and a published result never does).
Result3<LayeredSolid> boolean(BoolOp op, const LayeredSolid& a, const LayeredSolid& b,
                              const Options3& opt = Options3(), const Limits3& limits = Limits3());
Result3<LayeredSolid> unite(const LayeredSolid& a, const LayeredSolid& b,
                            const Options3& opt = Options3(), const Limits3& limits = Limits3());
Result3<LayeredSolid> intersect(const LayeredSolid& a, const LayeredSolid& b,
                                const Options3& opt = Options3(), const Limits3& limits = Limits3());
Result3<LayeredSolid> subtract(const LayeredSolid& a, const LayeredSolid& b,
                               const Options3& opt = Options3(), const Limits3& limits = Limits3());
Result3<LayeredSolid> exclusiveOr(const LayeredSolid& a, const LayeredSolid& b,
                                  const Options3& opt = Options3(), const Limits3& limits = Limits3());

// solid = op(solid, other) in place, with the strong guarantee: the result is built whole and
// swapped in only when every slab has passed; on any failure (std::bad_alloc included) solid
// is unchanged bit for bit. The value is the slab count of the published solid.
Result3<std::size_t> applyBoolean(LayeredSolid& solid, BoolOp op, const LayeredSolid& other,
                                  const Options3& opt = Options3(), const Limits3& limits = Limits3());

} // namespace camclip
