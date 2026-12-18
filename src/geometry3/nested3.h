// CamClip 1.1. SPDX-License-Identifier: MIT
//
// Nested planar reports in a 3D result (docs/geometry3d.md section 3, rules 2 to 5).
//
// A 3D operation that calls a planar one first checks the planar input it formed with the
// planar inDomain() (refusePlanarInput when it fails), then calls the planar operation and
// hands its Report to absorb() before using the geometry: absorb records it (rule 2) and says
// whether the geometry may be used (rules 3 to 5). A false answer has already set the failure;
// the caller stops and returns the result without a value.
#pragma once

#include <cstdint>

#include "camclip/geometry3.h"

namespace camclip {
namespace detail3 {

// Adds the counters of r to totals; the status becomes the worse of the two (Ok, Repaired,
// Fallback, InvalidInput in that order); eps, bias, attempt and maxWeld the larger.
void addToTotals(Report& totals, const Report& r);

// Records r (slab, operation: what it belongs to, or -1). Ok: usable. Repaired: usable, and the
// 3D status Ok becomes Repaired. Fallback: NumericFailure, reason NestedFallback. InvalidInput
// (after the planar domain check): NumericFailure, reason NestedInvalidInput. A failure records
// the slab and operation and keeps the first failure's reason.
bool absorbReport(Result3Info& res, const Report& r, std::int64_t slab, std::int64_t operation);

// The planar input of slab and operation failed the planar inDomain(): InvalidInput, reason
// PlanarDomain.
void refusePlanarInput(Result3Info& res, std::int64_t slab, std::int64_t operation);

// The eps a 3D operation hands to a nested operation (planar Options::eps or Options3::eps) for
// its length tolerance eps (section 4.1): eps itself when it is in the caller domain
// [2^-250, 2^250], else 0. Below 2^-250 eps is automatic (a caller eps is at least 2^-250), the
// rule of a box of work of half diagonal under 2^-218; with 0 the nested operation takes the
// same rule for its own box, which lies inside the box of work, so its eps is at most eps (a
// footprint beyond the grown box can raise it: the caller reports the largest eps used).
inline double nestedEps(double eps) { return eps >= kDomainFloor ? eps : 0.0; }

template <class T>
bool absorb(Result3<T>& res, const Report& r, std::int64_t slab, std::int64_t operation)
{
    const bool usable = absorbReport(res, r, slab, operation);
    if (!usable)
        res.value.reset();
    return usable;
}

template <class T>
void refusePlanar(Result3<T>& res, std::int64_t slab, std::int64_t operation)
{
    refusePlanarInput(res, slab, operation);
    res.value.reset();
}

} // namespace detail3
} // namespace camclip
