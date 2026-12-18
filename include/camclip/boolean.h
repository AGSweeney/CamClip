// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "region.h"

namespace camclip {

enum class FillRule { NonZero, EvenOdd, Positive, Negative };
enum class BoolOp   { Union, Intersection, Difference, Xor };

// Any closed paths, any orientation, crossing or overlapping, resolved by the fill rule.
Region makeRegion(const Paths& closedPaths, FillRule rule = FillRule::NonZero,
                  const Options& opt = Options(), Report* report = nullptr);
Region makeRegion(const Path& closedPath, FillRule rule = FillRule::NonZero,
                  const Options& opt = Options(), Report* report = nullptr);

Region boolean(BoolOp op, const Region& a, const Region& b,
               const Options& opt = Options(), Report* report = nullptr);
Region boolean(BoolOp op, const Paths& subject, const Paths& clip,
               FillRule rule = FillRule::NonZero,
               const Options& opt = Options(), Report* report = nullptr);

Region unite(const Region& a, const Region& b,
             const Options& opt = Options(), Report* report = nullptr);
Region unite(const std::vector<Region>& regions,
             const Options& opt = Options(), Report* report = nullptr);
Region intersect(const Region& a, const Region& b,
                 const Options& opt = Options(), Report* report = nullptr);
Region subtract(const Region& a, const Region& b,
                const Options& opt = Options(), Report* report = nullptr);
Region exclusiveOr(const Region& a, const Region& b,
                   const Options& opt = Options(), Report* report = nullptr);

// The area of intersect(a, b), bit for bit; 0 for input outside the domain
// (InvalidInput) and, as the safe value of a Fallback, the smaller of the two areas.
// overlaps() is intersectionArea(a, b) > minArea: false with InvalidInput for input outside the
// domain (a minArea that is NaN or infinite included), true on a Fallback (the safe answer).
double intersectionArea(const Region& a, const Region& b,
                        const Options& opt = Options(), Report* report = nullptr);
bool   overlaps(const Region& a, const Region& b, double minArea,
                const Options& opt = Options(), Report* report = nullptr);

} // namespace camclip
