// CamClip v1. SPDX-License-Identifier: MIT
#pragma once
#include "region.h"

namespace camclip {

// The corners at vertices that turn towards the offset side: Round, an arc about the
// vertex; Miter, the two offset lines extended to their meeting point, which lies
// |delta| / cos(turn / 2) from the vertex, or, where that exceeds miterLimit |delta|, the Square
// corner; Square, cut by the line across the bisector at |delta| from the vertex, whose corners
// lie |delta| / cos(turn / 4) <= sqrt(2) |delta| from it. Every corner contains the round one.
enum class JoinType    { Round, Miter, Square };
enum class OffsetCheck { Samples, Exact, None };      // the distance check of the result edges

struct OffsetOptions : Options {
    JoinType    join = JoinType::Round;
    double      miterLimit = 2.0;     // Miter only, >= 1: the largest miter, in units of |delta|
    bool        safeSide = true;      // true: the distance used is |delta| + 4 eps
    OffsetCheck check = OffsetCheck::Samples;
};

// delta > 0 grows, delta < 0 shrinks, user units. Round joins are exact arcs about the source
// vertex; the offset of an arc is an arc on the same centre.
// With safeSide: no point of the result boundary is closer to the boundary of the input than
// |delta|, and none is farther than |delta| + 6 eps (with Miter and Square joins: than the
// corner allows, max(miterLimit, sqrt(2)) or sqrt(2) times |delta| + 4 eps, plus 6 eps).
// A feature exactly 2 |delta| wide does not pass: it must be wider than 2 |delta| + 8 eps.
// Without safeSide: the distance is within 3 eps of |delta| on both sides.
// Report::bias gives what was added to |delta|: 4 eps with safeSide; without it 0, or eps where
// the offset at 0 had an edge closer than |delta| - 3 eps and was made again.
// delta = 0 returns the region itself; so does |delta| <= 3 eps without safeSide, which is within
// those 3 eps. With safeSide every other delta is applied, however small.
// An offset that leaves nothing returns an empty region.
Region offset(const Region& region, double delta,
              const OffsetOptions& opt = OffsetOptions(), Report* report = nullptr);

// Ring k = offset(region, -(first + k * step)), every ring computed from region itself, bit
// for bit the same as that call. Stops at the first empty ring or after maxCount rings (none if
// maxCount <= 0). The report holds the worst status and attempt over the rings, the largest eps
// and weld, and the counts summed.
std::vector<Region> offsetRings(const Region& region, double first, double step,
                                int maxCount = 2000,
                                const OffsetOptions& opt = OffsetOptions(),
                                Report* report = nullptr);

// Is anything of the region thicker than t: !offset(region, -t / 2).empty(), and its area, with
// round joins and the defaults of OffsetOptions (opt gives the eps only). A t of 0 or less asks
// nothing: true for any region that is not empty.
bool   isThickerThan(const Region& region, double t,
                     const Options& opt = Options(), Report* report = nullptr);
double erodedArea(const Region& region, double t,
                  const Options& opt = Options(), Report* report = nullptr);

// For the result of offset(), offsetRings() or any boolean of such results: the stretches of
// source that have a piece of kind Offset with Tag::path == pathId in result, as intervals of
// arc length along source, ascending and merged. Tag::seg must index the segments of source
// (see stamped()).
std::vector<Interval> sourceCoverage(const Region& result, const Path& source,
                                     std::int32_t pathId);

} // namespace camclip
