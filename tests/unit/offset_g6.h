// CamClip v1. SPDX-License-Identifier: MIT
//
// G6 as sets on one offset result (offset_oracle.h, g6Sets):
// the measured extremes reported as guarantees, one id per kind of offset and side of the
// bound, the largest peak of a hole or loop exempt as a sliver (bound hi + 2), and a check that
// names the worst point of a result that breaks it. Shared by t_offset, p_offset, d_offset and
// bench.
#pragma once

#include <cstdio>
#include <string>

#include "../unit/offset_oracle.h"
#include "check.h"

namespace offsetcheck {

struct G6Totals {
    long results = 0, points = 0, violations = 0, centres = 0, slivers = 0;
};

inline G6Totals& g6Totals()
{
    static G6Totals t;
    return t;
}

inline void g6Check(const std::string& name, const camclip::Region& R, const SourceDistance& sd,
                    const camclip::Region& out, double delta, double eps, bool safe, std::size_t maxPoints = 4000)
{
    if (delta == 0.0)
        return;   // neither a grow nor a shrink: the region comes back unchanged
    G6Stats s;
    g6Sets(R, sd, out, delta, eps, safe, s, maxPoints);
    G6Totals& T = g6Totals();
    ++T.results;
    T.points += s.points;
    T.violations += s.violations;
    T.centres += s.centres;
    T.slivers += s.slivers;
    const bool grow = delta > 0;
    const double lo = safe ? 0.0 : -3.0, hi = safe ? 6.0 : 3.0;
    if (s.anyIn) {
        if (grow && safe)
            GUARANTEE("G6 sets: point of a grown result, (q - |delta|) / eps, safeSide", s.worstIn, hi);
        else if (grow)
            GUARANTEE("G6 sets: point of a grown result, (q - |delta|) / eps, no safeSide", s.worstIn, hi);
        else if (safe)
            GUARANTEE_AT_LEAST("G6 sets: point of a shrunk result, (q - |delta|) / eps, safeSide", s.worstIn, lo);
        else
            GUARANTEE_AT_LEAST("G6 sets: point of a shrunk result, (q - |delta|) / eps, no safeSide", s.worstIn, lo);
    }
    if (s.anyOut) {
        if (grow && safe)
            GUARANTEE_AT_LEAST("G6 sets: point not in a grown result, (q - |delta|) / eps, safeSide", s.worstOut, lo);
        else if (grow)
            GUARANTEE_AT_LEAST("G6 sets: point not in a grown result, (q - |delta|) / eps, no safeSide", s.worstOut, lo);
        else if (safe)
            GUARANTEE("G6 sets: point not in a shrunk result, (q - |delta|) / eps, safeSide", s.worstOut, hi);
        else
            GUARANTEE("G6 sets: point not in a shrunk result, (q - |delta|) / eps, no safeSide", s.worstOut, hi);
    }
    if (s.anySliver) {
        if (grow)
            GUARANTEE("G6 sets: a hole of a grown result filled as a sliver, its peak (q - |delta|) / eps, bound hi + 2",
                      s.worstSliver, hi + 2.0);
        else
            GUARANTEE("G6 sets: a loop of a shrunk result lost as a sliver, its peak (q - |delta|) / eps, bound hi + 2",
                      s.worstSliver, hi + 2.0);
    }
    if (s.violations > 0) {
        char buf[200];
        std::snprintf(buf, sizeof buf, ": G6 as sets, %ld points on the wrong side, worst %.4g eps beyond the bound at (%.17g, %.17g)",
                      s.violations, s.worstExcess, s.worstPoint.x, s.worstPoint.y);
        CHECK_MSG(false, name + buf);
    }
}

} // namespace offsetcheck
