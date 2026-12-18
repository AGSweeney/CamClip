// CamClip v1. SPDX-License-Identifier: MIT
//
// Runner for captured offset cases (p_offset writes them under the policy).
// A case holds the loops of one region as operand 0, in canonical form, and the arguments delta,
// safe (1 or 0) and check (exact, samples or none). The region is rebuilt from the loops as
// given, with the nesting of nest(), without an arrangement, as op_boolean does.
//
// Reported: status, the counts loops, attempt, fanTies, doubtfulFaces and rejectedEdges, and the
// area.

#include <string>

#include "camclip/offset.h"
#include "camclip/query.h"
#include "ccl.h"
#include "core/region_access.h"

namespace {

using namespace camclip;
using namespace camclip::test;

bool runOffset(const CclCase& c, CclOutcome& out, std::string& error)
{
    if (!c.has("delta")) {
        error = "delta is missing";
        return false;
    }
    const Paths loops = c.operand(0);
    for (const Path& p : loops)
        if (!p.closed || p.v.size() < 2) {
            error = "an operand loop is open or has fewer than 2 vertices";
            return false;
        }
    const Nesting n = nest(loops);
    for (std::size_t i = 0; i < loops.size(); ++i)
        if (n.crossing[i] || n.duplicateOf[i] >= 0) {
            error = "operand loops cross or repeat: not a region";
            return false;
        }
    const Region R = RegionAccess::assemble(loops, n.parent, 0.0);
    OffsetOptions o;
    o.safeSide = c.integer("safe", 1) != 0;
    const std::string check = c.text("check", "exact");
    if (check == "exact")
        o.check = OffsetCheck::Exact;
    else if (check == "samples")
        o.check = OffsetCheck::Samples;
    else if (check == "none")
        o.check = OffsetCheck::None;
    else {
        error = "check must be exact, samples or none";
        return false;
    }
    Report rep;
    const Region O = offset(R, c.number("delta"), o, &rep);
    out.setStatus(rep.status);
    out.setCount("loops", static_cast<long>(O.size()));
    out.setCount("attempt", rep.attempt);
    out.setCount("fanTies", rep.fanTies);
    out.setCount("doubtfulFaces", rep.doubtfulFaces);
    out.setCount("rejectedEdges", rep.rejectedEdges);
    out.value["area"] = O.area();
    return true;
}

const CclOpRegistrar kOffset("offset", runOffset);

} // namespace
