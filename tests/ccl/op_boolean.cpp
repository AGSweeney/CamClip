// CamClip v1. SPDX-License-Identifier: MIT
//
// Runner for captured boolean cases (p_boolean writes them under the policy of
// 11.1). A case holds the loops of two regions as operands 0 and 1, in their canonical form, and
// the argument op (union, intersection, difference, xor). The regions are rebuilt from the
// loops as given, with the nesting of nest(), without an arrangement: the operands of the
// replay are the operands of the capture, bit for bit. With rule (nonzero, evenodd, positive,
// negative) the operands are taken as loose paths under that fill rule instead.
//
// Reported: status, the counts loops, attempt and fanTies, and the area.

#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/query.h"
#include "ccl.h"
#include "core/region_access.h"

namespace {

using namespace camclip;
using namespace camclip::test;

bool regionOf(const Paths& loops, Region& out, std::string& error)
{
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
    out = RegionAccess::assemble(loops, n.parent, 0.0);
    if (out.status() != Status::Ok) {
        error = "operand loops do not form a region";
        return false;
    }
    return true;
}

bool runBoolean(const CclCase& c, CclOutcome& out, std::string& error)
{
    const std::string name = c.text("op");
    BoolOp op;
    if (name == "union")
        op = BoolOp::Union;
    else if (name == "intersection")
        op = BoolOp::Intersection;
    else if (name == "difference")
        op = BoolOp::Difference;
    else if (name == "xor")
        op = BoolOp::Xor;
    else {
        error = "op must be union, intersection, difference or xor";
        return false;
    }
    Report rep;
    Region R;
    if (c.has("rule")) {
        const std::string r = c.text("rule");
        FillRule rule;
        if (r == "nonzero")
            rule = FillRule::NonZero;
        else if (r == "evenodd")
            rule = FillRule::EvenOdd;
        else if (r == "positive")
            rule = FillRule::Positive;
        else if (r == "negative")
            rule = FillRule::Negative;
        else {
            error = "rule must be nonzero, evenodd, positive or negative";
            return false;
        }
        R = boolean(op, c.operand(0), c.operand(1), rule, Options(), &rep);
    } else {
        Region A, B;
        if (!regionOf(c.operand(0), A, error) || !regionOf(c.operand(1), B, error))
            return false;
        R = boolean(op, A, B, Options(), &rep);
    }
    out.setStatus(R.status());
    out.setCount("loops", static_cast<long>(R.size()));
    out.setCount("attempt", rep.attempt);
    out.setCount("fanTies", rep.fanTies);
    out.value["area"] = R.area();
    return true;
}

const CclOpRegistrar kBoolean("boolean", runBoolean);

} // namespace
