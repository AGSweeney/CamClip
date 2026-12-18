// CamClip v1. SPDX-License-Identifier: MIT
//
// Runner for the cases d_fuzz captures under the policy.
// The argument call names the operation; the operands are as d_fuzz wrote them:
//
//   makeregion      operand 0 loose closed paths, rule (nonzero, evenodd, positive, negative)
//   boolean         op (union, intersection, difference, xor); with rule: operands 0 and 1 loose
//                   paths under that rule; without: the loops of two regions
//   unitelist       operands 0 .. operands - 1, the loops of regions
//   offset          operand 0 the loops of a region; delta, join (round, miter, square), safe,
//                   miter (the limit); OffsetCheck::Exact, as every test runs
//   offsetopen      operand 0 paths; halfwidth, join, safe, miter
//   offsetside      operand 0 one open path; delta, safe
//   sweep           operand 0 the loops of the shape region, operand 1 the path
//   simplifyregion  operand 0 the loops of a region; tol, bias (either, shrink, grow)
//
// A region is rebuilt from its loops as given, with the nesting of nest(), without an
// arrangement (as op_boolean does). Reported: status, the counts loops (pieces for offsetside),
// attempt, fanTies, doubtfulFaces and rejectedEdges, and the area.

#include <string>
#include <vector>

#include "camclip/boolean.h"
#include "camclip/offset.h"
#include "camclip/openoffset.h"
#include "camclip/polyline.h"
#include "camclip/query.h"
#include "camclip/sweep.h"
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

bool ruleOf(const std::string& r, FillRule& rule)
{
    if (r == "nonzero")
        rule = FillRule::NonZero;
    else if (r == "evenodd")
        rule = FillRule::EvenOdd;
    else if (r == "positive")
        rule = FillRule::Positive;
    else if (r == "negative")
        rule = FillRule::Negative;
    else
        return false;
    return true;
}

bool offsetOptionsOf(const CclCase& c, OffsetOptions& o, std::string& error)
{
    const std::string j = c.text("join", "round");
    if (j == "round")
        o.join = JoinType::Round;
    else if (j == "miter")
        o.join = JoinType::Miter;
    else if (j == "square")
        o.join = JoinType::Square;
    else {
        error = "join must be round, miter or square";
        return false;
    }
    o.safeSide = c.integer("safe", 1) != 0;
    o.miterLimit = c.number("miter", 2.0);
    o.check = OffsetCheck::Exact;
    return true;
}

void report(CclOutcome& out, const Region& R, const Report& rep)
{
    out.setStatus(rep.status);
    out.setCount("loops", static_cast<long>(R.size()));
    out.setCount("attempt", rep.attempt);
    out.setCount("fanTies", rep.fanTies);
    out.setCount("doubtfulFaces", rep.doubtfulFaces);
    out.setCount("rejectedEdges", rep.rejectedEdges);
    out.value["area"] = R.area();
}

bool runFuzz(const CclCase& c, CclOutcome& out, std::string& error)
{
    const std::string call = c.text("call");
    Report rep;
    if (call == "makeregion") {
        FillRule rule;
        if (!ruleOf(c.text("rule", "nonzero"), rule)) {
            error = "rule must be nonzero, evenodd, positive or negative";
            return false;
        }
        report(out, makeRegion(c.operand(0), rule, Options(), &rep), rep);
        return true;
    }
    if (call == "boolean") {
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
        if (c.has("rule")) {
            FillRule rule;
            if (!ruleOf(c.text("rule"), rule)) {
                error = "rule must be nonzero, evenodd, positive or negative";
                return false;
            }
            report(out, boolean(op, c.operand(0), c.operand(1), rule, Options(), &rep), rep);
            return true;
        }
        Region A, B;
        if (!regionOf(c.operand(0), A, error) || !regionOf(c.operand(1), B, error))
            return false;
        report(out, boolean(op, A, B, Options(), &rep), rep);
        return true;
    }
    if (call == "unitelist") {
        std::vector<Region> regions;
        const long n = c.integer("operands", 0);
        for (long i = 0; i < n; ++i) {
            Region R;
            if (!regionOf(c.operand(static_cast<int>(i)), R, error))
                return false;
            regions.push_back(R);
        }
        report(out, unite(regions, Options(), &rep), rep);
        return true;
    }
    if (call == "offset" || call == "simplifyregion") {
        Region R;
        if (!regionOf(c.operand(0), R, error))
            return false;
        if (call == "offset") {
            OffsetOptions o;
            if (!offsetOptionsOf(c, o, error))
                return false;
            report(out, offset(R, c.number("delta"), o, &rep), rep);
            return true;
        }
        const std::string b = c.text("bias", "either");
        const Bias bias = b == "shrink" ? Bias::Shrink : b == "grow" ? Bias::Grow : Bias::Either;
        report(out, simplify(R, c.number("tol"), bias, Options(), &rep), rep);
        return true;
    }
    if (call == "offsetopen") {
        OffsetOptions o;
        if (!offsetOptionsOf(c, o, error))
            return false;
        report(out, offsetOpen(c.operand(0), c.number("halfwidth"), o, &rep), rep);
        return true;
    }
    if (call == "offsetside") {
        const Paths p = c.operand(0);
        if (p.size() != 1) {
            error = "offsetside needs one path";
            return false;
        }
        OffsetOptions o;
        o.safeSide = c.integer("safe", 1) != 0;
        o.check = OffsetCheck::Exact;
        const SideOffset so = offsetSide(p[0], c.number("delta"), o, &rep);
        out.setStatus(so.status);
        out.setCount("pieces", static_cast<long>(so.pieces.size()));
        out.setCount("rejectedEdges", rep.rejectedEdges);
        return true;
    }
    if (call == "sweep") {
        Region S;
        if (!regionOf(c.operand(0), S, error))
            return false;
        const Paths p = c.operand(1);
        if (p.size() != 1) {
            error = "sweep needs one path as operand 1";
            return false;
        }
        report(out, sweep(S, p[0], Options(), &rep), rep);
        return true;
    }
    error = "call must be makeregion, boolean, unitelist, offset, offsetopen, offsetside, sweep or simplifyregion";
    return false;
}

const CclOpRegistrar kFuzz("fuzz", runFuzz);

} // namespace
