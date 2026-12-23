// CamClip v1. SPDX-License-Identifier: MIT
//
// The driver of a region operation: noding, the faces, a labeller, the checks C2 to C5 and the
// extraction, in a fixed order of attempts. It is the only place that knows about retries and
// fallbacks.
//
//   attempt 0: noding at eps, labels by propagation (C2, C3, C4, C5);
//   attempt 1: the same noding, labels by one ray sum per vertex (the second labeller);
//   attempt 2: noding at 16 eps, labels by propagation;
//   attempt 3: noding at 16 eps, labels by ray sums;
//   then Status::Fallback with an empty region (the safe result of a region operation).
//
// A kernel error or a move defect in node() fails attempts 0 and 1 (or 2 and 3) together, a
// kernel error in the labels or the extraction fails its attempt; InvalidInput is kept for input
// outside the domain, refused options and a dw beyond int16.

#include <vector>

#include "arr/topology.h"
#include "core/region_access.h"

#include "core/threadstate.h"

namespace camclip {
namespace detail {

namespace {

struct DriverTestState {
    int failChecks = -1;
    bool secondCheck = false;
    TopologyStats last;
};

DriverTestState& testState()
{
    return perThread<DriverTestState>();
}

} // namespace

void setTopologyCheckFailForTest(int count) { testState().failChecks = count; }
void setSecondLabellerCheckForTest(bool on) { testState().secondCheck = on; }
bool topologyTestHooksOn() { return testState().failChecks > 0 || extractTestHooksOn(); }
const TopologyStats& lastTopologyStats() { return testState().last; }

Region runRegionOperation(const NodingPath* paths, std::size_t count, double eps, FaceSelect select,
                          const void* ctx, Report* report)
{
    Workspace& ws = threadWorkspace();
    Topology& t = threadTopology();
    DriverTestState& T = testState();
    Report rep;
    int failures = 0;
    double eps0 = eps;
    Region result;
    bool done = false;
    for (int attempt = 0; attempt < 4 && !done; ++attempt) {
        if (attempt == 0 || attempt == 2) {
            NodingOptions opt;
            opt.eps = attempt == 0 ? eps : eps0;
            opt.epsScale = attempt == 0 ? 1.0 : 16.0;
            const Status st = node(paths, count, opt, ws);
            if (attempt == 0)
                eps0 = ws.stats.eps;
            rep = Report();
            addToReport(ws.stats, rep);
            // A kernel error or a move defect is a failure of the method, not an answer about the
            // input: InvalidInput is kept for input outside the domain. That attempt fails like a
            // check: noding at 16 eps next, then Fallback.
            if (st == Status::InvalidInput && (ws.stats.kernelErrors > 0 || ws.stats.moveDefects > 0)) {
                failures += 2;                 // this attempt and the one that would label it again
                t.stats = TopologyStats();
                t.stats.checkFailures = failures;
                ++attempt;                     // attempt 1 needs this noding; skip it too
                continue;
            }
            if (st == Status::InvalidInput) {
                result = RegionAccess::adopt(std::vector<Contour>(), ws.stats.eps, Status::InvalidInput);
                rep.status = Status::InvalidInput;
                T.last = TopologyStats();
                if (report)
                    *report = rep;
                endCall(ws);
                return result;
            }
            if (ws.arr.vertex.empty()) {
                // Nothing at all (empty input, or every path below eps).
                result = RegionAccess::adopt(std::vector<Contour>(), ws.stats.eps, Status::Ok);
                rep.status = Status::Ok;
                T.last = TopologyStats();
                if (report)
                    *report = rep;
                endCall(ws);
                return result;
            }
        }
        const long long kernelErrors0 = xKernelErrors();
        bool ok = buildFaces(ws, t);
        if (ok)
            ok = (attempt % 2 == 0) ? labelPropagate(ws, t) : labelRaySums(ws, t);
#ifdef CAMCLIP_PARANOID
        const bool second = true;
#else
        const bool second = T.secondCheck;
#endif
        if (ok && second && attempt % 2 == 0)
            ok = checkSecondLabeller(ws, t) == 0;
        if (ok && T.failChecks > 0) {
            --T.failChecks;
            ++t.stats.c2;
            ok = false;
        }
        if (ok) {
            storeFaces(ws, t);
            const Status st = attempt == 0 ? Status::Ok : Status::Repaired;
            ok = extractRegion(ws, t, select, ctx, st, result);
        }
        // A kernel error in the fans, the ray sums or the output check (X8, X9, X10) answered a
        // decision with no meaning: the attempt fails like a check.
        if (ok && xKernelErrors() != kernelErrors0) {
            ok = false;
            result = Region();
        }
        t.stats.attempt = attempt;
        t.stats.checkFailures = failures;
        if (ok) {
            done = true;
            rep.attempt = attempt;
            rep.status = attempt == 0 ? Status::Ok : Status::Repaired;
            rep.droppedSlivers += t.stats.droppedSlivers;
            rep.fanTies = ws.stats.fanTies;
        } else {
            ++failures;
            t.stats.checkFailures = failures;
        }
    }
    if (!done) {
        result = RegionAccess::adopt(std::vector<Contour>(), eps0, Status::Fallback);
        rep.status = Status::Fallback;
        rep.attempt = 3;
    }
    T.last = t.stats;
    if (report)
        *report = rep;
    if (t.bytes() > workspaceLimit)
        t.release();
    endCall(ws);
    return result;
}

} // namespace detail
} // namespace camclip
