// CamClip v1. SPDX-License-Identifier: MIT
//
// Runner for inscribed_circle (EXPERIMENTAL, camclip/experimental/medial.h). The loops are operand 0,
// outer loops counter-clockwise and holes clockwise; tol is MedialOptions::radiusTol. Reported: status,
// radius (the lower bound), upper and the count loops.
//
// Runner for medial_axis (EXPERIMENTAL): the same loops. Reported: status, radius (the largest clearance of the nodes
// and extrema) and the counts components, failed (components without a graph), nodes, edges, junctions and cycles.
#include <algorithm>
#include <string>

#include "camclip/boolean.h"
#include "camclip/experimental/medial.h"
#include "ccl.h"

namespace {

using namespace camclip;
using namespace camclip::test;

bool runCircle(const CclCase& c, CclOutcome& out, std::string&)
{
    const Region r = makeRegion(c.operand(0));
    experimental::MedialOptions o;
    o.radiusTol = c.number("tol", 0.0);
    const experimental::DiskResult d = experimental::largestInscribedCircle(r, o);
    out.setStatus(d.status);
    out.setCount("loops", static_cast<long>(r.size()));
    out.value["radius"] = d.radius;
    out.value["upper"] = d.radiusUpper;
    return true;
}

bool runAxis(const CclCase& c, CclOutcome& out, std::string&)
{
    const experimental::MedialResult m = experimental::medialAxis(makeRegion(c.operand(0)));
    long   failed = 0, nodes = 0, edges = 0, junctions = 0, cycles = 0;
    double radius = 0.0;
    for (const experimental::MedialComponent& p : m.components) {
        failed += p.status == Status::Fallback ? 1 : 0;
        nodes += static_cast<long>(p.nodes.size());
        edges += static_cast<long>(p.edges.size());
        cycles += p.cycles;
        for (const experimental::MedialNode& n : p.nodes) {
            junctions += n.kind == experimental::MedialNodeKind::Junction ? 1 : 0;
            radius = std::max(radius, n.radius);
        }
        for (const experimental::MedialEdge& e : p.edges)
            for (const experimental::MedialExtremum& x : e.extrema)
                radius = std::max(radius, x.at.radius);
    }
    out.setStatus(m.status);
    out.setCount("components", static_cast<long>(m.components.size()));
    out.setCount("failed", failed);
    out.setCount("nodes", nodes);
    out.setCount("edges", edges);
    out.setCount("junctions", junctions);
    out.setCount("cycles", cycles);
    out.value["radius"] = radius;
    return true;
}

const CclOpRegistrar kCircle("inscribed_circle", runCircle);
const CclOpRegistrar kAxis("medial_axis", runAxis);

} // namespace
