// CamClip 1.1. SPDX-License-Identifier: MIT
//
// EXPERIMENTAL: the medial axis of a pocket of two rooms, a corridor and a round island: its graph, where a round tool
// of a given radius fits, and a drawing (docs/medial-axis.md). See README.md.
//
//   medial_axis [radius [drawing.svg]]      the tool radius, default 5
//
// Exit status 0 when every check passes.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "camclip/camclip.h"
#include "camclip/experimental/medial.h"

using namespace camclip;
using namespace camclip::experimental;

namespace {

int failures = 0;

void check(bool ok, const char* what)
{
    std::printf("  %-58s %s\n", what, ok ? "ok" : "FAILED");
    if (!ok)
        ++failures;
}

const char* name(MedialNodeKind k)
{
    switch (k) {
    case MedialNodeKind::Corner: return "corner";
    case MedialNodeKind::ArcCentre: return "arc centre";
    case MedialNodeKind::SiteChange: return "site change";
    case MedialNodeKind::Junction: return "junction";
    case MedialNodeKind::Isolated: return "isolated";
    }
    return "";
}

const char* name(ClearanceEventKind k)
{
    switch (k) {
    case ClearanceEventKind::Maximum: return "widest place";
    case ClearanceEventKind::Neck: return "neck";
    case ClearanceEventKind::Loop: return "loop closes";
    }
    return "";
}

// The boundary with its arcs as arcs, the axis as short lines, a disk at every event. Returns false when the file
// cannot be written.
bool draw(const char* file, const Region& r, const MedialResult& m, double tol)
{
    std::FILE* f = std::fopen(file, "w");
    if (f == nullptr)
        return false;
    const Box    b = r.bounds();
    const double w = b.xmax - b.xmin, h = b.ymax - b.ymin, pen = 0.003 * std::max(w, h);
    std::fprintf(f, "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"%g %g %g %g\">\n<g transform=\"scale(1,-1)\" "
                    "fill=\"none\" stroke-width=\"%g\">\n",
                 b.xmin - 0.02 * w, -b.ymax - 0.02 * w, 1.04 * w, h + 0.04 * w, pen);
    std::fprintf(f, "<path fill=\"#eef2f6\" fill-rule=\"evenodd\" stroke=\"#1f2933\" d=\"");
    for (const Path& p : r.paths()) {
        std::fprintf(f, "M%.9g %.9g", p.v[0].p.x, p.v[0].p.y);
        for (std::size_t i = 0; i < p.segmentCount(); ++i) {
            const Point  q = p.v[(i + 1) % p.v.size()].p;
            const double g = p.v[i].bulge;
            if (g == 0.0) {
                std::fprintf(f, "L%.9g %.9g", q.x, q.y);
                continue;
            }
            const double chord = std::hypot(q.x - p.v[i].p.x, q.y - p.v[i].p.y);
            const double radius = 0.25 * chord * (1.0 + g * g) / std::fabs(g);
            std::fprintf(f, "A%.9g %.9g 0 %d %d %.9g %.9g", radius, radius, std::fabs(g) > 1.0 ? 1 : 0, g > 0.0 ? 1 : 0, q.x,
                         q.y);
        }
        std::fprintf(f, "Z");
    }
    std::fprintf(f, "\"/>\n");
    for (const MedialComponent& c : m.components) {
        for (int e = 0; e < static_cast<int>(c.edges.size()); ++e) {
            std::fprintf(f, "<polyline stroke=\"#c2410c\" points=\"");
            for (const MedialSample& s : sampleEdge(r, c, e, tol))
                std::fprintf(f, "%.9g,%.9g ", s.centre.x, s.centre.y);
            std::fprintf(f, "\"/>\n");
        }
        for (const MedialNode& n : c.nodes)
            std::fprintf(f, "<circle cx=\"%.9g\" cy=\"%.9g\" r=\"%g\" fill=\"#c2410c\"/>\n", n.centre.x, n.centre.y, 1.5 * pen);
        for (const ClearanceEvent& e : clearanceEvents(r, c))
            std::fprintf(f, "<circle cx=\"%.9g\" cy=\"%.9g\" r=\"%.9g\" stroke=\"%s\" stroke-opacity=\"0.6\"/>\n", e.centre.x,
                         e.centre.y, e.radius, e.kind == ClearanceEventKind::Maximum ? "#1d4ed8" : "#15803d");
    }
    std::fprintf(f, "</g>\n</svg>\n");
    return std::fclose(f) == 0;
}

} // namespace

int main(int argc, char** argv)
{
    const double radius = argc > 1 ? std::strtod(argv[1], nullptr) : 5.0;

    // Two rooms, 40 x 40 with rounded corners, a corridor 8 wide between them, a round island in the second room.
    const Region pocket = makeRegion(Paths{roundedRect({20, 20}, 20, 20, 6), roundedRect({90, 20}, 20, 20, 6),
                                           rect(39, 16, 71, 24), reversed(circle({92, 20}, 5))});
    std::printf("pocket: %zu loops, %zu segments\n", pocket.size(), pocket.segmentCount());

    const MedialResult axis = medialAxis(pocket);
    if (axis.status == Status::Fallback || axis.status == Status::InvalidInput || axis.components.empty()) {
        std::printf("no axis: %s\n", reasonText(axis.reason));
        return 1;
    }
    const MedialComponent& c = axis.components[0];
    std::printf("axis: %zu nodes, %zu edges, %d closed curves\n", c.nodes.size(), c.edges.size(), c.cycles);
    for (const MedialNode& n : c.nodes)
        if (n.kind != MedialNodeKind::SiteChange)
            std::printf("  %-11s (%9.4f, %9.4f)  clearance %8.4f  edges %zu\n", name(n.kind), n.centre.x, n.centre.y, n.radius,
                        n.edges.size());

    // Every sample against a distance query that knows nothing of the axis.
    const double  tol = 0.005, eps = 4.0 * pocket.tolerance();
    const Locator locator(pocket);
    double        worst = 0.0, length = 0.0;
    std::size_t   samples = 0;
    for (int e = 0; e < static_cast<int>(c.edges.size()); ++e) {
        const std::vector<MedialSample> line = sampleEdge(pocket, c, e, tol);
        for (std::size_t i = 0; i < line.size(); ++i) {
            worst = std::max(worst, std::fabs(locator.nearest(line[i].centre).distance - line[i].radius));
            if (i > 0)
                length += std::hypot(line[i].centre.x - line[i - 1].centre.x, line[i].centre.y - line[i - 1].centre.y);
        }
        samples += line.size();
    }
    std::printf("samples: %zu to %g, length of the axis %.3f, largest error of a clearance %.2g\n", samples, tol, length, worst);
    check(c.cycles == 1, "one closed curve, around the island");
    check(worst <= eps, "every sample has the clearance it states");

    std::printf("events, for a tool that shrinks:\n");
    double neck = 0.0;
    for (const ClearanceEvent& e : clearanceEvents(pocket, c)) {
        std::printf("  radius %8.4f  %-12s at (%9.4f, %9.4f)\n", e.radius, name(e.kind), e.centre.x, e.centre.y);
        if (e.kind == ClearanceEventKind::Neck)
            neck = e.radius;                     // the last one is the corridor
    }
    check(std::fabs(neck - 4.0) <= eps, "the corridor is the narrowest neck, half width 4");

    const ClearanceParts parts = clearanceParts(pocket, c, radius);
    std::printf("a tool of radius %g: %zu separate parts%s\n", radius, parts.parts.size(), parts.ambiguous ? " (at an event)" : "");
    for (const ClearancePart& p : parts.parts)
        std::printf("  largest clearance %8.4f at (%9.4f, %9.4f), closed curves %d\n", p.radius, p.centre.x, p.centre.y, p.loops);
    const Region reach = offset(pocket, -radius);
    if (!parts.ambiguous && reach.status() != Status::Fallback)
        check(parts.parts.size() == reach.outerContours().size(), "as many parts as the pocket shrunk by the radius has");

    if (argc > 2) {
        const bool written = draw(argv[2], pocket, axis, tol);
        std::printf("drawing: %s %s\n", argv[2], written ? "written" : "not written");
        failures += written ? 0 : 1;
    }
    return failures == 0 ? 0 : 1;
}
