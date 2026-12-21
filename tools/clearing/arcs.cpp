// CamClip v1. SPDX-License-Identifier: MIT
// Experimental program, not built by default: the engagement along the paths of clearingPaths, by the meter of spiral.cpp.
#define main spiral_main
#include "spiral.cpp"
#undef main
#include "camclip/query.h"
#include "camclip/experimental/clearing.h"
struct Move { std::vector<Point> p; bool cut; };
int main(int argc, char** argv)
{
    const int only = std::atoi(argv[1]); const double so = std::atof(argv[2]), r = 5, tg = std::acos(1 - so / r), G = 180 / PI;
    Path L; L.moveTo({0, 0}).lineTo({100, 0}).lineTo({100, 40}).lineTo({45, 40}).lineTo({45, 90}).lineTo({0, 90}).close();
    Path bell; bell.moveTo({0, 0}).lineTo({40, 0}).lineTo({40, 18}).lineTo({70, 18}).lineTo({70, 0}).lineTo({120, 0}).lineTo({120, 50}).lineTo({70, 50}).lineTo({70, 32}).lineTo({40, 32}).lineTo({40, 50}).lineTo({0, 50}).close();
    Path arcs; arcs.moveTo({0, 0}).lineTo({80, 0}).bulgeTo({80, 50}, 1.0).lineTo({55, 50}).bulgeTo({25, 50}, -0.6).lineTo({0, 50}).close();
    std::vector<std::pair<std::string, Paths>> F = {{"square", {rect(0, 0, 60, 60)}}, {"rect", {rect(0, 0, 120, 50)}}, {"round", {roundedRect({50, 30}, 50, 30, 12)}}, {"L", {L}}, {"dumbbell", {bell}}, {"arcs", {arcs}},
        {"island", {rect(0, 0, 100, 70), reversed(circle({45, 38}, 12))}}, {"islands", {rect(0, 0, 130, 80), reversed(circle({35, 40}, 10)), reversed(rect(65, 25, 85, 45)), reversed(circle({105, 58}, 7))}}, {"slot", {rect(0, 0, 90, 13)}}};
    auto& fx = F[only]; Region pocket = makeRegion(fx.second), P = offset(pocket, -r); ex::ClearingOptions o; o.toolRadius = r; o.engagement = tg; o.bothDirections = argc > 3 && std::string(argv[3]) == "both";
    auto t0 = std::chrono::steady_clock::now(); auto X = ex::clearingPaths(pocket, o); const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); P = X.centres;
    struct { std::vector<Move> moves; int arcs = 0, routed = 0, narrow = 0; } C;
    for (auto& q : X.parts) { C.narrow += q.over; for (auto& mv : q.moves) { C.moves.push_back({flatten(mv.path, 2e-4), mv.kind != ex::ClearMoveKind::Link}); if (mv.kind == ex::ClearMoveKind::Link) C.routed += !mv.smooth; else ++C.arcs; } }
    Locator lo(P); double outside = 0, cutL = 0, airL = 0; Meter m{r, r * 0.02, {}, {}}; std::vector<std::pair<double, double>> a; double airMax = 0, worst = 0, run = 0; Point w{}, wa{};
    size_t entry = 0; for (auto& mv : C.moves) { bool first = entry++ == 0; for (size_t i = 0; i < mv.p.size(); ++i) {
        Location where = lo.locate(mv.p[i], 1e-6); if (where == Location::Outside) outside = std::max(outside, lo.nearest(mv.p[i]).distance);
        if (!i) { if (m.pts.empty()) m.put(mv.p[0]); continue; } double D = dist(mv.p[i - 1], mv.p[i]); int k = std::max(1, (int)std::ceil(D / m.ds)); (mv.cut ? cutL : airL) += D;
        for (int j = 1; j <= k; ++j) { Point q = mix(mv.p[i - 1], mv.p[i], (double)j / k); double e = m.at(q); m.put(q); run += D / k; if (first) continue; if (mv.cut) { a.push_back({e, D / k}); if (e > worst) { worst = e; w = q; } } else if (e > airMax) { airMax = e; wa = q; } } } }
    // What is left of all a round tool can reach, as the distance beyond the tool, before the pass along the wall.
    Region reach = offset(P, r); Box b = bounds(pocket.contours()[0].path); double left = 0; int nl = 0, ng = 0; Point wl{};
    for (double x = b.xmin + 0.13; x < b.xmax; x += 0.37) for (double y = b.ymin + 0.17; y < b.ymax; y += 0.37) { Point q{x, y}; if (locate(reach, q, 1e-6) != Location::Inside) continue; ++ng; double d = 1e9; int ci = (int)std::floor(x / r), cj = (int)std::floor(y / r);
        for (int i = ci - 2; i <= ci + 2; ++i) for (int j = cj - 2; j <= cj + 2; ++j) { auto it = m.cells.find(Meter::key(i, j)); if (it != m.cells.end()) for (int k : it->second) d = std::min(d, dist(m.pts[k], q)); }
        if (d > r + 1e-3) { ++nl; if (d - r > left) { left = d - r; wl = q; } } }
    std::vector<Point> all; for (auto& mv : C.moves) all.insert(all.end(), mv.p.begin(), mv.p.end()); svg("arcs_" + fx.first, pocket, {all});
    // Shares and percentiles by length.
    double mean = 0, over = 0, sum = 0; for (auto& q : a) { sum += q.second; mean += q.first * q.second; over += q.first > tg * 1.1 ? q.second : 0; } mean /= sum; std::sort(a.begin(), a.end());
    auto pct = [&](double f) { double z = 0; for (auto& q : a) if ((z += q.second) >= f * sum) return q.first; return a.back().first; };
    std::printf("%-9s target %.1f: cut %6.0f air %6.0f, cuts %4d, links with a corner %d | mean %5.1f p95 %5.1f p99 %5.1f max %5.1f at %.1f,%.1f | over %.2f%% | air max %.1f at %.1f,%.1f | narrow %d | outside %.1e | left %.3f at %.1f,%.1f (%d of %d) | %.1f ms\n", fx.first.c_str(), tg * G, cutL, airL, C.arcs, C.routed, mean * G, pct(0.95) * G, pct(0.99) * G, worst * G, w.x, w.y, 100.0 * over / sum, airMax * G, wa.x, wa.y, C.narrow, outside, left, wl.x, wl.y, nl, ng, ms);
}
