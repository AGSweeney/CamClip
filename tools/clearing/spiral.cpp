// CamClip v1. SPDX-License-Identifier: MIT
// Experimental program, not built by default: a spiral from the medial axis tree, and an engagement meter that knows nothing of how a path was made.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
#include "camclip/camclip.h"
#include "camclip/experimental/medial.h"
using namespace camclip;
namespace ex = camclip::experimental;
static const double PI = std::acos(-1.0);
static double dist(Point a, Point b) { return std::hypot(a.x - b.x, a.y - b.y); }
static Point mix(Point a, Point b, double t) { return {a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t}; }

// ---- The tree: centres of the axis and, as leaves, the contacts in boundary order.
struct TNode { Point p; int parent = -1; double t = 0, h = 0; std::vector<int> adj; };
struct Leaf { int node; double seg, ang; };
struct Tree { std::vector<TNode> n; std::vector<Leaf> leaves; std::vector<int> order; int root = -1; double height = 0; };

static double wrap(double a) { while (a < 0) a += 2 * PI; while (a >= 2 * PI) a -= 2 * PI; return a; }
static bool buildTree(const Region& P, const ex::MedialComponent& c, double step, Tree& T)
{
    if (c.status == Status::Fallback || c.status == Status::InvalidInput || c.cycles) return false;
    const Path& B = P.contours()[c.outer].path;
    const int N = (int)B.segmentCount();
    auto add = [&](Point p) { T.n.push_back({}); T.n.back().p = p; return (int)T.n.size() - 1; };
    auto link = [&](int a, int b) { T.n[a].adj.push_back(b); T.n[b].adj.push_back(a); };
    auto leaf = [&](int centre, Point on, ex::MedialSite s) {
        Leaf L; L.ang = 0;
        Point a = B.v[s.seg].p, b = B.v[(s.seg + 1) % N].p;
        if (s.vertex) {
            L.seg = s.seg;
            Point e = B.v[(s.seg + N - 1) % N].p; ArcInfo ai; double tx, ty;
            if (arcOf(B, (s.seg + N - 1) % N, ai)) { double k = ai.sweep > 0 ? 1 : -1; tx = -k * (a.y - ai.centre.y); ty = k * (a.x - ai.centre.x); }
            else { tx = a.x - e.x; ty = a.y - e.y; }
            Point q = T.n[centre].p;                       // the normal turns clockwise at a vertex into the region
            double g = wrap(std::atan2(tx, -ty) - std::atan2(q.y - a.y, q.x - a.x) + 1e-7);
            L.ang = 1e-12 + g;
        } else {
            ArcInfo ai; double f;
            if (arcOf(B, s.seg, ai)) { double d = std::atan2(on.y - ai.centre.y, on.x - ai.centre.x) - ai.startAngle; d = ai.sweep > 0 ? wrap(d + 1e-9) - 1e-9 : -(wrap(-d + 1e-9) - 1e-9); f = d / ai.sweep; }
            else { double dx = b.x - a.x, dy = b.y - a.y; f = ((on.x - a.x) * dx + (on.y - a.y) * dy) / (dx * dx + dy * dy); }
            L.seg = s.seg + std::min(1 - 1e-12, std::max(0.0, f)); L.ang = 0;
            if (f >= 1 - 1e-12) L.seg = s.seg + 1 - 1e-12;
        }
        L.node = add(on); link(centre, L.node); T.leaves.push_back(L);
    };
    for (auto& nd : c.nodes) add(nd.centre);
    for (size_t i = 0; i < c.nodes.size(); ++i)
        if (c.nodes[i].kind == ex::MedialNodeKind::Corner) {
            int e = c.nodes[i].edges[0]; const auto& E = c.edges[e];
            // the corner is the start of one of the two sites that follows the other
            int s = (E.a.seg + 1) % N == E.b.seg ? E.b.seg : E.a.seg;
            T.leaves.push_back({(int)i, (double)s, 0});
        }
    for (size_t e = 0; e < c.edges.size(); ++e) {
        const auto& E = c.edges[e];
        auto S = ex::sampleEdge(P, c, (int)e, step * 0.02);
        int prev = E.from;
        bool ca = c.nodes[E.from].kind == ex::MedialNodeKind::Corner, cb = c.nodes[E.to].kind == ex::MedialNodeKind::Corner;
        if (!ca) { leaf(E.from, S.front().onA, E.a); leaf(E.from, S.front().onB, E.b); }
        for (size_t i = 1; i < S.size(); ++i) {
            int k = std::max(1, (int)std::ceil(dist(S[i - 1].centre, S[i].centre) / step));
            for (int j = 1; j <= k; ++j) {
                bool last = i + 1 == S.size() && j == k;
                double f = (double)j / k;
                int q = last ? E.to : add(mix(S[i - 1].centre, S[i].centre, f));
                link(prev, q); prev = q;
                if (last && cb) break;
                leaf(q, mix(S[i - 1].onA, S[i].onA, f), E.a); leaf(q, mix(S[i - 1].onB, S[i].onB, f), E.b);
            }
        }
        for (int end = 0; end < 2; ++end) {                // the whole arc about its centre
            int nd = end ? E.to : E.from;
            if (c.nodes[nd].kind != ex::MedialNodeKind::ArcCentre) continue;
            Point q = c.nodes[nd].centre; ArcInfo ai;
            for (int s = 0; s < N; ++s)
                if (arcOf(B, s, ai) && dist(ai.centre, q) < 1e-6 * (1 + ai.radius) && std::fabs(ai.radius - c.nodes[nd].radius) < 1e-6 * (1 + ai.radius)) {
                    int k = std::max(2, (int)std::ceil(std::fabs(ai.sweep) * ai.radius / step));
                    for (int j = 1; j < k; ++j) { double a = ai.startAngle + ai.sweep * j / k; leaf(nd, {ai.centre.x + ai.radius * std::cos(a), ai.centre.y + ai.radius * std::sin(a)}, {c.outer, s, false}); }
                }
        }
    }
    std::stable_sort(T.leaves.begin(), T.leaves.end(), [](const Leaf& a, const Leaf& b) { return a.seg != b.seg ? a.seg < b.seg : a.ang < b.ang; });
    // the balanced root: the middle of the longest path
    auto far = [&](int s, std::vector<int>& par, std::vector<double>& d) {
        par.assign(T.n.size(), -1); d.assign(T.n.size(), -1); std::vector<int> st{s}; d[s] = 0; int best = s;
        while (!st.empty()) { int u = st.back(); st.pop_back(); if (d[u] > d[best]) best = u; for (int v : T.n[u].adj) if (d[v] < 0) { d[v] = d[u] + dist(T.n[u].p, T.n[v].p); par[v] = u; st.push_back(v); } }
        return best;
    };
    std::vector<int> par; std::vector<double> d;
    int u = far(0, par, d), w = far(u, par, d); double L = d[w]; int x = w;
    while (d[par[x]] > L / 2) x = par[x];
    int y = par[x]; double f = (L / 2 - d[y]) / (d[x] - d[y]);
    int r = add(mix(T.n[y].p, T.n[x].p, f));
    for (int& v : T.n[x].adj) if (v == y) v = r;
    for (int& v : T.n[y].adj) if (v == x) v = r;
    T.n[r].adj = {x, y}; T.root = r;
    T.order = {r}; std::vector<char> seen(T.n.size(), 0); seen[r] = 1;
    for (size_t i = 0; i < T.order.size(); ++i) for (int v : T.n[T.order[i]].adj) if (!seen[v]) { seen[v] = 1; T.n[v].parent = T.order[i]; T.order.push_back(v); }
    for (size_t i = T.order.size(); i-- > 1;) { auto& q = T.n[T.order[i]]; auto& p = T.n[q.parent]; p.h = std::max(p.h, q.h + dist(p.p, q.p)); }
    T.height = T.n[r].h;
    for (size_t i = 1; i < T.order.size(); ++i) { auto& q = T.n[T.order[i]]; auto& p = T.n[q.parent]; double le = dist(p.p, q.p); q.t = q.h + le > 0 ? p.t + le * (1 - p.t) / (q.h + le) : 1; if (q.h == 0) q.t = 1; }
    return T.order.size() == T.n.size();
}
static Point along(const Tree& T, int leafNode, double t)
{
    int q = leafNode; if (t >= 1) return T.n[q].p;
    while (T.n[q].parent >= 0 && T.n[T.n[q].parent].t > t) q = T.n[q].parent;
    int p = T.n[q].parent; if (p < 0) return T.n[q].p;
    double a = T.n[p].t, b = T.n[q].t; return mix(T.n[p].p, T.n[q].p, b > a ? std::min(1.0, (t - a) / (b - a)) : 1.0);
}
static std::vector<Point> spiral(const Tree& T, double stepover, int& laps, double& maxStep)
{
    laps = std::max(1, (int)std::ceil(T.height / stepover)); const size_t n = T.leaves.size();
    std::vector<double> f(n + 1, 0);
    for (size_t i = 0; i < n; ++i) f[i + 1] = f[i] + dist(T.n[T.leaves[i].node].p, T.n[T.leaves[(i + 1) % n].node].p);
    for (double& x : f) x /= f[n];
    std::vector<Point> out; maxStep = 0;
    for (int k = 0; k <= laps; ++k) for (size_t i = 0; i < n; ++i) {
        double t = std::min(1.0, (k + f[i]) / laps); Point q = along(T, T.leaves[i].node, t);
        if (k) maxStep = std::max(maxStep, dist(q, along(T, T.leaves[i].node, (k - 1 + f[i]) / laps)));
        if (out.empty() || dist(out.back(), q) > 1e-9) out.push_back(q);
    }
    out.push_back(T.n[T.leaves[0].node].p);
    return out;
}

// ---- The meter: the part of the rim no earlier position has cut. It knows nothing of how the path was made.
struct Meter {
    double r, ds; std::vector<Point> pts; std::unordered_map<long long, std::vector<int>> cells;
    static long long key(int i, int j) { return ((long long)i << 32) ^ (unsigned)j; }
    void put(Point p) { cells[key((int)std::floor(p.x / r), (int)std::floor(p.y / r))].push_back((int)pts.size()); pts.push_back(p); }
    double at(Point p) const {
        std::vector<std::pair<double, double>> iv; int ci = (int)std::floor(p.x / r), cj = (int)std::floor(p.y / r);
        for (int i = ci - 2; i <= ci + 2; ++i) for (int j = cj - 2; j <= cj + 2; ++j) {
            auto it = cells.find(key(i, j)); if (it == cells.end()) continue;
            for (int k : it->second) { double dx = pts[k].x - p.x, dy = pts[k].y - p.y, d = std::hypot(dx, dy); if (d >= 2 * r) continue; if (d < 1e-9) return 0;   // the tool has been here
               
                double a = wrap(std::atan2(dy, dx)), h = std::acos(d / (2 * r)); double lo = a - h, hi = a + h;
                if (lo < 0) { iv.push_back({lo + 2 * PI, 2 * PI}); lo = 0; } if (hi > 2 * PI) { iv.push_back({0, hi - 2 * PI}); hi = 2 * PI; } iv.push_back({lo, hi}); }
        }
        std::sort(iv.begin(), iv.end()); double un = 0, e = 0; for (auto& q : iv) { if (q.first > e) un += q.first - e; e = std::max(e, q.second); } un += std::max(0.0, 2 * PI - e); return un;
    }
};
struct Stats { double len = 0, mean = 0, p95 = 0, p99 = 0, max = 0, air = 0, over = 0; Point where; };
static Stats measure(const std::vector<std::vector<Point>>& paths, double r, double target, double skip)
{
    Meter m{r, r * 0.02, {}, {}}; std::vector<double> a; Stats s; double run = 0;
    for (auto& P : paths) for (size_t i = 0; i < P.size(); ++i) {
        if (!i) { m.put(P[0]); continue; }
        double L = dist(P[i - 1], P[i]); int k = std::max(1, (int)std::ceil(L / m.ds));
        for (int j = 1; j <= k; ++j) { Point q = mix(P[i - 1], P[i], (double)j / k); double e = m.at(q); m.put(q); run += L / k; s.len += L / k;
            if (run > skip) { a.push_back(e); if (e > s.max) { s.max = e; s.where = q; } } }
    }
    for (double e : a) { s.mean += e; s.air += e < 0.05; s.over += e > target * 1.1; } s.mean /= a.size(); s.air /= a.size(); s.over /= a.size();
    std::sort(a.begin(), a.end()); s.p95 = a[a.size() * 95 / 100]; s.p99 = a[a.size() * 99 / 100]; return s;
}
static int crossings(const std::vector<Point>& p)
{
    std::unordered_map<long long, std::vector<int>> g; double c = 0; for (size_t i = 1; i < p.size(); ++i) c = std::max(c, dist(p[i - 1], p[i])); c = std::max(c, 1e-3); int n = 0;
    auto o = [](Point a, Point b, Point q) { return (b.x - a.x) * (q.y - a.y) - (b.y - a.y) * (q.x - a.x); };
    for (int i = 0; i + 1 < (int)p.size(); ++i) { int x = (int)std::floor(p[i].x / c), y = (int)std::floor(p[i].y / c);
        for (int u = x - 2; u <= x + 2; ++u) for (int v = y - 2; v <= y + 2; ++v) { auto it = g.find(Meter::key(u, v)); if (it == g.end()) continue;
            for (int j : it->second) if (j + 1 < i) { double e = 1e-9, a = o(p[i], p[i + 1], p[j]), b = o(p[i], p[i + 1], p[j + 1]), d = o(p[j], p[j + 1], p[i]), f = o(p[j], p[j + 1], p[i + 1]);
                if (((a > e && b < -e) || (a < -e && b > e)) && ((d > e && f < -e) || (d < -e && f > e))) ++n; } }
        g[Meter::key(x, y)].push_back(i); }
    return n;
}
static void svg(const std::string& name, const Region& pocket, const std::vector<std::vector<Point>>& ps)
{
    Box b = bounds(pocket.contours()[0].path); FILE* f = std::fopen(("build/clr_" + name + ".svg").c_str(), "w");
    std::fprintf(f, "<svg xmlns='http://www.w3.org/2000/svg' width='900' viewBox='%g %g %g %g'><rect x='%g' y='%g' width='100%%' height='100%%' fill='white'/><g transform='scale(1,-1)' fill='none' stroke-width='0.25'>", b.xmin - 2, -b.ymax - 2, b.xmax - b.xmin + 4, b.ymax - b.ymin + 4, b.xmin - 2, -b.ymax - 2);
    auto poly = [&](const std::vector<Point>& q, const char* col) { std::fprintf(f, "<polyline stroke='%s' points='", col); for (Point p : q) std::fprintf(f, "%.3f,%.3f ", p.x, p.y); std::fprintf(f, "'/>"); };
    for (auto& c : pocket.contours()) { auto q = flatten(c.path, 0.01); q.push_back(q[0]); poly(q, "black"); } for (auto& q : ps) poly(q, "#c00"); std::fprintf(f, "</g></svg>"); std::fclose(f);
}
int main(int argc, char** argv)
{
    const int only = argc > 1 ? std::atoi(argv[1]) : -1; const double onlySo = argc > 2 ? std::atof(argv[2]) : 0; int idx = -1;
    const double r = 5;
    if (only < 0) { // the meter against closed forms: a straight side cut of width ae: acos(1 - ae/r); a full slot: pi
        Meter m{r, r * 0.02, {}, {}}; for (double x = -40; x <= 40; x += m.ds) m.put({x, 0}); double worst = 0;
        for (double ae : {0.5, 1.0, 2.0, 5.0}) { Meter k = m; double e = 0; for (double x = -20; x <= 20; x += k.ds) { e = k.at({x, ae}); k.put({x, ae}); } double w = std::acos(1 - ae / r); worst = std::max(worst, std::fabs(e - w)); std::printf("meter side cut %.1f: %.2f deg, closed form %.2f\n", ae, e * 180 / PI, w * 180 / PI); }
        Meter k{r, r * 0.02, {}, {}}; double e = 0; for (double x = 0; x <= 40; x += k.ds) { e = k.at({x, 0}); k.put({x, 0}); } std::printf("meter slot: %.2f deg (180)\n", e * 180 / PI);
    }
    Path L; L.moveTo({0, 0}).lineTo({100, 0}).lineTo({100, 40}).lineTo({45, 40}).lineTo({45, 90}).lineTo({0, 90}).close();
    Path bell; bell.moveTo({0, 0}).lineTo({40, 0}).lineTo({40, 18}).lineTo({70, 18}).lineTo({70, 0}).lineTo({120, 0}).lineTo({120, 50}).lineTo({70, 50}).lineTo({70, 32}).lineTo({40, 32}).lineTo({40, 50}).lineTo({0, 50}).close();
    Path arcs; arcs.moveTo({0, 0}).lineTo({80, 0}).bulgeTo({80, 50}, 1.0).lineTo({55, 50}).bulgeTo({25, 50}, -0.6).lineTo({0, 50}).close();
    std::vector<std::pair<std::string, Path>> F = {{"square", rect(0, 0, 60, 60)}, {"rect", rect(0, 0, 120, 50)}, {"circle", circle({0, 0}, 30)}, {"round", roundedRect({50, 30}, 50, 30, 12)}, {"L", L}, {"dumbbell", bell}, {"arcs", arcs}};
    for (double so : {1.0, 2.0}) { if (onlySo > 0 && so != onlySo) continue; idx = -1;
        double tg = std::acos(1 - so / r); if (only < 0) std::printf("\nstep-over %.1f, tool radius %.0f: a straight cut engages %.1f deg\n%-10s %-7s %5s %8s %6s %6s %6s %6s %6s %6s  %s\n", so, r, tg * 180 / PI, "pocket", "path", "laps", "length", "mean", "p95", "p99", "max", "air%", "over%", "notes");
        for (auto& fx : F) { if (++idx != only && only >= 0) continue;
            Region pocket = makeRegion(fx.second), P = offset(pocket, -r); if (P.size() != 1) { std::printf("%s: %d parts\n", fx.first.c_str(), (int)P.size()); continue; }
            auto t0 = std::chrono::steady_clock::now(); auto M = ex::medialAxis(P); Tree T; if (!buildTree(P, M.components[0], so / 2, T)) { std::printf("%-10s no tree\n", fx.first.c_str()); continue; }
            int laps; double ms; auto S = spiral(T, so, laps, ms); double t1 = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            std::vector<std::vector<Point>> rings; auto R = offsetRings(P, 0.0, so); for (size_t i = R.size(); i-- > 0;) for (auto& c : R[i].contours()) { auto q = flatten(c.path, 0.001); if (q.empty()) continue; q.push_back(q[0]); rings.push_back(q); }
            auto pr = [&](const char* k, int n, Stats s, std::string note) { double d = 180 / PI; std::printf("%-10s %-7s %5d %8.0f %6.1f %6.1f %6.1f %6.1f %6.1f %6.1f  %s\n", fx.first.c_str(), k, n, s.len, s.mean * d, s.p95 * d, s.p99 * d, s.max * d, s.air * 100, s.over * 100, note.c_str()); };
            char b[200]; Stats a = measure({S}, r, tg, 2 * PI * so * 2); std::snprintf(b, 200, "max step %.3f, %d crossings, %.1f ms, worst at %.1f,%.1f", ms, crossings(S), t1, a.where.x, a.where.y); pr("spiral", laps, a, b);
            pr("rings", (int)rings.size(), measure(rings, r, tg, 2 * PI * so * 2), ""); if (so == 2.0) { svg(fx.first, pocket, {S}); }
        }
    }
}
