// CamClip v1. SPDX-License-Identifier: MIT
//
// Module clip: open paths against a region by
// the direct method (no arrangement), the predicates built on it, level intervals and the
// bounds of the part of a region inside a window. Regions are made from known simple loops
// with RegionAccess::assemble; the oracles are those of tests/support/oracle.h (long double
// ray casting and brute-force distances, no code shared with the library).
//
//   C4.1  fixed cases with known pieces (side and arc-length interval of every piece): lines
//         along a boundary edge, inside one edge, along two edges, through two vertices,
//         touching a corner, ending inside, starting on the boundary, ending on a vertex;
//         a line tangent to an arc from outside and from inside the material, a chord of a
//         circle, a path running along an arc of the region, a closed path, a path arc over
//         half a turn, a level line along the step of an L shape, an empty region. In 8
//         orientations and at every scale 2^k, k from -10 to 10; interval ends within 4 eps
//   C4.2  level intervals against closed forms: circles, an annulus, rounded rectangles at
//         random levels (the end within eps / 8 of the arc, the residual bound of the contacts, and
//         |x - x*| sin(phi) within eps / 8 against x* = cx +/- sqrt(r^2 - h^2) in long
//         double); a level along a horizontal edge (the whole edge), through the step of an
//         L shape (one interval), tangent to a circle (none), outside (none), minLength;
//         levelIntervalsX on the diagonal mirror equal to levelIntervalsY within eps / 4
//   C4.3  power-of-two scaling (G14): every piece at 2^k equal to the piece at 2^0 times 2^k,
//         bit for bit, k from -40 to 40
//   C4.4  boundsInWindow closed forms (the box of the regularised intersection): a disc cut
//         by windows through its centre, at a quarter of its radius, containing it, missing
//         it, a window inside it, a window of no width and of no area (empty); a square plate
//         with a square hole; an L shape whose step lies on a window edge (no area behind it),
//         a rectangle touching a window along an edge from outside, a diamond touching
//         windows at a point (all empty); a disc cut by windows of 1e12 (within 4 eps of the
//         region's own tolerance); windows with infinite edges (the plane, half-planes, a
//         strip, a quadrant) equal to the same windows with edges at +/-1e308, bit for bit
//   C4.5  passes near a vertex: the line x + y = c eps past the corner of a square for c from
//         -16 to 16, the same past a vertex of a circle, a path ending within eps / 4 of
//         the boundary, a segment shorter than eps / 2 across the boundary
//   C4.7  runs at about eps from the boundary without an overlap: path arcs concentric with
//         a region arc at r +/- c eps (c from 0.5 to 2, 1 exactly included) that run past the
//         end of the region arc, and lines parallel to an edge at c eps that run past its
//         corner, at 40 sizes; every case through the checks of P20 with the dense sampling
//         of G3
//   P20   (without its arrangement half, t_clip_ref): random regions with holes and
//         arcs, random open and closed paths with arcs (bulges up to 3), paths through
//         vertices of the region, paths along runs of its boundary (and reversed), in 8
//         orientations and at scales 2^-10 .. 2^10:
//           P20.1 pieces partition each path by arc length: s0 = 0, s1 = length, contiguous,
//                 each piece's ends equal to its neighbours', bit for bit, the first and last
//                 point the path's own, each piece as long as its interval, on its source
//           P20.2 middles agree with locate(region, middle, eps); a Boundary middle that
//                 locate puts off the boundary is within eps (1 + 1/16) of it by the oracle
//                 (the rounding of G10)
//           G3    every cut point within 4 eps of the boundary; every sampled point of a
//                 piece farther than 4 eps from the boundary is on the piece's side by the
//                 oracle; no point of a Boundary piece farther than 4 eps from the boundary.
//                 Each segment of a piece is sampled at u / 8 and at 2^-k and 1 - 2^-k for k
//                 from 4 to 24 (a piece can go wrong in a short part near its end), the ends
//                 of a Boundary piece included
//           P20.3 sides, within, avoids, crosses agree with the pieces
//           P20.4 Locator::clipOpen, sides, within, avoids equal the plain functions, bit for
//                 bit; clipInside and clipOutside are the selections of clipOpen
//           P20.7 the pieces of each path in a call equal those of the path alone, bit for
//                 bit (each path has the eps of its own box and the region's)
//           P20.5 boundsInWindow against a dense sampling of the boundary of the
//                 regularised R n W (a point of the boundary of R counts if the point 16 eps
//                 to its left, into R, is in W and inside R by the oracle): the sampled box
//                 inside the result grown by 4 eps, the result inside the sampled box grown by
//                 the sampling step and 4 eps; for the second, the points of the edges of W
//                 in the interior of R nearer than 4 eps to its boundary count too
//           P20.6 boundsInWindow on histogram polygons of integer heights, with and without a
//                 hole, against integer windows (most sharing a line with an edge of the
//                 region) in 8 orientations: equal to the exact box of the regularised
//                 intersection, cell by cell
//   C4.9  arcs above the radius cap (Rmax / 2, Rmax, 2 Rmax, up to 1e16) and flat arcs (radius
//         1e4, sagitta 1e-3), as paths and as region edges, against an oracle in the chord
//         frame of each segment: partition, G3 and sides as in validate, and the kinds expected
//         8 eps inside and outside
//   C4.10 the pieces of a path do not change with another path in the call
//   C4.11 (in C4.1) segments of no length inside, outside, at a crossing, on an edge, at a
//         corner, with a bulge, in a closed path, and paths made only of them
//   C4.12 subnormal bulges (2^-1074 up to DBL_MIN), as paths and as region edges, in 8
//         orientations and both directions: every call ends, the chord-frame oracle of C4.9
//         (partition, G3, sides, the kinds expected), clipInside / clipOutside, and at most 64
//         kernel calls per case; the same for normal bulges whose radius is beyond the
//         doubles (1e-300 on chords of 1e9 and 1e12, inside the input domain); on chords of
//         1e100 and 1e300 outside the domain (options.h): refused, no
//         piece and every predicate false
//   C4.13 pieces of arcs near a full turn (gaps 1e-2 to 1e-13 of a turn, radii 1 to 1000), cut
//         near their start or both ends: every piece on its source arc within eps / 16 (256
//         samples per segment), the lengths adding up to the source's within pi eps / 16 per
//         placed point; INFO a single arc with the bulge of the fraction, for comparison.
//         Second form: arcs of radius 1, 10 and 1000 with gaps 1e-2 to 1e-13, both directions
//         of sweep, crossing a rectangle in the middle of their sweep, and the case of the
//         report (a chord of 15.6 eps): every cut point within 4 eps of the boundary (G3 by
//         the oracle), every piece on its source within eps / 16, validate; far out at every
//         shift, 2^40 included
//   C4.14 C4.1, C4.2 (discs and annuli), C4.3, C4.5, C4.7, C4.9, C4.12, C4.13 and the random
//         corpus of P20 with P20.5, on drawings moved 2^20 to 2^40 times their size from the
//         origin, where eps is 32 ulp(X) (options.h); reported as "C4.14 far: ..."
//   C4.15 a path along the whole boundary of a 100-, 1,000- and 10,000-gon: the overlap
//         records are looked at once each by the classification
//   C4.16 paths that reach far (bulges 1.5 to DBL_MAX on chords of 1e8 to 1.7e308, lines and
//         half turns longer than DBL_MAX): every call ends; no piece and every predicate false
//         exactly where the path is outside the input domain (this includes every path
//         normalizePath refuses or whose length is +inf); otherwise a partition with sides,
//         the predicates, the Locator and the selections agreeing
//   C4.17 a path on, near and across a region arc just above the radius cap at the floor of
//         eps (8,807 chords each): at most 8 kernel calls per chord
//   C4.18 a path along part of that arc at 0.9 to 1.1 eps from it, both directions: thousands of
//         stretches go to the cover test; its work (region pieces formed, path pieces looked
//         at, pairs given breaks) at most 8 per chord and stretch, kernel calls at most 8 per
//         chord
//   C4.19 lines across region edges at the upper edge of the input domain (squares of half
//         side 2^248 and 1.3 2^249, half discs of radius 2^248 and 1.3 2^249): Inside then
//         Outside, the cut within 4 eps of the edge, locate, sides and the predicates
//         agreeing, validate. Edges longer than DBL_MAX (half sides
//         8.9e307 to 1.19e308) are outside the domain: refused, no piece
//   C4.20 the whole input domain: the drawings decided by the cover test (concentric
//         arcs at about eps from a region arc, past its end, found by stepping r + eps by
//         units of the last place), the runs of C4.7 near the origin and 2^20 and 2^40 sizes
//         out, the random corpus of C4.3 and the fixed cases of C4.1, scaled by 2^k at both
//         ends of the domain, the steps next to them and every multiple of 16 between: validate
//         (G3, P20.1 to P20.4, P20.7), the pieces those at scale 1 scaled bit for bit (G14),
//         ClipStats::coverWitnesses equal to those at scale 1 and at least one at every scale;
//         one step beyond each end refused (no piece for an input outside, predicates false,
//         the Locator forms too); the fixed cases against their closed forms at both ends
//   C4.23 the work of every clip of C4.20 against bounds in its pieces: kernel
//         calls at most path pieces times distinct region pieces, stretches at most segments
//         plus 12 per kernel call, cover pairs at most cover pieces times distinct region
//         pieces, cover breaks at most two per part and per piece and 12 per pair, requests
//         for region pieces at most (segments + cover pieces) times distinct region segments,
//         pieces formed at most requests times the most pieces of one segment; the clip ends
//         on every input
//   C4.22 the cover test itself (farWitness) over the whole domain, near the origin and 2^20,
//         2^30 and 2^40 sizes out: lines and concentric arcs past a corner or the end of a
//         region arc (witness Outside), a line rising from an edge (Inside), and the same
//         stopping within sqrt 2 eps (no witness); at least one witness found at every scale
//         and place; with the caller's eps 2^250 no witness at any scale
//   C4.21 every public entry point of clip at the edges of the domain: lines across a square
//         of half side 2^249 with half diagonal exactly 2^250 and across a region of half
//         diagonal just over 2^-250 against the closed form, level intervals, boundsInWindow,
//         the eps of Options at 2^-250 and 2^250; one double beyond each edge refused
//   C4.6  the lead test through a Locator: 10,000 leads (a line and an
//         arc near the outline) against bird1 (or the stand-in outline), sides() per
//         lead within 20 microseconds
//   C4.8  sides() and the predicates stop as soon as their answer is known: a path of
//         1,003 segments whose first three give all three kinds is classified up to its
//         fourth segment for sides(), its first for within(), its second for crosses(); the
//         answers are those of the pieces; a path that never leaves the region is taken whole
//   P27   determinism: the whole corpus of P20 twice gives the same pieces bit for bit

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "camclip/clip.h"
#include "camclip/measure.h"
#include "camclip/query.h"
#include "check.h"
#include "real.h"
#include "clip/clipcore.h"
#include "core/pathops.h"
#include "core/region_access.h"
#include "dxfmin.h"
#include "gen.h"
#include "timing.h"
#include "geom/arcmath.h"
#include "oracle.h"

using namespace camclip;
using namespace camclip::test;

namespace {

const double kPi = 3.14159265358979323846;

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

// The prefix of every guarantee id: empty near the origin, "C4.14 far: " while the checks run on
// drawings moved far from it, so that their worst cases are reported apart.
std::string g_prefix;

std::string gid(const char* name)
{
    return g_prefix + name;
}

const char* sideName(Side s)
{
    return s == Side::Inside ? "Inside" : (s == Side::Outside ? "Outside" : "Boundary");
}

Region regionOf(const Paths& loops, const std::vector<int>& parent)
{
    return RegionAccess::assemble(loops, parent, tolerance(bounds(loops)));
}

double epsOf(const Region& r, const Paths& paths)
{
    Box b = r.bounds();
    for (const Path& p : paths) {
        const Box q = bounds(p);
        if (q.empty())
            continue;
        if (b.empty()) {
            b = q;
            continue;
        }
        b.xmin = std::min(b.xmin, q.xmin);
        b.ymin = std::min(b.ymin, q.ymin);
        b.xmax = std::max(b.xmax, q.xmax);
        b.ymax = std::max(b.ymax, q.ymax);
    }
    return tolerance(b);
}

bool sameBits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof a) == 0;
}

bool samePath(const Path& a, const Path& b)
{
    if (a.closed != b.closed || a.v.size() != b.v.size())
        return false;
    for (std::size_t i = 0; i < a.v.size(); ++i) {
        if (!sameBits(a.v[i].p.x, b.v[i].p.x) || !sameBits(a.v[i].p.y, b.v[i].p.y))
            return false;
        if (i + 1 < a.v.size() && !sameBits(a.v[i].bulge, b.v[i].bulge))
            return false;
        if (std::memcmp(&a.v[i].tag, &b.v[i].tag, sizeof(Tag)) != 0 && i + 1 < a.v.size())
            return false;
    }
    return true;
}

bool samePieces(const std::vector<ClipPiece>& a, const std::vector<ClipPiece>& b)
{
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i].side != b[i].side || a[i].source != b[i].source || !sameBits(a[i].s0, b[i].s0)
            || !sameBits(a[i].s1, b[i].s1) || !samePath(a[i].path, b[i].path))
            return false;
    }
    return true;
}

// The drawing moved by t: every vertex rounded to the doubles there, bulges unchanged.
Path moved(const Path& p, Point t)
{
    Path out = p;
    for (camclip::Vertex& v : out.v) {
        v.p.x += t.x;
        v.p.y += t.y;
    }
    return out;
}

Paths moved(const Paths& ps, Point t)
{
    Paths out;
    for (const Path& p : ps)
        out.push_back(moved(p, t));
    return out;
}

Point lastPoint(const Path& p)
{
    if (p.closed)
        return p.v.front().p;
    return p.v.back().p;
}

// The length of a piece and its point at arc length t, by geom's own functions. A piece is a
// part of its source and may be smaller than the floor of the input domain, where the public
// measures refuse it (options.h); geom's are exact at every size.
double pieceLength(const Path& p)
{
    return detail::pathLength(p);
}

Point piecePointAt(const Path& p, double t)
{
    const std::size_t n = detail::segCount(p);
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Seg s = detail::segOf(p, i);
        const double l = detail::same(s.a, s.b) ? 0.0 : detail::segLength(s.a, s.b, s.bulge);
        if (t <= l || i + 1 == n)
            return detail::pointOnSeg(s.a, s.b, s.bulge, l > 0.0 ? std::min(1.0, std::max(0.0, t / l)) : 0.0);
        t -= l;
    }
    return p.v.empty() ? Point() : p.v.front().p;
}

// ---- The checks every case goes through (P20.1 to P20.4, G3).

struct Tally {
    long cases = 0;
    long partition = 0;      // P20.1 failures
    long middles = 0;        // P20.2 mismatches
    long sideBad = 0;        // G3: a far sample on the wrong side
    long sidesBad = 0;       // P20.3
    long locatorBad = 0;     // P20.4
    long selectBad = 0;      // P20.4 clipInside / clipOutside
    long independentBad = 0; // P20.7 pieces of a path depending on the other paths of the call
    long farSamples = 0;
    long nearSamples = 0;
    long pieces = 0;
    long boundaryPieces = 0;
};

Tally g_tally;

void validate(const Region& region, const Paths& paths, const char* what)
{
    ++g_tally.cases;
    const std::vector<ClipPiece> pieces = clipOpen(paths, region);
    // Each path is clipped with the tolerance of its own box and the region's.
    std::vector<double> pathEps;
    for (const Path& p : paths)
        pathEps.push_back(epsOf(region, Paths(1, p)));
    const Paths loops = region.paths();
    g_tally.pieces += static_cast<long>(pieces.size());

    // P20.1: partition, in order, contiguous, ends shared bit for bit.
    std::size_t k = 0;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const Path& src = paths[i];
        const double eps = pathEps[i];
        const double L = length(src);
        std::size_t first = k;
        while (k < pieces.size() && pieces[k].source == static_cast<int>(i))
            ++k;
        if (L == 0.0 || src.v.size() < 2) {
            if (k != first) {
                ++g_tally.partition;
                CHECK_MSG(false, std::string(what) + ": a path of no length has pieces");
            }
            continue;
        }
        if (k == first) {
            ++g_tally.partition;
            CHECK_MSG(false, std::string(what) + ": no piece for path " + std::to_string(i));
            continue;
        }
        bool ok = pieces[first].s0 == 0.0;
        ok = ok && std::fabs(pieces[k - 1].s1 - L) <= 1e-12 * L;
        ok = ok && detail::same(pieces[first].path.v.front().p, src.v.front().p);
        ok = ok && detail::same(pieces[k - 1].path.v.back().p, lastPoint(src));
        for (std::size_t j = first; j < k; ++j) {
            const ClipPiece& pc = pieces[j];
            ok = ok && pc.s1 > pc.s0 && !pc.path.closed && pc.path.v.size() >= 2;
            if (j > first) {
                ok = ok && sameBits(pieces[j - 1].s1, pc.s0);
                ok = ok && detail::same(pieces[j - 1].path.v.back().p, pc.path.v.front().p);
            }
            const double pl = pieceLength(pc.path);
            ok = ok && std::fabs(pl - (pc.s1 - pc.s0)) <= eps + 1e-12 * L;
            // On its source: points of the piece are on the source path.
            for (std::size_t s = 0; s + 1 < pc.path.v.size(); ++s)
                for (double t : {0.0, 0.25, 0.5, 0.75}) {
                    const Point q = refPointOn(pc.path, s, t);
                    GUARANTEE(gid("P20.1 piece point off its source path [eps]").c_str(),
                              static_cast<double>(refDistance(src, q)) / eps, 1.0 / 16.0);
                }
        }
        if (!ok) {
            ++g_tally.partition;
            CHECK_MSG(false, std::string(what) + ": pieces do not partition path " + std::to_string(i));
        }
        // G3: cut points within 4 eps of the boundary.
        for (std::size_t j = first; j + 1 < k; ++j) {
            const Point c = pieces[j].path.v.back().p;
            GUARANTEE(gid("G3 cut point to the boundary [eps]").c_str(),
                      static_cast<double>(refDistance(loops, c)) / eps, 4.0);
        }
    }
    CHECK(k == pieces.size());

    // P20.2 and G3: samples of every piece.
    for (const ClipPiece& pc : pieces) {
        const double eps = pathEps[static_cast<std::size_t>(pc.source)];
        if (pc.side == Side::Boundary)
            ++g_tally.boundaryPieces;
        const double pl = pieceLength(pc.path);
        const Point mid = piecePointAt(pc.path, 0.5 * pl);
        const Location loc = locate(region, mid, eps);
        bool agree = loc == Location::OnBoundary
                     || (loc == Location::Inside && pc.side == Side::Inside)
                     || (loc == Location::Outside && pc.side == Side::Outside);
        if (!agree && pc.side == Side::Boundary) {
            // locate decides within the rounding of one distance (G10, under eps / 16): a
            // Boundary piece along the boundary at eps (an overlap of the kernel, whose band is
            // eps) can have its middle located just off it. The middle must then be within
            // that rounding of eps by the oracle.
            const double dm = static_cast<double>(refDistance(loops, mid)) / eps;
            GUARANTEE(gid("P20.2 Boundary middle located off the boundary, to it [eps]").c_str(), dm, 1.0 + 1.0 / 16.0);
            agree = dm <= 1.0 + 1.0 / 16.0;
        }
        if (!agree) {
            ++g_tally.middles;
            CHECK_MSG(false, std::string(what) + ": middle of a " + sideName(pc.side)
                                 + " piece located elsewhere");
        }
        std::vector<double> ts;
        for (int u = 1; u < 8; ++u)
            ts.push_back(u / 8.0);
        for (int e = 4; e <= 24; ++e) {
            ts.push_back(std::ldexp(1.0, -e));
            ts.push_back(1.0 - std::ldexp(1.0, -e));
        }
        if (pc.side == Side::Boundary) {
            ts.push_back(0.0);
            ts.push_back(1.0);
        }
        for (std::size_t s = 0; s + 1 < pc.path.v.size(); ++s)
            for (const double t : ts) {
                const Point q = refPointOn(pc.path, s, t);
                const double d = static_cast<double>(refDistance(loops, q));
                if (pc.side == Side::Boundary) {
                    GUARANTEE(gid("G3 Boundary piece point to the boundary [eps]").c_str(), d / eps, 4.0);
                    continue;
                }
                if (!(d > 4.0 * eps)) {
                    ++g_tally.nearSamples;
                    continue;
                }
                ++g_tally.farSamples;
                const bool in = refWinding(loops, q) == 1;
                if (in != (pc.side == Side::Inside)) {
                    ++g_tally.sideBad;
                    char buf[200];
                    std::snprintf(buf, sizeof buf, "%s: %s piece has a point at %.3g eps on the other side",
                                  what, sideName(pc.side), d / eps);
                    CHECK_MSG(false, buf);
                }
            }
    }

    // P20.7: the pieces of a path in the call are those of the path alone, bit for bit, and
    // P20.3: the predicates of the path agree with its pieces in the call.
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const Path& p = paths[i];
        std::vector<ClipPiece> inCall;
        for (const ClipPiece& pc : pieces)
            if (pc.source == static_cast<int>(i)) {
                inCall.push_back(pc);
                inCall.back().source = 0;
            }
        if (!samePieces(clipOpen(Paths(1, p), region), inCall)) {
            ++g_tally.independentBad;
            CHECK_MSG(false, std::string(what) + ": the pieces of path " + std::to_string(i)
                                 + " depend on the other paths of the call");
        }
        PathSides want;
        for (const ClipPiece& pc : inCall) {
            want.inside = want.inside || pc.side == Side::Inside;
            want.outside = want.outside || pc.side == Side::Outside;
            want.boundary = want.boundary || pc.side == Side::Boundary;
        }
        const PathSides got = sides(p, region);
        bool ok = got.inside == want.inside && got.outside == want.outside
                  && got.boundary == want.boundary;
        ok = ok && within(p, region) == !want.outside;
        ok = ok && avoids(p, region) == !want.inside;
        ok = ok && crosses(p, region) == (want.inside && want.outside);
        if (!ok) {
            ++g_tally.sidesBad;
            CHECK_MSG(false, std::string(what) + ": sides disagree with the pieces");
        }
    }

    // P20.4: Locator forms and the selections.
    const Locator loc(region);
    bool same = samePieces(loc.clipOpen(paths), pieces);
    for (const Path& p : paths) {
        const PathSides a = loc.sides(p), b = sides(p, region);
        same = same && a.inside == b.inside && a.outside == b.outside && a.boundary == b.boundary;
        same = same && loc.within(p) == within(p, region) && loc.avoids(p) == avoids(p, region);
    }
    if (!same) {
        ++g_tally.locatorBad;
        CHECK_MSG(false, std::string(what) + ": Locator differs from the plain functions");
    }
    const Paths in = clipInside(paths, region), out = clipOutside(paths, region);
    std::size_t ni = 0, no = 0;
    bool sel = true;
    for (const ClipPiece& pc : pieces) {
        if (pc.side == Side::Outside)
            sel = sel && no < out.size() && samePath(out[no++], pc.path);
        else
            sel = sel && ni < in.size() && samePath(in[ni++], pc.path);
    }
    sel = sel && ni == in.size() && no == out.size();
    if (!sel) {
        ++g_tally.selectBad;
        CHECK_MSG(false, std::string(what) + ": clipInside / clipOutside are not the selections");
    }
}

// ---- C4.1 fixed cases.

struct Exp {
    Side   side;
    double s0, s1;
};

struct Fixed {
    std::string      name;
    Paths            loops;
    std::vector<int> parent;
    Path             path;
    std::vector<Exp> want;
};

Path arcPath(std::vector<Point> pts, std::vector<double> bulges, bool closed = false)
{
    Path p = closed ? genPolygon(pts) : genOpen(pts);
    for (std::size_t i = 0; i < bulges.size() && i < p.v.size(); ++i)
        p.v[i].bulge = bulges[i];
    return p;
}

std::vector<Fixed> fixedCases()
{
    std::vector<Fixed> f;
    const double r2 = std::sqrt(2.0);
    const Paths square{genRect(0, 0, 10, 10)};
    const std::vector<int> top{-1};
    f.push_back({"along an edge", square, top, genOpen({pt(-5, 0), pt(15, 0)}),
                 {{Side::Outside, 0, 5}, {Side::Boundary, 5, 15}, {Side::Outside, 15, 20}}});
    f.push_back({"inside one edge", square, top, genOpen({pt(2, 0), pt(5, 0)}),
                 {{Side::Boundary, 0, 3}}});
    f.push_back({"along two edges", square, top, genOpen({pt(-5, 0), pt(10, 0), pt(10, 15)}),
                 {{Side::Outside, 0, 5}, {Side::Boundary, 5, 25}, {Side::Outside, 25, 30}}});
    f.push_back({"through two vertices", square, top, genOpen({pt(-5, -5), pt(15, 15)}),
                 {{Side::Outside, 0, 5 * r2}, {Side::Inside, 5 * r2, 15 * r2},
                  {Side::Outside, 15 * r2, 20 * r2}}});
    f.push_back({"touching a corner", square, top, genOpen({pt(-5, 5), pt(5, -5)}),
                 {{Side::Outside, 0, 5 * r2}, {Side::Outside, 5 * r2, 10 * r2}}});
    f.push_back({"ending inside", square, top, genOpen({pt(-5, 5), pt(5, 5)}),
                 {{Side::Outside, 0, 5}, {Side::Inside, 5, 10}}});
    f.push_back({"starting on the boundary", square, top, genOpen({pt(0, 5), pt(5, 5)}),
                 {{Side::Inside, 0, 5}}});
    f.push_back({"ending on a vertex", square, top, genOpen({pt(5, 5), pt(10, 10)}),
                 {{Side::Inside, 0, 5 * r2}}});
    f.push_back({"inside, vertex on an edge", square, top, genOpen({pt(5, 5), pt(10, 5), pt(5, 8)}),
                 {{Side::Inside, 0, 5}, {Side::Inside, 5, 5 + std::sqrt(34.0)}}});
    const Paths disc{genCircle(pt(0, 0), 5)};
    f.push_back({"tangent to an arc", disc, top, genOpen({pt(-10, 5), pt(10, 5)}),
                 {{Side::Outside, 0, 10}, {Side::Outside, 10, 20}}});
    f.push_back({"chord of a circle", disc, top, genOpen({pt(-10, 3), pt(10, 3)}),
                 {{Side::Outside, 0, 6}, {Side::Inside, 6, 14}, {Side::Outside, 14, 20}}});
    const Paths plate{genCircle(pt(0, 0), 10), reversedCopy(genCircle(pt(0, 0), 5))};
    f.push_back({"tangent to a hole from inside", plate, {-1, 0}, genOpen({pt(-8, 5), pt(8, 5)}),
                 {{Side::Inside, 0, 8}, {Side::Inside, 8, 16}}});
    f.push_back({"along an arc of the region", disc, top,
                 arcPath({pt(10, 0), pt(5, 0), pt(-5, 0), pt(-10, 0)}, {0.0, 1.0, 0.0}),
                 {{Side::Outside, 0, 5}, {Side::Boundary, 5, 5 + 5 * kPi},
                  {Side::Outside, 5 + 5 * kPi, 10 + 5 * kPi}}});
    f.push_back({"closed path", square, top, genRect(5, 5, 15, 15),
                 {{Side::Inside, 0, 5}, {Side::Outside, 5, 35}, {Side::Inside, 35, 40}}});
    f.push_back({"arc over half a turn", disc, top,
                 arcPath({pt(10, 0), pt(5, -5)}, {std::tan(3.0 * kPi / 8.0)}),
                 {{Side::Outside, 0, 10 * kPi / 3}, {Side::Inside, 10 * kPi / 3, 20 * kPi / 3},
                  {Side::Outside, 20 * kPi / 3, 7.5 * kPi}}});
    const Paths ell{genPolygon({pt(0, 0), pt(20, 0), pt(20, 20), pt(10, 20), pt(10, 10), pt(0, 10)})};
    f.push_back({"level line along a step", ell, top, genOpen({pt(-5, 10), pt(25, 10)}),
                 {{Side::Outside, 0, 5}, {Side::Boundary, 5, 15}, {Side::Inside, 15, 25},
                  {Side::Outside, 25, 30}}});
    f.push_back({"empty region", Paths(), std::vector<int>(), genOpen({pt(-5, 5), pt(5, 5)}),
                 {{Side::Outside, 0, 10}}});
    f.push_back({"outside", square, top, genOpen({pt(-5, -5), pt(-1, 20), pt(30, 20)}),
                 {{Side::Outside, 0, std::sqrt(641.0) + 31}}});
    // C4.11 segments of no length: they have no pieces and change nothing around them.
    f.push_back({"zero-length segment inside", square, top, genOpen({pt(-5, 5), pt(2, 5), pt(2, 5), pt(8, 5)}),
                 {{Side::Outside, 0, 5}, {Side::Inside, 5, 13}}});
    f.push_back({"zero-length segment outside", square, top, genOpen({pt(-5, 5), pt(-2, 5), pt(-2, 5), pt(5, 5)}),
                 {{Side::Outside, 0, 5}, {Side::Inside, 5, 10}}});
    f.push_back({"zero-length segment at the crossing", square, top,
                 genOpen({pt(-5, 5), pt(0, 5), pt(0, 5), pt(5, 5)}),
                 {{Side::Outside, 0, 5}, {Side::Inside, 5, 10}}});
    f.push_back({"zero-length segment on an edge", square, top,
                 genOpen({pt(-5, 0), pt(5, 0), pt(5, 0), pt(15, 0)}),
                 {{Side::Outside, 0, 5}, {Side::Boundary, 5, 15}, {Side::Outside, 15, 20}}});
    f.push_back({"zero-length segment at a corner", square, top,
                 genOpen({pt(0, 0), pt(0, 0), pt(5, 5)}),
                 {{Side::Inside, 0, 5 * r2}}});
    f.push_back({"zero-length arc segment", square, top,
                 arcPath({pt(-5, 5), pt(2, 5), pt(2, 5), pt(8, 5)}, {0.0, 0.7, 0.0}),
                 {{Side::Outside, 0, 5}, {Side::Inside, 5, 13}}});
    f.push_back({"two zero-length segments at the crossing", square, top,
                 genOpen({pt(-5, 5), pt(10, 5), pt(10, 5), pt(10, 5), pt(15, 5)}),
                 {{Side::Outside, 0, 5}, {Side::Inside, 5, 15}, {Side::Outside, 15, 20}}});
    f.push_back({"closed path with a repeated vertex", square, top,
                 genPolygon({pt(5, 5), pt(15, 5), pt(15, 5), pt(15, 15), pt(5, 15)}),
                 {{Side::Inside, 0, 5}, {Side::Outside, 5, 35}, {Side::Inside, 35, 40}}});
    f.push_back({"only zero-length segments", square, top, genOpen({pt(3, 3), pt(3, 3), pt(3, 3)}), {}});
    f.push_back({"only zero-length segments on the boundary", square, top, genOpen({pt(0, 3), pt(0, 3)}), {}});
    return f;
}

void fixedCase(const Fixed& fc, int orient, int scale, long& bad, Point shift = Point())
{
    const double s = std::ldexp(1.0, scale);
    const Paths loops = moved(scalePow2(orient8(fc.loops, orient), scale), shift);
    const Region region = fc.loops.empty() ? Region() : regionOf(loops, fc.parent);
    const Path path = moved(scalePow2(orient8(fc.path, orient), scale), shift);
    const std::vector<ClipPiece> got = clipOpen(Paths(1, path), region);
    const double eps = epsOf(region, Paths(1, path));
    bool ok = got.size() == fc.want.size();
    double worst = 0.0;
    for (std::size_t i = 0; ok && i < got.size(); ++i) {
        ok = got[i].side == fc.want[i].side;
        const double e0 = std::fabs(got[i].s0 - fc.want[i].s0 * s) / eps;
        const double e1 = std::fabs(got[i].s1 - fc.want[i].s1 * s) / eps;
        worst = std::max(worst, std::max(e0, e1));
    }
    if (ok)
        GUARANTEE(gid("C4.1 fixed interval end vs closed form [eps]").c_str(), worst, 4.0);
    if (!ok) {
        ++bad;
        std::string msg = fc.name + " (orientation " + std::to_string(orient) + ", 2^"
                          + std::to_string(scale) + "):";
        for (const ClipPiece& p : got) {
            char buf[120];
            std::snprintf(buf, sizeof buf, " %s[%.6g, %.6g]", sideName(p.side), p.s0 / s, p.s1 / s);
            msg += buf;
        }
        CHECK_MSG(false, msg);
    }
    validate(region, Paths(1, path), fc.name.c_str());
}

void testFixed()
{
    long bad = 0;
    for (const Fixed& fc : fixedCases())
        for (int orient = 0; orient < 8; ++orient)
            for (int scale = -10; scale <= 10; ++scale)
                fixedCase(fc, orient, scale, bad);
    GUARANTEE(gid("C4.1 fixed cases failing").c_str(), static_cast<double>(bad), 0.0);
}

// ---- C4.2 level intervals.

struct LevelTally {
    long cases = 0, bad = 0;
};

// Expected intervals of a region made of circles (outer) and circular holes, by the closed
// form, in long double; the ends are measured against them.
void levelAgainst(const Region& r, double level, const std::vector<long double>& want,
                  const std::vector<std::pair<Point, double>>& circles, LevelTally& t,
                  const char* what)
{
    ++t.cases;
    const double eps = tolerance(r.bounds());
    const std::vector<Interval> got = levelIntervalsY(r, level);
    if (got.size() * 2 != want.size()) {
        ++t.bad;
        char buf[160];
        std::snprintf(buf, sizeof buf, "%s: level %.17g gives %zu intervals, want %zu", what, level,
                      got.size(), want.size() / 2);
        CHECK_MSG(false, buf);
        return;
    }
    for (std::size_t i = 0; i < got.size(); ++i)
        for (int e = 0; e < 2; ++e) {
            const double x = e == 0 ? got[i].lo : got[i].hi;
            const long double xs = want[2 * i + static_cast<std::size_t>(e)];
            // The circle this end lies on: the one whose closed form is nearest.
            long double best = 1e300L, sinPhi = 1.0L;
            for (const auto& c : circles) {
                const long double h = static_cast<long double>(level) - c.first.y;
                const long double rr = c.second;
                const long double dx = static_cast<long double>(x) - c.first.x;
                const long double d = std::fabs(std::sqrt(dx * dx + h * h) - rr);
                if (d < best) {
                    best = d;
                    sinPhi = std::sqrt(std::fabs((rr - h) * (rr + h))) / rr;
                }
            }
            GUARANTEE(gid("C4.2 level end distance from the arc [eps]").c_str(), static_cast<double>(best) / eps,
                      1.0 / 8.0);
            GUARANTEE(gid("C4.2 level end |x - x*| sin(phi) [eps]").c_str(),
                      static_cast<double>(std::fabs(static_cast<long double>(x) - xs) * sinPhi) / eps,
                      1.0 / 8.0);
        }
}

Paths swapped(const Paths& loops)
{
    Paths out = loops;
    for (Path& p : out)
        for (camclip::Vertex& v : p.v) {
            std::swap(v.p.x, v.p.y);
            v.bulge = -v.bulge;
        }
    return out;
}

void compareSwapped(const Paths& loops, const std::vector<int>& parent, double level, long& bad)
{
    const Region a = regionOf(loops, parent);
    const Region b = regionOf(swapped(loops), parent);
    const std::vector<Interval> ya = levelIntervalsY(a, level);
    const std::vector<Interval> xb = levelIntervalsX(b, level);
    const double eps = tolerance(a.bounds());
    bool ok = ya.size() == xb.size();
    double worst = 0.0;
    for (std::size_t i = 0; ok && i < ya.size(); ++i)
        worst = std::max(worst, std::max(std::fabs(ya[i].lo - xb[i].lo), std::fabs(ya[i].hi - xb[i].hi)) / eps);
    if (ok)
        GUARANTEE(gid("C4.2 levelIntervalsX on the mirror vs levelIntervalsY [eps]").c_str(), worst, 0.25);
    else {
        ++bad;
        CHECK_MSG(false, "levelIntervalsX on the mirror has another interval count");
    }
}

void testLevels(const Args& args)
{
    Rng rng(args.seed * 7919u + 3u);
    LevelTally t;
    long swapBad = 0;
    const int n = static_cast<int>(std::max(50L, args.count));
    for (int c = 0; c < n; ++c) {
        const int scale = rng.range(-10, 10);
        const double s = std::ldexp(1.0, scale);
        const Point centre = pt(rng.uniform(-50, 50) * s, rng.uniform(-50, 50) * s);
        const double R = rng.uniform(5, 40) * s;
        const double eps = tolerance(bounds(genCircle(centre, R)));
        // Stay 64 eps away from the tangent levels (there the kernel decides a touch, 4.4).
        double h = rng.uniform(-1, 1) * (R - 64 * eps);
        double level = centre.y + h;
        h = level - centre.y;               // exact by Sterbenz where it matters
        const long double w = std::sqrt(static_cast<long double>(R - h) * (R + static_cast<long double>(h)));
        {
            const Region disc = regionOf(Paths{genCircle(centre, R)}, {-1});
            levelAgainst(disc, level, {centre.x - w, centre.x + w}, {{centre, R}}, t, "disc");
            compareSwapped(Paths{genCircle(centre, R)}, {-1}, level, swapBad);
        }
        {
            const double r = R * rng.uniform(0.2, 0.8);
            const Paths loops{genCircle(centre, R), reversedCopy(genCircle(centre, r))};
            const Region ann = regionOf(loops, {-1, 0});
            if (std::fabs(h) < r - 64 * eps) {
                const long double v = std::sqrt(static_cast<long double>(r - h) * (r + static_cast<long double>(h)));
                levelAgainst(ann, level, {centre.x - w, centre.x - v, centre.x + v, centre.x + w},
                             {{centre, R}, {centre, r}}, t, "annulus");
            } else if (std::fabs(h) > r + 64 * eps) {
                levelAgainst(ann, level, {centre.x - w, centre.x + w}, {{centre, R}, {centre, r}}, t,
                             "annulus outside the hole");
            }
            compareSwapped(loops, {-1, 0}, level, swapBad);
        }
        {
            // A rounded rectangle, the level through its corner arcs.
            const double hx = R, hy = R * rng.uniform(0.5, 1.0), rc = hy * rng.uniform(0.3, 0.9);
            const Paths loops{genRoundedRect(centre, hx, hy, rc)};
            const Region rr = regionOf(loops, {-1});
            const double e2 = tolerance(rr.bounds());
            const double lc = (hy - rc) + rng.uniform(64 * e2 / s, rc - 64 * e2) ;
            const double lv = centre.y + lc;
            const long double hh = static_cast<long double>(lv) - centre.y - (hy - rc);
            if (hh > 64 * e2 && hh < rc - 64 * e2) {
                const long double u = std::sqrt((rc - hh) * (rc + hh));
                const Point cl = pt(centre.x - (hx - rc), centre.y + (hy - rc));
                const Point cr = pt(centre.x + (hx - rc), centre.y + (hy - rc));
                levelAgainst(rr, lv, {cl.x - u, cr.x + u}, {{cl, rc}, {cr, rc}}, t, "rounded rectangle");
            }
            compareSwapped(loops, {-1}, lv, swapBad);
        }
    }
    GUARANTEE(gid("C4.2 level intervals with the wrong count").c_str(), static_cast<double>(t.bad), 0.0);
    GUARANTEE(gid("C4.2 levelIntervalsX mirror mismatches").c_str(), static_cast<double>(swapBad), 0.0);

    // Fixed levels.
    const Region sq = regionOf(Paths{genRect(0, 0, 10, 10)}, {-1});
    std::vector<Interval> v = levelIntervalsY(sq, 0.0);
    CHECK(v.size() == 1 && v[0].lo == 0.0 && v[0].hi == 10.0);
    v = levelIntervalsY(sq, 10.0);
    CHECK(v.size() == 1 && v[0].lo == 0.0 && v[0].hi == 10.0);
    v = levelIntervalsX(sq, 10.0);
    CHECK(v.size() == 1 && v[0].lo == 0.0 && v[0].hi == 10.0);
    v = levelIntervalsY(sq, 5.0);
    CHECK(v.size() == 1 && v[0].lo == 0.0 && v[0].hi == 10.0);
    CHECK(levelIntervalsY(sq, 10.5).empty());
    CHECK(levelIntervalsY(sq, -1e-9).empty());
    CHECK(levelIntervalsY(sq, 5.0, 10.5).empty());
    CHECK(levelIntervalsY(sq, 5.0, 10.0).size() == 1);
    CHECK(levelIntervalsY(Region(), 0.0).empty());
    const Region ell = regionOf(Paths{genPolygon({pt(0, 0), pt(20, 0), pt(20, 20), pt(10, 20),
                                                  pt(10, 10), pt(0, 10)})}, {-1});
    v = levelIntervalsY(ell, 10.0);
    CHECK(v.size() == 1 && v[0].lo == 0.0 && v[0].hi == 20.0);
    v = levelIntervalsX(ell, 10.0);
    CHECK(v.size() == 1 && v[0].lo == 0.0 && v[0].hi == 20.0);
    const Region disc = regionOf(Paths{genCircle(pt(0, 0), 5)}, {-1});
    CHECK(levelIntervalsY(disc, 5.0).empty());               // a touch: no interval
    CHECK(levelIntervalsY(disc, -5.0).empty());
    v = levelIntervalsY(disc, 0.0);
    CHECK(v.size() == 1 && v[0].lo == -5.0 && v[0].hi == 5.0);   // the stored vertices
    v = levelIntervalsY(disc, 3.0);
    CHECK(v.size() == 1 && std::fabs(v[0].lo + 4.0) <= 1e-12 && std::fabs(v[0].hi - 4.0) <= 1e-12);
    // Two discs touching at a point: one interval through the touching point.
    const Region two = regionOf(Paths{genCircle(pt(-5, 0), 5), genCircle(pt(5, 0), 5)}, {-1, -1});
    v = levelIntervalsY(two, 0.0);
    CHECK(v.size() == 1 && v[0].lo == -10.0 && v[0].hi == 10.0);
    v = levelIntervalsY(two, 1.0);
    CHECK(v.size() == 2);
}

// ---- C4.3 power-of-two scaling.

Path scaledPath(const Path& p, int k)
{
    return scalePow2(p, k);
}

void testScaling(const Args& args)
{
    Rng rng(args.seed * 104729u + 11u);
    long bad = 0, cases = 0;
    for (int c = 0; c < 40; ++c) {
        const Paths loops = randomLoopWithHoles(rng, rng.range(3, 40), pt(0, 0), 20.0, 45.0, 0.4, 3);
        std::vector<int> parent(loops.size(), 0);
        parent[0] = -1;
        Paths paths;
        for (int i = 0; i < 3; ++i)
            paths.push_back(randomOpenPath(rng, rng.range(1, 8), Box{-60, -60, 60, 60}, 0.4, 2.0));
        const Region r0 = regionOf(loops, parent);
        const std::vector<ClipPiece> p0 = clipOpen(paths, r0);
        for (int k : {-40, -17, -3, 1, 9, 30, 40}) {
            ++cases;
            const Region rk = regionOf(scalePow2(loops, k), parent);
            Paths pk;
            for (const Path& p : paths)
                pk.push_back(scaledPath(p, k));
            const std::vector<ClipPiece> got = clipOpen(pk, rk);
            std::vector<ClipPiece> want = p0;
            for (ClipPiece& w : want) {
                w.s0 = std::ldexp(w.s0, k);
                w.s1 = std::ldexp(w.s1, k);
                w.path = scalePow2(w.path, k);
            }
            if (!samePieces(got, want))
                ++bad;
        }
    }
    CHECK(cases > 0);
    GUARANTEE(gid("C4.3 scaling by 2^k bit for bit mismatches").c_str(), static_cast<double>(bad), 0.0);
}

// ---- C4.4 boundsInWindow closed forms.

bool boxNear(const Box& a, double xmin, double ymin, double xmax, double ymax, double tol)
{
    return !a.empty() && std::fabs(a.xmin - xmin) <= tol && std::fabs(a.ymin - ymin) <= tol
           && std::fabs(a.xmax - xmax) <= tol && std::fabs(a.ymax - ymax) <= tol;
}

void testWindowFixed()
{
    const Region disc = regionOf(Paths{genCircle(pt(0, 0), 4)}, {-1});
    const double eps = 4 * tolerance(Box{-20, -20, 20, 20});
    CHECK(boxNear(boundsInWindow(disc, Box{0, -10, 10, 10}), 0, -4, 4, 4, eps));
    CHECK(boxNear(boundsInWindow(disc, Box{1, -10, 10, 10}), 1, -std::sqrt(15.0), 4, std::sqrt(15.0), eps));
    CHECK(boxNear(boundsInWindow(disc, Box{2, 0, 10, 10}), 2, 0, 4, std::sqrt(12.0), eps));
    CHECK(boxNear(boundsInWindow(disc, Box{-10, -10, 10, 10}), -4, -4, 4, 4, 0.0));
    CHECK(boxNear(boundsInWindow(disc, Box{-1, -1, 1, 1}), -1, -1, 1, 1, eps));
    CHECK(boundsInWindow(disc, Box{5, 5, 10, 10}).empty());
    CHECK(boundsInWindow(disc, Box{3, 3, 10, 10}).empty());     // the box meets, the disc does not
    CHECK(boundsInWindow(disc, Box{1, 1, 0, 0}).empty());       // an empty window
    CHECK(boundsInWindow(Region(), Box{-1, -1, 1, 1}).empty());
    // A window of no area meets no area of the region (P20: makeRegion of it is empty).
    CHECK(boundsInWindow(disc, Box{0, -10, 0, 10}).empty());     // no width
    CHECK(boundsInWindow(disc, Box{-10, 1, 10, 1}).empty());     // no height
    CHECK(boundsInWindow(disc, Box{1, 1, 1, 1}).empty());        // a point inside
    CHECK(boundsInWindow(disc, Box{4, 4, 4, 4}).empty());
    const Region plate = regionOf(Paths{genRect(0, 0, 10, 10), reversedCopy(genRect(3, 3, 7, 7))}, {-1, 0});
    CHECK(boxNear(boundsInWindow(plate, Box{4, 4, 6, 6}), 0, 0, -1, -1, 0.0) == false);
    CHECK(boundsInWindow(plate, Box{4, 4, 6, 6}).empty());       // inside the hole
    CHECK(boxNear(boundsInWindow(plate, Box{4, 2, 6, 6}), 4, 2, 6, 3, eps));
    CHECK(boxNear(boundsInWindow(plate, Box{-5, 4, 15, 6}), 0, 4, 10, 6, eps));
    CHECK(boxNear(boundsInWindow(plate, Box{5, -5, 15, 5}), 5, 0, 10, 5, eps));

    // Windows with infinite edges are proper sets: the plane, half-planes, quadrants, strips.
    // Each gives what the same window with its infinite edges at +/-1e308 gives, bit for bit.
    {
        const double inf = HUGE_VAL, big = 1e308;
        const Region sq = regionOf(Paths{genRect(0, 0, 10, 10)}, {-1});
        long badInf = 0;
        auto infCase = [&](const Region& r, const Box& w, bool empty, double x0, double y0, double x1,
                           double y1, double tol, const char* what) {
            const Box got = boundsInWindow(r, w);
            bool ok = empty ? got.empty() : boxNear(got, x0, y0, x1, y1, tol);
            const auto fin = [&](double v) { return v == inf ? big : (v == -inf ? -big : v); };
            const Box same = boundsInWindow(r, Box{fin(w.xmin), fin(w.ymin), fin(w.xmax), fin(w.ymax)});
            ok = ok && got.empty() == same.empty();
            if (ok && !got.empty())
                ok = sameBits(got.xmin, same.xmin) && sameBits(got.ymin, same.ymin)
                     && sameBits(got.xmax, same.xmax) && sameBits(got.ymax, same.ymax);
            if (!ok) {
                ++badInf;
                char buf[220];
                std::snprintf(buf, sizeof buf, "C4.4 infinite window, %s: got %.17g %.17g %.17g %.17g%s", what,
                              got.xmin, got.ymin, got.xmax, got.ymax, got.empty() ? " (empty)" : "");
                CHECK_MSG(false, buf);
            }
        };
        infCase(sq, Box{-inf, -inf, inf, inf}, false, 0, 0, 10, 10, 0.0, "the plane");
        infCase(sq, Box{5, -inf, inf, inf}, false, 5, 0, 10, 10, 0.0, "x >= 5");
        infCase(sq, Box{-inf, -inf, 5, inf}, false, 0, 0, 5, 10, 0.0, "x <= 5");
        infCase(sq, Box{-inf, 3, inf, 7}, false, 0, 3, 10, 7, 0.0, "a strip 3 <= y <= 7");
        infCase(sq, Box{-inf, -inf, 4, 6}, false, 0, 0, 4, 6, 0.0, "a quadrant");
        infCase(sq, Box{-inf, -inf, -inf, inf}, true, 0, 0, 0, 0, 0.0, "no width at -inf");
        infCase(sq, Box{inf, -inf, inf, inf}, true, 0, 0, 0, 0, 0.0, "no width at +inf");
        infCase(sq, Box{20, -inf, inf, inf}, true, 0, 0, 0, 0, 0.0, "a half-plane missing the region");
        infCase(sq, Box{10, -inf, inf, inf}, true, 0, 0, 0, 0, 0.0, "a half-plane touching an edge");
        infCase(disc, Box{0, -inf, inf, inf}, false, 0, -4, 4, 4, eps, "a disc, x >= 0");
        infCase(disc, Box{-inf, 2, inf, inf}, false, -std::sqrt(12.0), 2, std::sqrt(12.0), 4, eps, "a disc, y >= 2");
        const double nan = std::nan("");
        CHECK(boundsInWindow(sq, Box{nan, 0, 10, 10}).empty());
        CHECK(boundsInWindow(sq, Box{0, 0, 10, nan}).empty());
        GUARANTEE(gid("C4.4 windows with infinite edges failing").c_str(), static_cast<double>(badInf), 0.0);
    }

    // Edges on the window: only those with area behind them count.
    long bad = 0;
    auto expect = [&](const Box& got, bool empty, double xmin, double ymin, double xmax, double ymax,
                      double tol, const char* what) {
        const bool ok = empty ? got.empty() : boxNear(got, xmin, ymin, xmax, ymax, tol);
        if (!ok) {
            ++bad;
            char buf[200];
            std::snprintf(buf, sizeof buf, "C4.4 %s: got %.17g %.17g %.17g %.17g%s", what, got.xmin,
                          got.ymin, got.xmax, got.ymax, got.empty() ? " (empty)" : "");
            CHECK_MSG(false, buf);
        }
    };
    const Region ell = regionOf(Paths{genPolygon({pt(0, 0), pt(6, 0), pt(6, 18), pt(3, 18), pt(3, 6), pt(0, 6)})}, {-1});
    expect(boundsInWindow(ell, Box{0, 0, 3, 15}), false, 0, 0, 3, 6, 0.0, "step on the window edge");
    expect(boundsInWindow(ell, Box{0, 0, 4, 15}), false, 0, 0, 4, 15, 0.0, "window across the step");
    expect(boundsInWindow(ell, Box{3, 6, 6, 18}), false, 3, 6, 6, 18, 0.0, "window on the upright");
    expect(boundsInWindow(ell, Box{0, 6, 3, 18}), true, 0, 0, 0, 0, 0.0, "window in the notch");
    const Region tall = regionOf(Paths{genRect(0, 0, 6, 18)}, {-1});
    expect(boundsInWindow(tall, Box{0, 18, 3, 21}), true, 0, 0, 0, 0, 0.0, "touching along an edge from outside");
    expect(boundsInWindow(tall, Box{6, -5, 9, 30}), true, 0, 0, 0, 0, 0.0, "touching along a side from outside");
    expect(boundsInWindow(tall, Box{0, 0, 3, 18}), false, 0, 0, 3, 18, 0.0, "three edges on the window");
    expect(boundsInWindow(tall, Box{-1, 17, 7, 18}), false, 0, 17, 6, 18, 0.0, "a slice at the top");
    const Region diamond = regionOf(Paths{genPolygon({pt(0, -5), pt(5, 0), pt(0, 5), pt(-5, 0)})}, {-1});
    expect(boundsInWindow(diamond, Box{-10, 5, 10, 10}), true, 0, 0, 0, 0, 0.0, "touching a vertex");
    expect(boundsInWindow(diamond, Box{2.5, 2.5, 10, 10}), true, 0, 0, 0, 0, 0.0, "a corner on an edge");
    expect(boundsInWindow(diamond, Box{0, 5, 0, 5}), true, 0, 0, 0, 0, 0.0, "a point window on a vertex");
    expect(boundsInWindow(diamond, Box{-10, 4, 10, 10}), false, -1, 4, 1, 5, 4 * tolerance(Box{-10, -10, 10, 10}),
           "the tip of the diamond");

    // A huge window: the part of it far from the region does not cost accuracy.
    const Region disc5 = regionOf(Paths{genCircle(pt(0, 0), 5)}, {-1});
    const double eps5 = tolerance(disc5.bounds());
    double worst = 0.0;
    for (const double big : {1e2, 1e4, 1e8, 1e12, 1e100}) {
        const Box got = boundsInWindow(disc5, Box{-big, 0, big, big});
        expect(got, false, -5, 0, 5, 5, 4 * eps5, "a huge window");
        if (!got.empty())
            worst = std::max(worst, std::max(std::max(std::fabs(got.xmin + 5), std::fabs(got.ymin)),
                                             std::max(std::fabs(got.xmax - 5), std::fabs(got.ymax - 5)))
                                        / eps5);
        const Box low = boundsInWindow(disc5, Box{-big, -big, big, 2.5});
        expect(low, false, -5, -5, 5, 2.5, 4 * eps5, "a huge window below a level");
    }
    GUARANTEE(gid("C4.4 huge window box vs closed form [eps of the region]").c_str(), worst, 4.0);
    GUARANTEE(gid("C4.4 boundsInWindow closed forms failing").c_str(), static_cast<double>(bad), 0.0);
}

// ---- C4.5 passes near a vertex, short pieces.

void testNearPasses(Point shift = Point())
{
    const Region sq = regionOf(moved(Paths{genRect(0, 0, 10, 10)}, shift), {-1});
    const double eps = epsOf(sq, Paths{moved(genOpen({pt(-5, -5), pt(15, 15)}), shift)});
    for (double c : {-16.0, -8.0, -4.0, -2.0, -1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0}) {
        const double d = c * eps;
        const Path line = moved(genOpen({pt(-5 + d, 5), pt(5 + d, -5)}), shift);    // x + y = d
        validate(sq, Paths(1, line), "near a corner");
        const std::vector<ClipPiece> p = clipOpen(Paths(1, line), sq);
        // Far beyond the corner: two Outside pieces or one; inside by 8 eps or more, an
        // Inside piece in the middle.
        if (c >= 8.0)
            CHECK(p.size() == 3 && p[1].side == Side::Inside);
        if (c <= -8.0)
            CHECK(p.size() == 1 && p[0].side == Side::Outside);
        for (const ClipPiece& q : p)
            CHECK(q.side != Side::Boundary);
    }
    const Region disc = regionOf(moved(Paths{genCircle(pt(0, 0), 5)}, shift), {-1});
    for (double c : {-8.0, -1.0, -0.25, 0.0, 0.25, 1.0, 8.0}) {
        const double d = c * eps;
        validate(disc, Paths(1, moved(genOpen({pt(-5 + d, -5), pt(-5 + d, 5)}), shift)), "near a circle vertex");
        validate(disc, Paths(1, moved(genOpen({pt(-10, 3), pt(-4 - d, 3)}), shift)), "ending near an arc");
    }
    // Ends within eps / 4 of the boundary, a segment shorter than eps / 2 across it.
    validate(sq, Paths{moved(genOpen({pt(5, 5), pt(10 + 0.25 * eps, 5)}), shift)}, "ending just outside");
    validate(sq, Paths{moved(genOpen({pt(5, 5), pt(10 - 0.25 * eps, 5)}), shift)}, "ending just inside");
    validate(sq, Paths{moved(genOpen({pt(5, 5), pt(10 - 0.2 * eps, 5), pt(10 + 0.2 * eps, 5), pt(15, 5)}), shift)},
             "a short segment across the boundary");
    validate(sq, Paths{moved(genOpen({pt(10 - 0.2 * eps, 5), pt(10 + 0.2 * eps, 5)}), shift)}, "a path shorter than eps");
    const std::vector<ClipPiece> tiny = clipOpen(Paths{moved(genOpen({pt(10 - 0.2 * eps, 5), pt(10 + 0.2 * eps, 5)}), shift)}, sq);
    CHECK(tiny.size() == 1 && tiny[0].side == Side::Boundary);
    if (shift.x != 0.0 || shift.y != 0.0)
        return;
    // A point path and an empty path have no pieces.
    Path point;
    point.v.resize(1);
    CHECK(clipOpen(Paths{point, Path()}, sq).empty());
    CHECK(within(point, sq) && avoids(point, sq) && !crosses(point, sq));
    // Non-finite input has no pieces.
    Path bad = genOpen({pt(0, 0), pt(HUGE_VAL, 1)});
    CHECK(clipOpen(Paths{bad}, sq).empty());
    // A Locator made from paths answers as for no pieces.
    const Locator pathsLoc(Paths{genRect(0, 0, 10, 10)});
    CHECK(pathsLoc.clipOpen(Paths{genOpen({pt(-5, 5), pt(5, 5)})}).empty());
    // Tags travel with the pieces.
    Path tagged = genOpen({pt(-5, 5), pt(5, 5), pt(5, 15)});
    tagged.v[0].tag.path = 7;
    tagged.v[0].tag.seg = 0;
    tagged.v[1].tag.path = 7;
    tagged.v[1].tag.seg = 1;
    const std::vector<ClipPiece> tp = clipOpen(Paths{tagged}, sq);
    CHECK(tp.size() == 3);
    if (tp.size() == 3) {
        CHECK(tp[0].path.v[0].tag.seg == 0 && tp[1].path.v[0].tag.seg == 0);
        CHECK(tp[1].path.v.size() == 3 && tp[1].path.v[1].tag.seg == 1);
        CHECK(tp[2].path.v[0].tag.seg == 1 && tp[2].path.v[0].tag.path == 7);
        CHECK(tp[1].side == Side::Inside);
        // The untouched vertex keeps its coordinates and the segment its bulge.
        CHECK(detail::same(tp[1].path.v[1].p, pt(5, 5)));
    }
}

// ---- C4.7 runs at about eps from the boundary.

void testBands(Point shift = Point())
{
    for (int ri = 0; ri < 40; ++ri) {
        const double r = 3.0 + ri * 0.731;
        const double a0 = -1.0, a1 = 0.995;
        Path wedge = genPolygon({pt(0, 0), pt(r * std::cos(a0), r * std::sin(a0)), pt(r * std::cos(a1), r * std::sin(a1))});
        wedge.v[1].bulge = std::tan((a1 - a0) / 4);
        const Region region = regionOf(moved(Paths{wedge}, shift), {-1});
        const double eps = tolerance(region.bounds());
        const Region square = regionOf(moved(Paths{genRect(0, 0, r, r)}, shift), {-1});
        const double epsSq = tolerance(square.bounds());
        for (const double c : {0.5, 0.75, 0.9, 0.99, 0.999, 1.0, 1.001, 1.01, 1.1, 1.5, 2.0}) {
            for (const int sgn : {1, -1}) {
                const double rr = r + sgn * c * eps;
                Path arc = genOpen({pt(rr * std::cos(-0.5), rr * std::sin(-0.5)), pt(rr * std::cos(1.0), rr * std::sin(1.0))});
                arc.v[0].bulge = std::tan(1.5 / 4);
                validate(region, Paths{moved(arc, shift)}, "C4.7 concentric arc past the end of a region arc");
                validate(region, Paths{moved(reversedCopy(arc), shift)}, "C4.7 concentric arc past the end, reversed");
                const double y = -sgn * c * epsSq;
                validate(square, Paths{moved(genOpen({pt(0.25 * r, y), pt(1.5 * r, y)}), shift)},
                         "C4.7 line along an edge past its corner");
                validate(square, Paths{moved(genOpen({pt(0.25 * r, y), pt(r + c * epsSq, y), pt(r + c * epsSq, 0.5 * r)}), shift)},
                         "C4.7 path along two edges at c eps");
            }
        }
    }
}

// ---- C4.8 early exit of sides() and the predicates.

void testEarlyExit()
{
    const Region sq = regionOf(Paths{genRect(0, 0, 10, 10)}, {-1});
    // Outside then Inside, down to the bottom edge, along it (Boundary), then far outside.
    std::vector<Point> pts{pt(-5, 5), pt(5, 5), pt(5, 0), pt(8, 0), pt(8, -20)};
    for (int i = 0; i < 999; ++i)
        pts.push_back(pt(8 + (i % 2 == 0 ? 5.0 : 0.0), -21.0 - i));
    const Path longPath = genOpen(pts);
    const std::size_t segments = pts.size() - 1;
    detail::SegTable table;
    const Paths loops = sq.paths();
    table.build(loops);
    const detail::ClipFrame frame = detail::clipFrame(sq.bounds(), longPath, Options());
    const unsigned all = detail::kKindInside | detail::kKindOutside | detail::kKindBoundary;
    auto taken = [&](unsigned stopWhen, PathSides& got) {
        detail::ClipStats st;
        got = detail::pathKinds(table, false, longPath, frame, stopWhen, &st);
        return st.segmentsTaken;
    };
    PathSides whole, s3, sOut, sIn, sBoth;
    const long nWhole = taken(0u, whole);
    const long n3 = taken(all, s3);
    const long nOut = taken(detail::kKindOutside, sOut);
    const long nIn = taken(detail::kKindInside, sIn);
    const long nBoth = taken(detail::kKindInside | detail::kKindOutside, sBoth);
    CHECK(nWhole == static_cast<long>(segments));
    CHECK(whole.inside && whole.outside && whole.boundary);
    CHECK(s3.inside && s3.outside && s3.boundary);
    CHECK(sOut.outside && sIn.inside && sBoth.inside && sBoth.outside);
    std::printf("C4.8: %zu segments; taken for sides() %ld, within() %ld, avoids() %ld, crosses() %ld, whole %ld\n",
                segments, n3, nOut, nIn, nBoth, nWhole);
    GUARANTEE(gid("C4.8 segments taken by sides() of a path whose first 3 give every kind").c_str(), static_cast<double>(n3), 4.0);
    GUARANTEE(gid("C4.8 segments taken by within() of a path that leaves at once").c_str(), static_cast<double>(nOut), 1.0);
    GUARANTEE(gid("C4.8 segments taken by crosses() of a path that crosses at once").c_str(), static_cast<double>(nBoth), 2.0);
    // The public forms give the answers of the pieces.
    const PathSides pub = sides(longPath, sq);
    CHECK(pub.inside && pub.outside && pub.boundary);
    CHECK(!within(longPath, sq) && !avoids(longPath, sq) && crosses(longPath, sq));
    const Locator loc(sq);
    CHECK(!loc.within(longPath) && !loc.avoids(longPath));
    // A path that stays inside is taken whole, and within() holds.
    std::vector<Point> inner;
    for (int i = 0; i < 200; ++i)
        inner.push_back(pt(1 + (i % 2 == 0 ? 0.0 : 8.0), 1 + 8.0 * i / 199.0));
    const Path inPath = genOpen(inner);
    const detail::ClipFrame f2 = detail::clipFrame(sq.bounds(), inPath, Options());
    detail::ClipStats st;
    const PathSides k = detail::pathKinds(table, false, inPath, f2, detail::kKindOutside, &st);
    CHECK(k.inside && !k.outside && !k.boundary);
    CHECK(st.segmentsTaken == static_cast<long>(inner.size() - 1));
    CHECK(within(inPath, sq) && !avoids(inPath, sq) && loc.within(inPath));
}

// ---- P20 random.

Region randomRegion(Rng& rng, Paths& loopsOut)
{
    Paths loops;
    std::vector<int> parent;
    const Paths a = randomLoopWithHoles(rng, rng.range(3, 60), pt(0, 0), 20.0, 45.0, 0.4, 3);
    for (std::size_t i = 0; i < a.size(); ++i) {
        loops.push_back(a[i]);
        parent.push_back(i == 0 ? -1 : 0);
    }
    if (rng.coin(0.3)) {
        const Paths b = randomLoopWithHoles(rng, rng.range(3, 20), pt(80, -10), 8.0, 20.0, 0.6, 1);
        const int base = static_cast<int>(loops.size());
        for (std::size_t i = 0; i < b.size(); ++i) {
            loops.push_back(b[i]);
            parent.push_back(i == 0 ? -1 : base);
        }
    }
    loopsOut = loops;
    return regionOf(loops, parent);
}

Paths randomPaths(Rng& rng, const Paths& loops)
{
    Paths out;
    const Box box{-60, -60, 110, 60};
    out.push_back(randomOpenPath(rng, rng.range(1, 10), box, 0.4, 3.0));
    if (rng.coin())
        out.push_back(randomCrossingLoop(rng, rng.range(2, 8), box, 0.4, 2.0));
    // Through vertices of the region.
    {
        std::vector<Point> pts;
        pts.push_back(pt(rng.uniform(-60, 110), rng.uniform(-60, 60)));
        for (int i = 0; i < 3; ++i) {
            const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
            pts.push_back(l.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))].p);
        }
        pts.push_back(pt(rng.uniform(-60, 110), rng.uniform(-60, 60)));
        Path p = genOpen(pts);
        bool distinct = true;
        for (std::size_t i = 0; i + 1 < pts.size(); ++i)
            distinct = distinct && !detail::same(pts[i], pts[i + 1]);
        if (distinct)
            out.push_back(p);
    }
    // Along a run of the boundary, extended by lines at both ends; reversed half the time.
    {
        const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
        const std::size_t n = l.v.size();
        const std::size_t first = static_cast<std::size_t>(rng.range(0, static_cast<int>(n) - 1));
        const std::size_t count = static_cast<std::size_t>(rng.range(1, static_cast<int>(n) - 1));
        Path p;
        camclip::Vertex lead;
        lead.p = pt(rng.uniform(-60, 110), rng.uniform(-60, 60));
        p.v.push_back(lead);
        for (std::size_t j = 0; j <= count; ++j) {
            camclip::Vertex vx = l.v[(first + j) % n];
            if (j == count)
                vx.bulge = 0.0;
            p.v.push_back(vx);
        }
        camclip::Vertex tail;
        tail.p = pt(rng.uniform(-60, 110), rng.uniform(-60, 60));
        p.v.push_back(tail);
        bool distinct = true;
        for (std::size_t i = 0; i + 1 < p.v.size(); ++i)
            distinct = distinct && !detail::same(p.v[i].p, p.v[i + 1].p);
        if (distinct)
            out.push_back(rng.coin() ? reversedCopy(p) : p);
    }
    return out;
}

// P20.5: boundsInWindow against a sampling of the boundary of R n W.
struct WindowTally {
    long cases = 0;
};

// fine: probe for area behind a boundary point of R also at 4, 1 and 1/4 eps, not only at
// 16 eps. Far from the origin eps is up to a hundredth of the drawing, and parts of a random
// region (the tip of a spike) are only a few eps wide: a probe 16 eps away lands outside them
// and the sampling misses area that the result rightly has.
void windowCase(const Region& r, const Box& w, WindowTally& t, bool fine = false)
{
    ++t.cases;
    const Box got = boundsInWindow(r, w);
    const Paths loops = r.paths();
    const double eps = tolerance(Box{std::min(r.bounds().xmin, w.xmin), std::min(r.bounds().ymin, w.ymin),
                                     std::max(r.bounds().xmax, w.xmax), std::max(r.bounds().ymax, w.ymax)});
    // want: the samples the result must hold (within 4 eps). seen: those and the points of
    // the edges of W inside R nearer than 4 eps to its boundary. Every point of seen is in the
    // closure of the interior of R n W (a point of an edge of W in the interior of R has
    // interior points of both arbitrarily near it), so the result, the box of that closure,
    // holds seen to the rounding; it bounds the result from inside, which the boundary of R
    // cannot do alone where W is narrower than the probes.
    Box want, seen;
    double step = 0.0;
    auto take = [&](Point p) {
        detail::extendBox(want, p);
        detail::extendBox(seen, p);
    };
    auto inW = [&](Point p) { return p.x >= w.xmin && p.x <= w.xmax && p.y >= w.ymin && p.y <= w.ymax; };
    const int N = 400;
    // A point of the boundary of R counts if R n W has area behind it: the point 16 eps to its
    // left (loops have the interior on the left) is in W and inside R by the oracle.
    for (const Path& l : loops)
        for (std::size_t s = 0; s < refSegmentCount(l); ++s) {
            const camclip::Vertex& v0 = l.v[s];
            const camclip::Vertex& v1 = l.v[(s + 1) % l.v.size()];
            step = std::max(step, static_cast<double>(refLength(Path{std::vector<camclip::Vertex>{v0, v1}, false})) / N);
            for (int u = 0; u <= N; ++u) {
                const double t = u / static_cast<double>(N);
                const Point p = refPointOn(l, s, t);
                if (!inW(p))
                    continue;
                const Point tan = detail::tangentOnSeg(v0.p, v1.p, v0.bulge, t);
                const double tl = std::hypot(tan.x, tan.y);
                if (!(tl > 0.0))
                    continue;
                for (const double k : {16.0, 4.0, 1.0, 0.25}) {
                    if (k < 16.0 && !fine)
                        break;
                    const Point probe = pt(p.x - k * eps * tan.y / tl, p.y + k * eps * tan.x / tl);
                    if (inW(probe) && refWinding(loops, probe) == 1) {
                        take(p);
                        break;
                    }
                }
            }
        }
    const double ws = std::max(w.xmax - w.xmin, w.ymax - w.ymin) / N;
    step = std::max(step, ws);
    for (int u = 0; u <= N; ++u) {
        const double f = u / static_cast<double>(N);
        for (const Point p : {pt(w.xmin + f * (w.xmax - w.xmin), w.ymin), pt(w.xmin + f * (w.xmax - w.xmin), w.ymax),
                              pt(w.xmin, w.ymin + f * (w.ymax - w.ymin)), pt(w.xmax, w.ymin + f * (w.ymax - w.ymin))}) {
            if (refWinding(loops, p) != 1)
                continue;
            const double d = static_cast<double>(refDistance(loops, p));
            if (d > 4 * eps)
                take(p);
            else if (d > 0x1p-20 * eps)
                detail::extendBox(seen, p);
        }
    }
    if (seen.empty()) {
        // Nothing sampled: the result may still hold a sliver thinner than the step.
        if (!got.empty())
            GUARANTEE(gid("P20.5 window box beyond the samples [step + 4 eps]").c_str(),
                      std::max(got.xmax - got.xmin, got.ymax - got.ymin) / (step + 4 * eps), 1.0);
        return;
    }
    if (!want.empty()) {
        CHECK(!got.empty());
        if (got.empty())
            return;
        const double under = std::max(std::max(got.xmin - want.xmin, want.xmax - got.xmax),
                                      std::max(got.ymin - want.ymin, want.ymax - got.ymax));
        GUARANTEE(gid("P20.5 sampled box beyond the result [eps]").c_str(), under / eps, 4.0);
    }
    if (got.empty())
        return;
    const double over = std::max(std::max(seen.xmin - got.xmin, got.xmax - seen.xmax),
                                 std::max(seen.ymin - got.ymin, got.ymax - seen.ymax));
    GUARANTEE(gid("P20.5 window box beyond the samples [step + 4 eps]").c_str(), over / (step + 4 * eps), 1.0);
}

// P20.6: histogram polygons on the integer grid. Column i is [i, i + 1] x [0, h[i]], heights
// from 1 to 6; the hole, if any, is the cell [hx, hx + 1] x [1, 2] where all of it is inside
// (h >= 3 there and at its neighbours). The regularised intersection with an integer window is
// the union of the cells it shares with the window, so its box is exact.
void testHistograms(const Args& args)
{
    Rng rng(args.seed + 6);
    long cases = 0, bad = 0;
    for (int c = 0; c < 400; ++c) {
        const int n = rng.range(2, 7);
        std::vector<int> h(static_cast<std::size_t>(n));
        for (int& x : h)
            x = rng.range(1, 6);
        std::vector<Point> pts;
        pts.push_back(pt(0, 0));
        pts.push_back(pt(n, 0));
        for (int i = n - 1; i >= 0; --i) {
            const double hi = h[static_cast<std::size_t>(i)];
            if (pts.back().y != hi)
                pts.push_back(pt(i + 1, hi));
            if (i == 0 || h[static_cast<std::size_t>(i - 1)] != h[static_cast<std::size_t>(i)])
                pts.push_back(pt(i, hi));
        }
        if (detail::same(pts.back(), pts.front()))
            pts.pop_back();
        Paths loops{genPolygon(pts)};
        std::vector<int> parent{-1};
        int hx = -1;
        if (n >= 3 && rng.coin()) {
            const int x = rng.range(1, n - 2);
            if (h[static_cast<std::size_t>(x)] >= 3 && h[static_cast<std::size_t>(x - 1)] >= 3
                && h[static_cast<std::size_t>(x + 1)] >= 3) {
                hx = x;
                loops.push_back(reversedCopy(genRect(x, 1, x + 1, 2)));
                parent.push_back(0);
            }
        }
        // Cell (i, j) = [i, i + 1] x [j, j + 1] is in the region.
        auto cell = [&](int i, int j) {
            return i >= 0 && i < n && j >= 0 && j < h[static_cast<std::size_t>(i)] && !(i == hx && j == 1);
        };
        for (int w = 0; w < 12; ++w) {
            int x0 = rng.range(-1, n + 1), x1 = rng.range(-1, n + 1);
            int y0 = rng.range(-1, 7), y1 = rng.range(-1, 7);
            if (x0 > x1)
                std::swap(x0, x1);
            if (y0 > y1)
                std::swap(y0, y1);
            if (x0 == x1)
                ++x1;
            if (y0 == y1)
                ++y1;
            Box want;
            for (int i = x0; i < x1; ++i)
                for (int j = y0; j < y1; ++j)
                    if (cell(i, j)) {
                        detail::extendBox(want, pt(i, j));
                        detail::extendBox(want, pt(i + 1, j + 1));
                    }
            for (int orient = 0; orient < 8; ++orient) {
                ++cases;
                const Paths ol = orient8(loops, orient);
                const Region r = regionOf(ol, parent);
                const Point c0 = orient8(pt(x0, y0), orient), c1 = orient8(pt(x1, y1), orient);
                const Box win{std::min(c0.x, c1.x), std::min(c0.y, c1.y), std::max(c0.x, c1.x), std::max(c0.y, c1.y)};
                Box wo;
                if (!want.empty()) {
                    detail::extendBox(wo, orient8(pt(want.xmin, want.ymin), orient));
                    detail::extendBox(wo, orient8(pt(want.xmax, want.ymax), orient));
                }
                const double tol = 4 * tolerance(r.bounds());
                const Box got = boundsInWindow(r, win);
                const bool ok = wo.empty() ? got.empty() : boxNear(got, wo.xmin, wo.ymin, wo.xmax, wo.ymax, tol);
                if (!ok) {
                    ++bad;
                    if (bad <= 5) {
                        char buf[240];
                        std::snprintf(buf, sizeof buf,
                                      "P20.6 histogram case %d window %d orientation %d: got %g %g %g %g%s, want %g %g %g %g%s",
                                      c, w, orient, got.xmin, got.ymin, got.xmax, got.ymax, got.empty() ? " (empty)" : "",
                                      wo.xmin, wo.ymin, wo.xmax, wo.ymax, wo.empty() ? " (empty)" : "");
                        CHECK_MSG(false, buf);
                    }
                }
            }
        }
    }
    std::printf("P20.6: %ld histogram windows\n", cases);
    GUARANTEE(gid("P20.6 boundsInWindow on histograms differing from the exact box").c_str(), static_cast<double>(bad), 0.0);
}

void testRandom(const Args& args, std::vector<std::vector<ClipPiece>>* record)
{
    Rng rng(args.seed);
    WindowTally wt;
    const long n = args.count > 0 ? args.count : 300;
    for (long c = 0; c < n; ++c) {
        Rng cr = rng.fork(static_cast<std::uint64_t>(c));
        Paths loops;
        const Region base = randomRegion(cr, loops);
        const Paths paths = randomPaths(cr, loops);
        const int orient = cr.range(0, 7);
        const int scale = cr.range(-10, 10);
        const Paths ol = scalePow2(orient8(loops, orient), scale);
        Paths op = scalePow2(orient8(paths, orient), scale);
        std::vector<int> parent;
        for (const Contour& k : base.contours())
            parent.push_back(k.parent);
        // The loops of base are in the order; take them from there.
        const Region r = regionOf(scalePow2(orient8(base.paths(), orient), scale), parent);
        (void)ol;
        if (record) {
            record->push_back(clipOpen(op, r));
            continue;
        }
        validate(r, op, "random");
        const Box rb = r.bounds();
        for (int k = 0; k < 2; ++k) {
            const double x0 = cr.uniform(rb.xmin, rb.xmax), x1 = cr.uniform(rb.xmin, rb.xmax);
            const double y0 = cr.uniform(rb.ymin, rb.ymax), y1 = cr.uniform(rb.ymin, rb.ymax);
            windowCase(r, Box{std::min(x0, x1), std::min(y0, y1), std::max(x0, x1), std::max(y0, y1)}, wt);
        }
    }
    if (!record)
        CHECK(wt.cases > 0);
}

void testDeterminism(const Args& args)
{
    Args a = args;
    a.count = std::min(args.count > 0 ? args.count : 300L, 100L);
    std::vector<std::vector<ClipPiece>> one, two;
    testRandom(a, &one);
    testRandom(a, &two);
    long bad = 0;
    for (std::size_t i = 0; i < one.size(); ++i)
        if (!samePieces(one[i], two[i]))
            ++bad;
    CHECK(one.size() == two.size() && !one.empty());
    GUARANTEE(gid("P27 clipOpen run twice mismatches").c_str(), static_cast<double>(bad), 0.0);
}


// ---- C4.9 arcs above the radius cap and flat arcs (4.1, 4.2, 11.4), against an oracle in the
// chord frame of each segment.
//
// The oracle of tests/support places an arc by its centre and angles, which for a radius of
// 1e12 loses about R * 2^-64 = 5e-8 to rounding, many eps of a part of size 10. This one takes
// each segment in the frame of its chord: origin at the chord's middle, x along the chord, y
// to its left. There an arc of bulge b and half chord h is the circle through (-h, 0) and
// (h, 0) with its apex at (0, ya), ya = -b h, and its centre at (0, yc), yc = (ya^2 - h^2) /
// (2 ya). The distance from the circle is |x^2 - h^2 + y (y - 2 yc)| / (|q - C| + r), a
// difference of no two large and nearly equal terms; the point at angle a from (-h, 0) is
// (-h cos a + yc sin a, 2 yc sin^2(a / 2) - h sin a). Every term keeps its digits, however
// large the radius. Winding numbers are those of the polygon of the chords, plus or minus one
// inside the lens between a chord and its arc. Arcs of under half a turn only (|b| < 1).

typedef camclip::test::RealX Real;   // the x87 long double, or XD

struct ChordSeg {
    Real ax = 0, ay = 0, bx = 0, by = 0;
    Real mx = 0, my = 0, ux = 1, uy = 0, h = 0;
    Real bulge = 0, ya = 0, yc = 0;
};

ChordSeg chordSeg(Point a, Point b, double bulge)
{
    ChordSeg s;
    s.ax = a.x;
    s.ay = a.y;
    s.bx = b.x;
    s.by = b.y;
    const Real dx = s.bx - s.ax, dy = s.by - s.ay;
    const Real L = hypot(dx, dy);
    s.mx = 0.5L * (s.ax + s.bx);
    s.my = 0.5L * (s.ay + s.by);
    s.h = 0.5L * L;
    if (L > 0) {
        s.ux = dx / L;
        s.uy = dy / L;
    }
    if (bulge != 0.0 && L > 0) {
        CHECK_MSG(fabs(bulge) < 1.0, "C4.9 oracle: an arc of half a turn or more");
        s.bulge = bulge;
        s.ya = -s.bulge * s.h;
        s.yc = (s.ya * s.ya - s.h * s.h) / (2 * s.ya);
    }
    return s;
}

std::vector<ChordSeg> chordSegs(const Path& p)
{
    std::vector<ChordSeg> out;
    const std::size_t n = p.v.size();
    const std::size_t m = p.closed ? n : (n == 0 ? 0 : n - 1);
    for (std::size_t i = 0; i < m; ++i)
        out.push_back(chordSeg(p.v[i].p, p.v[(i + 1) % n].p, p.v[i].bulge));
    return out;
}

void chordLocal(const ChordSeg& s, Point q, Real& x, Real& y)
{
    const Real qx = static_cast<Real>(q.x) - s.mx, qy = static_cast<Real>(q.y) - s.my;
    x = qx * s.ux + qy * s.uy;
    y = qy * s.ux - qx * s.uy;
}

Real chordPower(const ChordSeg& s, Real x, Real y)
{
    return (x - s.h) * (x + s.h) + y * (y - 2 * s.yc);
}

Real chordDistance(const ChordSeg& s, Point q)
{
    if (s.h == 0)
        return hypot(static_cast<Real>(q.x) - s.ax, static_cast<Real>(q.y) - s.ay);
    Real x, y;
    chordLocal(s, q, x, y);
    if (s.bulge == 0) {
        const Real ex = fabs(x) - s.h;
        return ex <= 0 ? fabs(y) : hypot(ex, y);
    }
    const Real s1 = s.yc * (x + s.h) - s.h * y, s2 = s.yc * (s.h - x) - s.h * y;
    const bool wedge = s.yc > 0 ? (s1 >= 0 && s2 >= 0) : (s1 <= 0 && s2 <= 0);
    if (wedge) {
        const Real r = fabs(s.ya - s.yc);
        return fabs(chordPower(s, x, y)) / (hypot(x, y - s.yc) + r);
    }
    return std::min(hypot(x + s.h, y), hypot(x - s.h, y));
}

Point chordPointAt(const ChordSeg& s, double t)
{
    if (t <= 0.0)
        return pt(static_cast<double>(s.ax), static_cast<double>(s.ay));
    if (t >= 1.0)
        return pt(static_cast<double>(s.bx), static_cast<double>(s.by));
    Real x, y;
    if (s.bulge == 0) {
        x = -s.h + 2 * s.h * t;
        y = 0;
    } else {
        const Real a = 4 * atan(s.bulge) * t, sh = sin(0.5L * a);
        x = -s.h * cos(a) + s.yc * sin(a);
        y = 2 * s.yc * sh * sh - s.h * sin(a);
    }
    return pt(static_cast<double>(s.mx + x * s.ux - y * s.uy),
              static_cast<double>(s.my + x * s.uy + y * s.ux));
}

Real chordDistance(const std::vector<ChordSeg>& segs, Point q)
{
    Real best = std::numeric_limits<Real>::infinity();
    for (const ChordSeg& s : segs)
        best = std::min(best, chordDistance(s, q));
    return best;
}

// Winding number of the closed loops about q; doubtful when q is so near a chord of an arc
// that the polygon and the lens could disagree on its side.
int chordWinding(const std::vector<std::vector<ChordSeg>>& loops, Point q, bool& doubtful)
{
    int w = 0;
    doubtful = false;
    const Real qx = q.x, qy = q.y;
    for (const std::vector<ChordSeg>& loop : loops)
        for (const ChordSeg& s : loop) {
            if ((s.ay <= qy) != (s.by <= qy)) {
                const Real o = (s.bx - s.ax) * (qy - s.ay) - (s.by - s.ay) * (qx - s.ax);
                if (s.by > s.ay && o > 0)
                    ++w;
                else if (s.by < s.ay && o < 0)
                    --w;
            }
            if (s.bulge == 0)
                continue;
            Real x, y;
            chordLocal(s, q, x, y);
            if (!(fabs(x) < s.h))
                continue;
            if (fabs(y) <= 1e-12L * s.h)
                doubtful = true;
            if (y * s.ya > 0 && chordPower(s, x, y) < 0)
                w += s.bulge > 0 ? 1 : -1;
        }
    return w;
}

struct FlatTally {
    long cases = 0, aboveCap = 0, samples = 0, doubtful = 0;
    long partition = 0, sideBad = 0, sidesBad = 0, expectBad = 0;
};

// The checks of validate (P20.1, G3, P20.3) with the chord-frame oracle; expect: -1 none,
// 0 the path must have an Inside piece, 1 it must have no Inside piece, 2 it must have a
// Boundary piece of at least half its length.
void validateFlat(const Region& region, const Path& path, const char* what, int expect, FlatTally& ft)
{
    ++ft.cases;
    const std::vector<ClipPiece> pieces = clipOpen(Paths(1, path), region);
    const double eps = epsOf(region, Paths(1, path));
    std::vector<std::vector<ChordSeg>> loops;
    std::vector<ChordSeg> all;
    for (const Path& l : region.paths()) {
        loops.push_back(chordSegs(l));
        all.insert(all.end(), loops.back().begin(), loops.back().end());
    }
    const std::vector<ChordSeg> src = chordSegs(path);
    const double L = length(path);
    bool ok = !pieces.empty() && pieces.front().s0 == 0.0 && fabs(pieces.back().s1 - L) <= 1e-12 * L
              && detail::same(pieces.front().path.v.front().p, path.v.front().p)
              && detail::same(pieces.back().path.v.back().p, lastPoint(path));
    PathSides kinds;
    double boundaryLength = 0.0;
    for (std::size_t j = 0; j < pieces.size(); ++j) {
        const ClipPiece& pc = pieces[j];
        ok = ok && pc.source == 0 && pc.s1 > pc.s0 && pc.path.v.size() >= 2;
        if (j > 0) {
            ok = ok && sameBits(pieces[j - 1].s1, pc.s0)
                 && detail::same(pieces[j - 1].path.v.back().p, pc.path.v.front().p);
            GUARANTEE(gid("C4.9 cut point to the boundary [eps]").c_str(),
                      static_cast<double>(chordDistance(all, pc.path.v.front().p)) / eps, 4.0);
        }
        kinds.inside = kinds.inside || pc.side == Side::Inside;
        kinds.outside = kinds.outside || pc.side == Side::Outside;
        kinds.boundary = kinds.boundary || pc.side == Side::Boundary;
        if (pc.side == Side::Boundary)
            boundaryLength += pc.s1 - pc.s0;
        std::vector<double> ts;
        for (int u = 0; u <= 8; ++u)
            ts.push_back(u / 8.0);
        for (int e = 4; e <= 24; ++e) {
            ts.push_back(ldexp(1.0, -e));
            ts.push_back(1.0 - ldexp(1.0, -e));
        }
        const std::vector<ChordSeg> ps = chordSegs(pc.path);
        for (const ChordSeg& s : ps)
            for (const double t : ts) {
                const Point q = chordPointAt(s, t);
                ++ft.samples;
                GUARANTEE(gid("C4.9 piece point off its source path [eps]").c_str(),
                          static_cast<double>(chordDistance(src, q)) / eps, 1.0 / 16.0);
                const double d = static_cast<double>(chordDistance(all, q));
                if (pc.side == Side::Boundary) {
                    GUARANTEE(gid("C4.9 Boundary piece point to the boundary [eps]").c_str(), d / eps, 4.0);
                    continue;
                }
                if (!(d > 4.0 * eps) || t == 0.0 || t == 1.0)
                    continue;
                bool doubtful = false;
                const bool in = chordWinding(loops, q, doubtful) == 1;
                if (doubtful) {
                    ++ft.doubtful;
                    continue;
                }
                if (in != (pc.side == Side::Inside)) {
                    ++ft.sideBad;
                    char buf[220];
                    std::snprintf(buf, sizeof buf, "%s: %s piece has a point at %.3g eps on the other side",
                                  what, sideName(pc.side), d / eps);
                    CHECK_MSG(false, buf);
                }
            }
    }
    if (!ok) {
        ++ft.partition;
        CHECK_MSG(false, std::string(what) + ": pieces do not partition the path");
    }
    const PathSides got = sides(path, region);
    if (got.inside != kinds.inside || got.outside != kinds.outside || got.boundary != kinds.boundary
        || within(path, region) != !kinds.outside || avoids(path, region) != !kinds.inside) {
        ++ft.sidesBad;
        CHECK_MSG(false, std::string(what) + ": sides disagree with the pieces");
    }
    const bool met = expect < 0 || (expect == 0 && kinds.inside) || (expect == 1 && !kinds.inside)
                     || (expect == 2 && boundaryLength >= 0.5 * L);
    if (!met) {
        ++ft.expectBad;
        std::string msg = std::string(what) + ": not the expected kinds:";
        for (const ClipPiece& pc : pieces) {
            char buf[120];
            std::snprintf(buf, sizeof buf, " %s[%.9g, %.9g]", sideName(pc.side), pc.s0, pc.s1);
            msg += buf;
        }
        CHECK_MSG(false, msg);
    }
}

// The bulge of the minor arc of radius r on a chord of half length h.
double bulgeOf(double h, double r)
{
    return tan(0.5 * asin(h / r));
}

bool aboveCap(const Path& p, double eps)
{
    for (std::size_t i = 0; i + 1 < p.v.size() || (p.closed && i < p.v.size()); ++i) {
        const Point a = p.v[i].p, b = p.v[(i + 1) % p.v.size()].p;
        if (p.v[i].bulge != 0.0 && !detail::same(a, b)
            && !(detail::arcRadius(a, b, p.v[i].bulge) <= detail::radiusCap(eps)))
            return true;
    }
    return false;
}

void testFlatArcs(Point shift = Point())
{
    FlatTally ft;
    // The tolerance of every case below: the square [0, 10]^2 and paths over x in [-5, 15].
    // Far from the origin (shift) the box is moved; the shifts used keep every orientation of
    // it in one binade of x and y, so that eps is the same for all of them.
    const double eps = tolerance(Box{shift.x - 5, shift.y, shift.x + 15, shift.y + 10});
    const double rmax = detail::radiusCap(eps);
    const std::vector<double> radii{1e2, 1e4, 1e8, 1e12, 1e14, 1e16, 0.5 * rmax, rmax * (1 - 0x1p-30), rmax,
                                    rmax * (1 + 0x1p-30), 2 * rmax};
    const std::vector<int> offsets{-64, -16, -4, -1, 0, 1, 4, 16, 64};   // in eps / 4
    const Path square = genRect(0, 0, 10, 10);
    long epsDiffers = 0;     // cases whose own tolerance is not eps (the arcs as paths alone)
    // The kinds a line at y must give over a region whose top edge runs from 10 at its ends
    // to top at its apex: an Inside piece 8 eps below the lower of them, none 8 eps above the
    // higher.
    auto expectAt = [&](double y, double top) {
        return y < std::min(10.0, top) - 8 * eps ? 0 : (y > std::max(10.0, top) + 8 * eps ? 1 : -1);
    };
    auto run = [&](const Path& loop, const Path& path, const char* what, int expect) {
        for (int orient = 0; orient < 8; ++orient) {
            const Region r = regionOf(Paths{moved(orient8(loop, orient), shift)}, {-1});
            const Path p = moved(orient8(path, orient), shift);
            const double e = epsOf(r, Paths(1, p));
            if (e != eps)
                ++epsDiffers;
            if (aboveCap(p, e) || aboveCap(r.paths().front(), e))
                ++ft.aboveCap;
            validateFlat(r, p, what, expect, ft);
            validateFlat(r, reversedCopy(p), what, expect, ft);
        }
    };
    for (const double R : radii) {
        // Path arcs on a chord of 20 against the square, apex at 10 + c eps / 4 (below the
        // ends), and the same arcs through the middle of the square.
        const double b = bulgeOf(10.0, R), sag = b * 10.0;
        for (const int c : offsets) {
            const double apex = 10.0 + c * 0.25 * eps;
            Path p = genOpen({pt(-5, apex + sag), pt(15, apex + sag)});
            p.v[0].bulge = b;
            run(square, p, "C4.9 flat path arc at the top edge", c <= -32 ? 0 : (c >= 32 ? 1 : -1));
        }
        Path across = genOpen({pt(-5, 5 + sag), pt(15, 5 + sag)});
        across.v[0].bulge = b;
        run(square, across, "C4.9 flat path arc across", 0);

        // The square with its top edge an arc of radius R, bulging out and in; lines at its
        // apex level, a line across its apex, a shallow line through it, and the arc itself.
        const double rb = bulgeOf(5.0, R), rs = rb * 5.0;
        for (const int dir : {1, -1}) {
            Path loop = square;
            loop.v[2].bulge = dir * rb;              // the edge from (10, 10) to (0, 10)
            const double top = 10.0 + dir * rs;
            for (const int c : offsets) {
                const double y = top + c * 0.25 * eps;
                run(loop, genOpen({pt(-5, y), pt(15, y)}), "C4.9 line at the apex of a flat region arc",
                    y < top - 8 * eps ? 0 : expectAt(y, top));
            }
            run(loop, genOpen({pt(5, -5), pt(5, 15)}), "C4.9 line across a flat region arc", 0);
            run(loop, genOpen({pt(-5, 9), pt(15, 11)}), "C4.9 shallow line through a flat region arc", 0);
            Path along = genOpen({pt(12, 10), pt(10, 10), pt(0, 10), pt(-2, 10)});
            along.v[1].bulge = dir * rb;
            run(loop, along, "C4.9 the flat region arc as a path", 2);
        }
    }
    // An arc of radius 1e4 and sagitta 1e-3 (chord 2 sqrt(2 R s - s^2)), as a path at the top
    // edge and as a part of the top edge of the region.
    {
        const double R = 1e4, s = 1e-3, h = sqrt(2 * R * s - s * s), b = bulgeOf(h, R);
        for (const int c : offsets) {
            const double apex = 10.0 + c * 0.25 * eps;
            Path p = genOpen({pt(-5, apex + b * h), pt(5 - h, apex + b * h), pt(5 + h, apex + b * h), pt(15, apex + b * h)});
            p.v[1].bulge = b;
            run(square, p, "C4.9 sagitta 1e-3 path arc at the top edge", c <= -32 ? 0 : (c >= 32 ? 1 : -1));
        }
        for (const int dir : {1, -1}) {
            const Path loop = arcPath({pt(0, 0), pt(10, 0), pt(10, 10), pt(5 + h, 10), pt(5 - h, 10), pt(0, 10)},
                                      {0, 0, 0, dir * b, 0, 0}, true);
            for (const int c : offsets) {
                const double y = 10.0 + dir * b * h + c * 0.25 * eps;
                const double top = 10.0 + dir * b * h;
                run(loop, genOpen({pt(-5, y), pt(15, y)}), "C4.9 line at the apex of a sagitta 1e-3 region arc",
                    y < top - 8 * eps ? 0 : expectAt(y, top));
            }
            run(loop, genOpen({pt(5, -5), pt(5, 15)}), "C4.9 line across a sagitta 1e-3 region arc", 0);
            Path along = genOpen({pt(5 + h, 10), pt(5 - h, 10)});
            along.v[0].bulge = dir * b;
            run(loop, along, "C4.9 the sagitta 1e-3 region arc as a path", 2);
        }
    }
    std::printf("%sC4.9: %ld cases (%ld with an arc above the radius cap %.6g, %ld at another eps), %ld samples, "
                "%ld doubtful skipped\n",
                g_prefix.c_str(), ft.cases, ft.aboveCap, rmax, epsDiffers, ft.samples, ft.doubtful);
    CHECK(ft.aboveCap > 0 && ft.doubtful * 1000 < ft.samples);
    GUARANTEE(gid("C4.9 partition failures").c_str(), static_cast<double>(ft.partition), 0.0);
    GUARANTEE(gid("C4.9 far samples on the wrong side").c_str(), static_cast<double>(ft.sideBad), 0.0);
    GUARANTEE(gid("C4.9 sides disagreeing with the pieces").c_str(), static_cast<double>(ft.sidesBad), 0.0);
    GUARANTEE(gid("C4.9 cases without the expected kinds").c_str(), static_cast<double>(ft.expectBad), 0.0);
}

// ---- C4.10 the pieces of a path do not depend on the other paths of the call.

void testCallIndependence()
{
    const Region sq = regionOf(Paths{genRect(0, 0, 10, 10)}, {-1});
    long bad = 0;
    for (const double c : {-2.0, -1.5, -1.0, -0.5, 0.5, 1.0, 1.5, 2.0}) {
        const Path probe = genOpen({pt(2, 0), pt(8, 0)});
        const double e = epsOf(sq, Paths(1, probe));
        const Path a = genOpen({pt(2, c * e), pt(8, c * e)});
        for (const double far : {100.0, 1e4, 1e8}) {
            const Path stray = genOpen({pt(far, far), pt(far + 1, far)});
            const std::vector<ClipPiece> alone = clipOpen(Paths(1, a), sq);
            std::vector<ClipPiece> both = clipOpen(Paths{a, stray}, sq);
            both.erase(std::remove_if(both.begin(), both.end(), [](const ClipPiece& p) { return p.source != 0; }),
                       both.end());
            const Locator lc(sq);
            const PathSides s = lc.sides(a);
            std::vector<ClipPiece> viaLoc = lc.clipOpen(Paths{a, stray});
            viaLoc.erase(std::remove_if(viaLoc.begin(), viaLoc.end(), [](const ClipPiece& p) { return p.source != 0; }),
                         viaLoc.end());
            PathSides k;
            for (const ClipPiece& p : both) {
                k.inside = k.inside || p.side == Side::Inside;
                k.outside = k.outside || p.side == Side::Outside;
                k.boundary = k.boundary || p.side == Side::Boundary;
            }
            const bool ok = samePieces(alone, both) && samePieces(alone, viaLoc) && s.inside == k.inside
                            && s.outside == k.outside && s.boundary == k.boundary
                            && lc.within(a) == !k.outside;
            if (!ok) {
                ++bad;
                char buf[200];
                std::snprintf(buf, sizeof buf, "C4.10 line at %g eps with a path at %g: %zu pieces alone, %zu in the call (%s)",
                              c, far, alone.size(), both.size(), both.empty() ? "-" : sideName(both.front().side));
                CHECK_MSG(false, buf);
            }
        }
    }
    GUARANTEE(gid("C4.10 paths whose pieces change with another path in the call").c_str(), static_cast<double>(bad), 0.0);
}

Point farShift(int k, int dir, double size)
{
    // |x| above |y| in every direction, so that every orientation of a drawing of this size
    // stays in one binade of the largest coordinate (C4.9 and C4.12 take one eps for all).
    static const double dx[3] = {1.5, -1.5, 1.25};
    static const double dy[3] = {0.75, 1.125, -0.5};
    const double m = ldexp(size, k);
    return pt(dx[dir % 3] * m, dy[dir % 3] * m);
}

// ---- C4.12 subnormal bulges and radii beyond the doubles.
//
// A bulge that is subnormal, or tiny against a long chord, has a radius beyond the doubles.
// Such an arc is above every radius cap and is taken as chords, counted from the ratios of the
// arc. Every case must end, give a partition with G3 by the chord-frame oracle of C4.9,
// the kinds expected, and only a few kernel calls (the chords of such an arc are few: its
// sagitta is far below eps).

void tinyBulgeCase(const Region& region, const Path& path, const char* what, int expect, FlatTally& ft,
                   double& worstCalls)
{
    validateFlat(region, path, what, expect, ft);
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    const detail::ClipFrame frame = detail::clipFrame(region.bounds(), path, Options());
    std::vector<detail::ClipSpan> spans;
    detail::ClipStats st;
    detail::clipSpans(table, region.empty(), path, frame, spans, &st);
    worstCalls = std::max(worstCalls, static_cast<double>(st.contactCalls));
    GUARANTEE(gid("C4.12 kernel calls of a path of at most two segments against at most 4 edges").c_str(),
              static_cast<double>(st.contactCalls), 64.0);
    const std::vector<ClipPiece> all = clipOpen(Paths(1, path), region);
    const Paths in = clipInside(Paths(1, path), region), out = clipOutside(Paths(1, path), region);
    CHECK_MSG(in.size() + out.size() == all.size() && !all.empty(),
              std::string(what) + ": clipInside and clipOutside are not the selections");
}

void testTinyBulges(Point shift = Point())
{
    FlatTally ft;
    double worstCalls = 0.0;
    long cases = 0;
    const std::vector<double> tiny{4.9406564584124654e-324, -4.9406564584124654e-324, 1e-320, -1e-315,
                                   1e-310, 0.5 * 2.2250738585072014e-308, 2.2250738585072014e-308};
    auto run = [&](const Path& loop, const Path& path, const char* what, int expect) {
        for (int orient = 0; orient < 8; ++orient) {
            const Region r = regionOf(Paths{moved(orient8(loop, orient), shift)}, {-1});
            const Path p = moved(orient8(path, orient), shift);
            tinyBulgeCase(r, p, what, expect, ft, worstCalls);
            tinyBulgeCase(r, reversedCopy(p), what, expect, ft, worstCalls);
            cases += 2;
        }
    };
    const Path square = genRect(0, 0, 10, 10);
    const double eps = tolerance(Box{shift.x - 5, shift.y - 5, shift.x + 15, shift.y + 20});
    for (const double b : tiny) {
        Path across = genOpen({pt(-5, 5), pt(15, 5)});
        across.v[0].bulge = b;
        run(square, across, "C4.12 subnormal bulge across", 0);
        Path along = genOpen({pt(-2, 0), pt(12, 0)});
        along.v[0].bulge = b;
        run(square, along, "C4.12 subnormal bulge along an edge", 2);
        Path above = genOpen({pt(-5, 20), pt(15, 20)});
        above.v[0].bulge = b;
        run(square, above, "C4.12 subnormal bulge outside", 1);
        Path bend = genOpen({pt(-5, 5), pt(5, 5), pt(5, 15)});
        bend.v[0].bulge = b;
        bend.v[1].bulge = -b;
        run(square, bend, "C4.12 subnormal bulges, two segments", 0);
        // The region's top edge with the subnormal bulge.
        Path loop = square;
        loop.v[2].bulge = b;
        run(loop, genOpen({pt(5, -5), pt(5, 15)}), "C4.12 line across a subnormal region arc", 0);
        run(loop, genOpen({pt(-2, 10), pt(12, 10)}), "C4.12 line along a subnormal region arc", 2);
        run(loop, genOpen({pt(-5, 10 + 16 * eps), pt(15, 10 + 16 * eps)}), "C4.12 line above a subnormal region arc", 1);
        run(loop, genOpen({pt(-5, 10 - 16 * eps), pt(15, 10 - 16 * eps)}), "C4.12 line below a subnormal region arc", 0);
    }
    // Radii beyond the doubles from a normal bulge on a long chord: c / (4 |b|) > DBL_MAX.
    if (shift.x == 0.0 && shift.y == 0.0) {
        for (const double L : {1e9, 1e12, 1e100, 1e300}) {
            for (const double b : {1e-300, -1e-300, 1e-200, 1e-250}) {
                if (!(0.25 * 2.0 * L / fabs(b) > 1.7976931348623157e308))
                    continue;
                // Outside the input domain: the arc's box reaches beyond 2^250. Refused:
                // no piece, sides all false, every predicate false.
                const Path big = genRect(0, 0, L, L);
                Path across = genOpen({pt(-0.5 * L, 0.5 * L), pt(1.5 * L, 0.5 * L)});
                across.v[0].bulge = b;
                Path along = genOpen({pt(-0.2 * L, 0), pt(1.2 * L, 0)});
                along.v[0].bulge = b;
                Path loop = big;
                loop.v[2].bulge = b;
                const Region rBig = regionOf(Paths{big}, {-1}), rLoop = regionOf(Paths{loop}, {-1});
                auto refused = [&](const Region& r, const Path& q, const char* what) {
                    const PathSides sd = sides(q, r);
                    const bool ok = !inDomain(r) || !inDomain(q);
                    CHECK_MSG(ok && clipOpen(Paths(1, q), r).empty() && !sd.inside && !sd.outside && !sd.boundary &&
                                  !within(q, r) && !avoids(q, r) && !crosses(q, r),
                              what);
                    ++cases;
                };
                // A flat arc whose radius is beyond the doubles lies within its sagitta of its
                // chord: inside the domain wherever the chord is (L up to 1e12 here), checked
                // as before; beyond (L of 1e100 and 1e300) refused.
                const Path acrossLine = genOpen({pt(0.5 * L, -0.5 * L), pt(0.5 * L, 1.5 * L)});
                const Path alongLine = genOpen({pt(-0.2 * L, L), pt(1.2 * L, L)});
                if (inDomain(rBig) && inDomain(across) && inDomain(along)) {
                    run(big, across, "C4.12 radius beyond the doubles across", 0);
                    run(big, along, "C4.12 radius beyond the doubles along an edge", 2);
                } else {
                    refused(rBig, across, "C4.12 radius beyond the doubles across: refused");
                    refused(rBig, along, "C4.12 radius beyond the doubles along an edge: refused");
                }
                if (inDomain(rLoop) && inDomain(acrossLine) && inDomain(alongLine)) {
                    run(loop, acrossLine, "C4.12 line across a region arc of radius beyond the doubles", 0);
                    run(loop, alongLine, "C4.12 line along a region arc of radius beyond the doubles", 2);
                } else {
                    refused(rLoop, acrossLine, "C4.12 line across a region arc of radius beyond the doubles: refused");
                    refused(rLoop, alongLine, "C4.12 line along a region arc of radius beyond the doubles: refused");
                }
            }
        }
    }
    std::printf("%sC4.12: %ld cases, %ld samples, %ld doubtful skipped, at most %.0f kernel calls\n",
                g_prefix.c_str(), cases, ft.samples, ft.doubtful, worstCalls);
    CHECK(ft.samples > 0 && ft.doubtful * 1000 < ft.samples);
    GUARANTEE(gid("C4.12 partition failures").c_str(), static_cast<double>(ft.partition), 0.0);
    GUARANTEE(gid("C4.12 far samples on the wrong side").c_str(), static_cast<double>(ft.sideBad), 0.0);
    GUARANTEE(gid("C4.12 sides disagreeing with the pieces").c_str(), static_cast<double>(ft.sidesBad), 0.0);
    GUARANTEE(gid("C4.12 cases without the expected kinds").c_str(), static_cast<double>(ft.expectBad), 0.0);
}

// ---- C4.13 pieces of arcs near a full turn.
//
// An arc of radius R from the angle delta / 2 round to -delta / 2 (a gap of delta), starting in
// a small hole of the region (and in the second form also ending in it), so that it is cut
// near its start (and its end): one piece of nearly a full turn. Every piece must lie on its
// source arc (P20.1, dense here), and the pieces must add up to its length. The INFO line gives
// what a single arc with the bulge of its fraction would be.

void testNearFullArcs(int farK = -1, int dir = 0)
{
    double worst = 0.0, worstSum = 0.0, worstSingle = 0.0;
    long cases = 0, nearFull = 0, skipped = 0;
    for (const double R : {1.0, 10.0, 1000.0}) {
        // Near the origin, or moved 2^farK times the size of the drawing (4 R).
        const Point shift = farK < 0 ? Point() : farShift(farK, dir, 4.0 * R);
        const double eps = tolerance(Box{shift.x - 2 * R, shift.y - 2 * R, shift.x + 2 * R, shift.y + 2 * R});
        for (const double delta : {1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-13})
            for (const double hyRel : {1e-1, 1e-3, 1e-5, 1e-7})
                for (int form = 0; form < 2; ++form) {
                    const double hy = hyRel * R;
                    if (!(R * delta < hy) || !(hy >= 64 * eps)) {
                        ++skipped;
                        continue;
                    }
                    const Paths loops{genRect(-2 * R, -2 * R, 2 * R, 2 * R),
                                      reversedCopy(genRect(0.99 * R, form == 0 ? 0.0 : -hy, 1.01 * R, hy))};
                    Path arc = genOpen({pt(R * cos(0.5 * delta), R * sin(0.5 * delta)),
                                        pt(R * cos(0.5 * delta), -R * sin(0.5 * delta))});
                    arc.v[0].bulge = 1.0 / tan(0.25 * delta);
                    for (int orient = 0; orient < 8; ++orient)
                        for (int rev = 0; rev < 2; ++rev) {
                            ++cases;
                            const Region r = regionOf(moved(orient8(loops, orient), shift), {-1, 0});
                            Path src = moved(orient8(arc, orient), shift);
                            if (rev)
                                src = reversedCopy(src);
                            validate(r, Paths(1, src), "C4.13 piece of an arc near a full turn");
                            const double e = epsOf(r, Paths(1, src));
                            const std::vector<ClipPiece> pieces = clipOpen(Paths(1, src), r);
                            const double L = length(src);
                            double sum = 0.0;
                            long placed = 0;     // vertices of the pieces placed on the source
                            for (const ClipPiece& pc : pieces) {
                                sum += length(pc.path);
                                placed += static_cast<long>(pc.path.v.size()) - 1;
                                for (std::size_t s = 0; s + 1 < pc.path.v.size(); ++s)
                                    for (int k = 1; k < 256; ++k) {
                                        const Point q = refPointOn(pc.path, s, k / 256.0);
                                        worst = std::max(worst, static_cast<double>(refDistance(src, q)) / e);
                                    }
                                if ((pc.s1 - pc.s0) > 0.75 * L && pc.s0 > 0.0)
                                    ++nearFull;
                                // A single arc with the bulge of the fraction, for comparison.
                                if (pc.s0 > 0.0 || pc.s1 < L) {
                                    Path single = genOpen({pc.path.v.front().p, pc.path.v.back().p});
                                    single.v[0].bulge = detail::partBulge(src.v[0].bulge, (pc.s1 - pc.s0) / L);
                                    for (int k = 1; k < 256; ++k) {
                                        const Point q = refPointOn(single, 0, k / 256.0);
                                        worstSingle = std::max(worstSingle, static_cast<double>(refDistance(src, q)) / e);
                                    }
                                }
                            }
                            // Every placed point is within eps / 16 of its place on the source (9.2;
                            // P20.1), and it ends at most two parts of at most half a turn, whose
                            // length is at most pi / 2 times its chord: so it moves the sum by at
                            // most pi eps / 16. The source's ends are its own (placed - 1 points
                            // are placed: the shared ends once, the last end not).
                            placed -= 1;
                            if (placed > 0)
                                worstSum = std::max(worstSum, fabs(sum - L) / (e * 3.141592653589793 / 16.0 *
                                                                                     static_cast<double>(placed)));
                        }
                }
    }
    std::printf("%sC4.13: %ld cases (%ld pieces of more than three quarters of a turn cut from their source, "
                "%ld configurations skipped: hole under 64 eps), INFO a single arc of the fraction: %.3g eps "
                "off its source\n",
                g_prefix.c_str(), cases, nearFull, skipped, worstSingle);
    if (farK < 0)
        CHECK(nearFull > 0);
    if (cases > 0) {
        GUARANTEE(gid("C4.13 piece of an arc near a full turn off its source [eps]").c_str(), worst, 1.0 / 16.0);
        GUARANTEE(gid("C4.13 lengths of the pieces vs the source [pi eps / 16 per placed point]").c_str(), worstSum, 1.0);
    }
}

// ---- C4.13 (second form) arcs near a full turn cut in the middle of their sweep.
//
// An arc of radius R about c from the angle a0, sweep +-(2 pi - delta), against the rectangle
// [0.3 R, 2.1 R] x [-1.7 R, 1.3 R] about c, which it enters and leaves far from both its ends
// (at the angles +-acos 0.3). There the circle that a rounding of the arc's ends turns has
// moved the most: cuts made from the rounded ends could be up to 1,666 eps from the boundary.
// The reported case is run as given. Every cut point within 4 eps of the boundary (G3, by
// the oracle), every piece on its source within eps / 16, and validate (P20.1 to P20.7, G3).
// Far out the gaps leave the arc a chord of far below eps; no case is skipped.

void nearFullMidCase(const Region& r, const Path& src, double& worstCut, double& worstOff, long& cases)
{
    ++cases;
    validate(r, Paths(1, src), "C4.13 arc near a full turn cut mid-sweep");
    const double e = epsOf(r, Paths(1, src));
    const Paths loops = r.paths();
    const std::vector<ClipPiece> pieces = clipOpen(Paths(1, src), r);
    for (std::size_t i = 0; i < pieces.size(); ++i) {
        const ClipPiece& pc = pieces[i];
        if (i + 1 < pieces.size()) {
            const double d = static_cast<double>(refDistance(loops, pc.path.v.back().p)) / e;
            worstCut = std::max(worstCut, d);
            GUARANTEE(gid("C4.13 mid-sweep cut point to the boundary [eps]").c_str(), d, 4.0);
        }
        for (std::size_t s = 0; s + 1 < pc.path.v.size(); ++s)
            for (int k = 1; k < 64; ++k) {
                const Point q = refPointOn(pc.path, s, k / 64.0);
                worstOff = std::max(worstOff, static_cast<double>(refDistance(src, q)) / e);
            }
    }
}

void testNearFullMidSweep(int farK = -1, int dir = 0)
{
    double worstCut = 0.0, worstOff = 0.0;
    long cases = 0;
    const std::vector<int> orients = farK < 0 ? std::vector<int>{0, 1, 2, 3, 4, 5, 6, 7}
                                              : std::vector<int>{0, 3, 5};
    for (const double R : {1.0, 10.0, 1000.0}) {
        const Point shift = farK < 0 ? Point() : farShift(farK, dir, 4.0 * R);
        for (const double a0 : {2.6614, 4.4})
            for (const double delta : {1e-2, 1e-4, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-13})
                for (const double sign : {-1.0, 1.0}) {
                    const double sweep = sign * (2.0 * kPi - delta);
                    Path arc = genOpen({pt(R * cos(a0), R * sin(a0)),
                                        pt(R * cos(a0 + sweep), R * sin(a0 + sweep))});
                    arc.v[0].bulge = tan(0.25 * sweep);
                    const Paths loops{genRect(0.3 * R, -1.7 * R, 2.1 * R, 1.3 * R)};
                    for (const int orient : orients)
                        for (int rev = 0; rev < 2; ++rev) {
                            const Region r = regionOf(moved(orient8(loops, orient), shift), {-1});
                            Path src = moved(orient8(arc, orient), shift);
                            if (rev)
                                src = reversedCopy(src);
                            if (detail::same(src.v[0].p, src.v[1].p))
                                continue;
                            nearFullMidCase(r, src, worstCut, worstOff, cases);
                        }
                }
    }
    if (farK < 0) {
        // The reported case: a chord of 15.6 eps, where a cut from the rounded ends is 11.9 eps off.
        Path src = genOpen({pt(-0.88477515521448713, 0.43592562078031466),
                            pt(-0.88477516026812297, 0.43592560715582579)});
        src.v[0].bulge = -275263143.02562702;
        const Path loop = genPolygon({pt(-1.5387472007742522, 1.2444858671269894),
                                     pt(-0.20383528047421601, -0.098304204810869766),
                                     pt(0.4227763091840806, -1.0504996913790472),
                                     pt(2.0524467465725142, 0.088155690538419929),
                                     pt(0.24968005247146594, 0.69407557282481047)});
        for (int orient = 0; orient < 8; ++orient)
            for (int rev = 0; rev < 2; ++rev) {
                const Region r = regionOf(Paths{orient8(loop, orient)}, {-1});
                Path p = orient8(src, orient);
                if (rev)
                    p = reversedCopy(p);
                nearFullMidCase(r, p, worstCut, worstOff, cases);
            }
    }
    std::printf("%sC4.13 mid-sweep: %ld cases, cut points worst %.3g eps from the boundary, pieces worst %.3g eps "
                "off their source\n",
                g_prefix.c_str(), cases, worstCut, worstOff);
    CHECK(cases > 0);
    GUARANTEE(gid("C4.13 mid-sweep piece off its source [eps]").c_str(), worstOff, 1.0 / 16.0);
}

// ---- C4.14 the checks on drawings moved far from the origin.
//
// Every drawing of C4.1, C4.5, C4.7, C4.9, C4.12 and C4.13, the random corpus of P20 with the
// windows of P20.5, the level intervals of C4.2 and the scaling of C4.3, moved 2^20 to 2^40
// times its size from the origin: there eps is 32 ulp(X) (options.h), and every check holds
// at that eps. The guarantees are reported with the prefix "C4.14 far: ".

void testFar(const Args& args)
{
    const Tally nearTally = g_tally;
    g_tally = Tally();
    g_prefix = "C4.14 far: ";
    const std::vector<int> ks{20, 24, 28, 32, 36, 40};

    // C4.1 fixed cases (closed-form intervals and validate), at scales 2^-10, 1, 2^10.
    long bad = 0;
    const std::vector<Fixed> fixed = fixedCases();
    for (std::size_t ki = 0; ki < ks.size(); ++ki)
        for (const int scale : {-10, 0, 10})
            for (const Fixed& fc : fixed)
                for (int orient = 0; orient < 8; ++orient)
                    fixedCase(fc, orient, scale, bad, farShift(ks[ki] + scale, static_cast<int>(ki), 20.0));
    GUARANTEE(gid("C4.1 fixed cases failing").c_str(), static_cast<double>(bad), 0.0);

    for (std::size_t ki = 0; ki < ks.size(); ++ki) {
        testNearPasses(farShift(ks[ki], static_cast<int>(ki), 20.0));
        testNearPasses(farShift(ks[ki], static_cast<int>(ki) + 1, 20.0));
        testTinyBulges(farShift(ks[ki], static_cast<int>(ki), 25.0));
        testNearFullArcs(ks[ki], static_cast<int>(ki));
        testNearFullMidSweep(ks[ki], static_cast<int>(ki));
    }
    for (const int k : {20, 30, 40}) {
        testBands(farShift(k, k / 10, 64.0));
        testFlatArcs(farShift(k, k / 10, 20.0));
    }

    // C4.2 level intervals of discs and annuli moved 2^20 to 2^40 times their size (2 R). There
    // eps is up to about R / 40, so the levels stay 8 eps (not 64) from the tangent levels.
    {
        Rng rng(args.seed * 15485863u + 5u);
        LevelTally t;
        long swapBad = 0;
        for (int c = 0; c < 120; ++c) {
            const int k = rng.range(20, 40);
            const double R = rng.uniform(5, 40);
            const Point shift = farShift(k, c, 2.0 * R);
            const Point centre = pt(shift.x + rng.uniform(-R, R), shift.y + rng.uniform(-R, R));
            const double eps = tolerance(bounds(genCircle(centre, R)));
            CHECK(R > 32 * eps);
            double h = rng.uniform(-1, 1) * (R - 8 * eps);
            const double level = centre.y + h;
            h = level - centre.y;
            const long double w = sqrt(static_cast<long double>(R - h) * (R + static_cast<long double>(h)));
            const Region disc = regionOf(Paths{genCircle(centre, R)}, {-1});
            levelAgainst(disc, level, {centre.x - w, centre.x + w}, {{centre, R}}, t, "far disc");
            compareSwapped(Paths{genCircle(centre, R)}, {-1}, level, swapBad);
            const double r = R * rng.uniform(0.2, 0.8);
            const Paths loops{genCircle(centre, R), reversedCopy(genCircle(centre, r))};
            const Region ann = regionOf(loops, {-1, 0});
            if (fabs(h) < r - 8 * eps) {
                const long double v = sqrt(static_cast<long double>(r - h) * (r + static_cast<long double>(h)));
                levelAgainst(ann, level, {centre.x - w, centre.x - v, centre.x + v, centre.x + w},
                             {{centre, R}, {centre, r}}, t, "far annulus");
            } else if (fabs(h) > r + 8 * eps) {
                levelAgainst(ann, level, {centre.x - w, centre.x + w}, {{centre, R}, {centre, r}}, t,
                             "far annulus outside the hole");
            }
            compareSwapped(loops, {-1, 0}, level, swapBad);
        }
        GUARANTEE(gid("C4.2 level intervals with the wrong count").c_str(), static_cast<double>(t.bad), 0.0);
        GUARANTEE(gid("C4.2 levelIntervalsX mirror mismatches").c_str(), static_cast<double>(swapBad), 0.0);
    }

    // P20 random corpus with the windows of P20.5, and C4.3 scaling bit for bit.
    {
        Rng rng(args.seed * 2654435761u + 17u);
        WindowTally wt;
        long scaleBad = 0, scaleCases = 0, narrowWindows = 0;
        const long n = std::max(40L, (args.count > 0 ? args.count : 300L) / 2);
        for (long c = 0; c < n; ++c) {
            Rng cr = rng.fork(static_cast<std::uint64_t>(c));
            Paths loops;
            const Region base = randomRegion(cr, loops);
            const Paths paths = randomPaths(cr, loops);
            const int orient = cr.range(0, 7);
            const int scale = cr.range(-10, 10);
            const Point shift = farShift(cr.range(20, 40) + scale, static_cast<int>(c), 170.0);
            std::vector<int> parent;
            for (const Contour& k : base.contours())
                parent.push_back(k.parent);
            const Paths inLoops = moved(scalePow2(orient8(base.paths(), orient), scale), shift);
            const Region r = regionOf(inLoops, parent);
            const Paths op = moved(scalePow2(orient8(paths, orient), scale), shift);
            validate(r, op, "far random");
            const Box rb = r.bounds();
            const double x0 = cr.uniform(rb.xmin, rb.xmax), x1 = cr.uniform(rb.xmin, rb.xmax);
            const double y0 = cr.uniform(rb.ymin, rb.ymax), y1 = cr.uniform(rb.ymin, rb.ymax);
            // Far out eps is up to a hundredth of the drawing, and a random window can be
            // narrower than eps; every window is taken, and those under 64 eps on a
            // side are counted.
            const double we = tolerance(rb);
            if (!(fabs(x1 - x0) >= 64 * we && fabs(y1 - y0) >= 64 * we))
                ++narrowWindows;
            windowCase(r, Box{std::min(x0, x1), std::min(y0, y1), std::max(x0, x1), std::max(y0, y1)}, wt, true);
            if (c % 4 == 0) {
                const std::vector<ClipPiece> p0 = clipOpen(op, r);
                for (const int k : {-40, -3, 9, 40}) {
                    ++scaleCases;
                    const Region rk = regionOf(scalePow2(inLoops, k), parent);
                    const std::vector<ClipPiece> got = clipOpen(scalePow2(op, k), rk);
                    std::vector<ClipPiece> want = p0;
                    for (ClipPiece& w : want) {
                        w.s0 = ldexp(w.s0, k);
                        w.s1 = ldexp(w.s1, k);
                        w.path = scalePow2(w.path, k);
                    }
                    if (!samePieces(got, want))
                        ++scaleBad;
                }
            }
        }
        std::printf("C4.14 far: P20.5 %ld windows, %ld of them under 64 eps on a side\n", wt.cases, narrowWindows);
        CHECK(wt.cases > 0 && scaleCases > 0);
        GUARANTEE(gid("C4.3 scaling by 2^k bit for bit mismatches").c_str(), static_cast<double>(scaleBad), 0.0);
    }

    GUARANTEE(gid("P20.1 pieces not partitioning their path").c_str(), static_cast<double>(g_tally.partition), 0.0);
    GUARANTEE(gid("P20.2 middles disagreeing with locate").c_str(), static_cast<double>(g_tally.middles), 0.0);
    GUARANTEE(gid("G3 far samples on the wrong side").c_str(), static_cast<double>(g_tally.sideBad), 0.0);
    GUARANTEE(gid("P20.3 sides disagreeing with the pieces").c_str(), static_cast<double>(g_tally.sidesBad), 0.0);
    GUARANTEE(gid("P20.4 Locator differing from the plain forms").c_str(), static_cast<double>(g_tally.locatorBad), 0.0);
    GUARANTEE(gid("P20.4 clipInside / clipOutside not the selections").c_str(), static_cast<double>(g_tally.selectBad), 0.0);
    GUARANTEE(gid("P20.7 paths whose pieces depend on the other paths of the call").c_str(),
              static_cast<double>(g_tally.independentBad), 0.0);
    std::printf("C4.14 far: %ld cases, %ld pieces (%ld Boundary), %ld samples farther than 4 eps checked, "
                "%ld nearer skipped\n",
                g_tally.cases, g_tally.pieces, g_tally.boundaryPieces, g_tally.farSamples, g_tally.nearSamples);
    CHECK(g_tally.cases > 0 && g_tally.farSamples > 0);
    g_prefix.clear();
    g_tally = nearTally;
}

// ---- C4.15 the overlap records are looked at once each.
//
// A path that runs along the boundary has an overlap record for nearly every segment and a
// stretch for nearly every vertex. The classification passes the records with one index that
// moves forward, so it looks at each record at most once: a scan of all records for every
// stretch would look at m k of them.

void testOverlapIndex()
{
    for (const int N : {100, 1000, 10000}) {
        std::vector<Point> pts;
        for (int i = 0; i < N; ++i) {
            const double a = 2.0 * kPi * i / N;
            pts.push_back(pt(100.0 * cos(a), 100.0 * sin(a)));
        }
        const Region region = regionOf(Paths{genPolygon(pts)}, {-1});
        std::vector<Point> open = pts;
        open.push_back(pts.front());
        for (int rev = 0; rev < 2; ++rev) {
            const Path path = rev ? reversedCopy(genOpen(open)) : genOpen(open);
            detail::SegTable table;
            const Paths loops = region.paths();
            table.build(loops);
            const detail::ClipFrame frame = detail::clipFrame(region.bounds(), path, Options());
            std::vector<detail::ClipSpan> spans;
            detail::ClipStats st;
            detail::clipSpans(table, false, path, frame, spans, &st);
            CHECK(spans.size() == 1 && !spans.empty() && spans[0].side == Side::Boundary);
            CHECK(st.overlapRecords >= N && st.stretches >= N);
            std::printf("C4.15 %d edges%s: %ld stretches, %ld overlap records, %ld looked at (a scan per stretch: %ld)\n",
                        N, rev ? " reversed" : "", st.stretches, st.overlapRecords, st.overlapVisits,
                        st.stretches * st.overlapRecords);
            GUARANTEE("C4.15 overlap records looked at per record",
                      static_cast<double>(st.overlapVisits) / static_cast<double>(std::max(1L, st.overlapRecords)), 1.0);
            if (N == 100)
                validate(region, Paths(1, path), "C4.15 path along the boundary");
        }
    }
}

// ---- C4.16 paths whose arcs reach beyond the doubles.
//
// An arc over half a turn with a finite chord and bulge can have its apex beyond the doubles
// (the sagitta is |bulge| c / 2), and a path of finite coordinates can be longer than DBL_MAX.
// Such a path has no halves for its arc or no positions for its pieces: it has no
// piece, as a path with a coordinate that is not finite. Every call ends; the path is refused
// exactly when normalizePath refuses it (InvalidInput) or its length is +inf; a path that is
// taken is partitioned (s0 = 0, s1 = its length, contiguous) and sides() and the predicates
// agree with its pieces.

void testBeyondDoubles()
{
    const Region square = regionOf(Paths{genRect(0, 0, 10, 10)}, {-1});
    const Locator loc(square);
    long cases = 0, refused = 0, bad = 0;
    auto run = [&](const Path& p, const char* what) {
        ++cases;
        Path norm;
        const bool invalid = detail::normalizePath(p, 0.0, norm) == Status::InvalidInput;
        const double L = detail::pathLength(p);
        // Every path normalizePath refuses, or whose length is +inf, is outside the input
        // domain; the clip refuses every path outside it.
        const bool expectRefused = !inDomain(p);
        CHECK_MSG(!(invalid || !isfinite(L)) || expectRefused, std::string(what) + ": beyond the doubles but inside the domain");
        const std::vector<ClipPiece> pieces = clipOpen(Paths(1, p), square);
        const PathSides sd = sides(p, square);
        const PathSides sl = loc.sides(p);
        bool ok = (pieces.empty() == expectRefused);
        bool in = false, outS = false, bd = false;
        for (std::size_t i = 0; i < pieces.size(); ++i) {
            const ClipPiece& pc = pieces[i];
            in = in || pc.side == Side::Inside;
            outS = outS || pc.side == Side::Outside;
            bd = bd || pc.side == Side::Boundary;
            ok = ok && pc.s1 > pc.s0 && (i == 0 ? pc.s0 == 0.0 : sameBits(pieces[i - 1].s1, pc.s0));
            ok = ok && isfinite(pc.s1) && pc.path.v.size() >= 2;
            for (const camclip::Vertex& v : pc.path.v)
                ok = ok && detail::finite(v.p) && isfinite(v.bulge);
        }
        if (!pieces.empty())
            ok = ok && fabs(pieces.back().s1 - L) <= 1e-12 * L;
        ok = ok && sd.inside == in && sd.outside == outS && sd.boundary == bd;
        ok = ok && sl.inside == in && sl.outside == outS && sl.boundary == bd;
        if (expectRefused)
            ok = ok && !within(p, square) && !avoids(p, square) && !crosses(p, square);
        else
            ok = ok && within(p, square) == !outS && avoids(p, square) == !in && crosses(p, square) == (in && outS);
        ok = ok && clipInside(Paths(1, p), square).size() + clipOutside(Paths(1, p), square).size() == pieces.size();
        if (pieces.empty())
            ++refused;
        if (!ok)
            ++bad;
        CHECK_MSG(ok, std::string(what) + ": a path beyond the doubles clipped wrong");
    };
    // The report's cases and a grid around them: (5, 5) with bulge b to (5 + c, 5), in four
    // directions, both signs of the bulge; and as the second segment of a path.
    for (const double b : {1.5, 1e10, 1e20, 1e100, 1e200, 1e300, 1.7976931348623157e308})
        for (const double c : {1e8, 1e9, 1e10, 1e100, 1e110, 1e200, 1e300, 1.7e308})
            for (int dirn = 0; dirn < 4; ++dirn)
                for (const double sg : {-1.0, 1.0}) {
                    const Point d = dirn == 0 ? pt(c, 0) : dirn == 1 ? pt(0, c) : dirn == 2 ? pt(-c, 0) : pt(0, -c);
                    Path p = genOpen({pt(5, 5), pt(5 + d.x, 5 + d.y)});
                    p.v[0].bulge = sg * b;
                    run(p, "C4.16 one arc");
                    Path two = genOpen({pt(-5, 5), pt(5, 5), pt(5 + d.x, 5 + d.y)});
                    two.v[1].bulge = sg * b;
                    run(two, "C4.16 second segment");
                }
    // Lines and half-turn arcs whose length is beyond the doubles, and one just under it.
    run(genOpen({pt(-1e308, 5), pt(1e308, 5)}), "C4.16 line longer than DBL_MAX");
    run(genOpen({pt(-1e308, 5), pt(5, 5), pt(1e308, 5)}), "C4.16 two lines longer than DBL_MAX together");
    run(genOpen({pt(-4e307, 5), pt(4e307, 5)}), "C4.16 a long line");
    {
        Path half = genOpen({pt(5, -6e307), pt(5, 6e307)});
        half.v[0].bulge = 1.0;
        run(half, "C4.16 half turn longer than DBL_MAX");
    }
    std::printf("C4.16: %ld paths, %ld refused (outside the input domain), %ld wrong\n", cases, refused, bad);
    CHECK(refused > 0 && refused < cases);
    GUARANTEE("C4.16 paths beyond the doubles clipped wrong", static_cast<double>(bad), 0.0);
}

// ---- C4.17 kernel calls of a path along a region arc above the radius cap.
//
// At the floor of eps a region arc just above the radius cap is many chords, and so is a path
// along it. Only pairs of chords whose boxes come within the reach of the kernel are given to
// it: the calls must be linear in the chords, at most 8 per chord of the two segments
// (measured 2.50), where every pair would be n^2 (77 million calls, 5.5 s). The
// path runs on the arc (one Boundary piece), 3 eps inside it and across it.

void testCappedArcCost()
{
    // A triangle whose third edge is an arc of radius about 1.4 times the cap at the floor of
    // eps (eps = 2^-34 here), and under the cap of the automatic eps.
    const Point A = pt(-2.2514455669329196, 0.94203835413292869);
    const Point B = pt(0.33566225464577554, -2.6221276099130706);
    const Point C = pt(2.6683188398569677, 2.032334461295342);
    const double bulge = -0.00089592354498468918;
    Path loop = genPolygon({A, B, C});
    loop.v[2].bulge = bulge;
    const Region region = regionOf(Paths{loop}, {-1});
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    Options floorOpt;
    floorOpt.eps = 0x1p-250;                // the smallest eps of the domain, raised to the floor
    long worstCalls = 0;
    double worstRatio = 0.0;
    auto run = [&](const Path& path, const char* what, int expectBoundary) {
        const detail::ClipFrame frame = detail::clipFrame(region.bounds(), path, floorOpt);
        std::size_t nPath = 1, nRegion = 1;
        const camclip::Vertex& v = path.v[0];
        detail::aboveRadiusCap(v.p, path.v[1].p, v.bulge, frame.eps, 0.5 * frame.eps, nPath);
        detail::aboveRadiusCap(C, A, bulge, frame.eps, 0.5 * frame.eps, nRegion);
        std::vector<detail::ClipSpan> spans;
        detail::ClipStats st;
        detail::clipSpans(table, false, path, frame, spans, &st);
        const double ratio = static_cast<double>(st.contactCalls) / static_cast<double>(nPath + nRegion);
        worstCalls = std::max(worstCalls, st.contactCalls);
        worstRatio = std::max(worstRatio, ratio);
        std::printf("C4.17 %s: %zu + %zu chords, %ld kernel calls, %zu pieces\n", what, nPath, nRegion,
                    st.contactCalls, spans.size());
        CHECK(nRegion > 1000);
        GUARANTEE("C4.17 kernel calls per chord of a path along a capped region arc", ratio, 8.0);
        if (expectBoundary >= 0)
            CHECK_MSG((spans.size() == 1 && spans[0].side == Side::Boundary) == (expectBoundary == 1),
                      std::string(what) + ": not the expected pieces");
        // The pieces are made at that eps as well.
        const std::vector<ClipPiece> pieces = clipOpen(Paths(1, path), region, floorOpt);
        CHECK(!pieces.empty());
    };
    Path on = genOpen({C, A});
    on.v[0].bulge = bulge;
    run(on, "on the arc", 1);
    run(reversedCopy(on), "on the arc, reversed", 1);
    // 3 eps inside: the arc's chord moved toward the centre side by 3 eps (a bulge of the same
    // circle family is close enough: the sagitta changes by 3 eps).
    {
        const double eps = detail::clipFrame(region.bounds(), on, floorOpt).eps;
        const double c = hypot(A.x - C.x, A.y - C.y);
        Path inside = on;
        inside.v[0].bulge = bulge + 2.0 * 3.0 * eps / c;
        run(inside, "3 eps from the arc", 0);
    }
    Path across = genOpen({pt(0.0, 3.5), pt(0.5, 0.0)});
    run(across, "across the arc", -1);
    std::printf("C4.17: worst %ld kernel calls, %.2f per chord\n", worstCalls, worstRatio);
}

// ---- C4.18 the cover test of a path along part of a capped region arc.
//
// A path along part of the arc of C4.17 at 0.9 to 1.1 eps from it has thousands of long
// stretches without a witness among their samples, and each goes to the cover test. The test
// forms the region pieces once for the path (they are those of the contacts), keeps the pieces
// of the path segment and looks only at what lies near the part of each stretch, so its work
// is linear in the chords and the stretches: region pieces formed, path pieces looked at and
// pairs of pieces given breaks, together at most 8 per chord of the two segments and stretch.
// Formed again for each stretch, the region pieces alone would be the 8,807 chords of the arc
// times the stretches, thousands per chord and stretch (7 to 11 s a path).
// The pieces are checked as in C4.17, and the path in both directions.

void testCoverCost()
{
    const Point A = pt(-2.2514455669329196, 0.94203835413292869);
    const Point B = pt(0.33566225464577554, -2.6221276099130706);
    const Point C = pt(2.6683188398569677, 2.032334461295342);
    const double bulge = -0.00089592354498468918;
    Path loop = genPolygon({A, B, C});
    loop.v[2].bulge = bulge;
    const Region region = regionOf(Paths{loop}, {-1});
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    Options floorOpt;
    floorOpt.eps = 0x1p-250;                // the smallest eps of the domain, raised to the floor
    Path whole = genOpen({C, A});
    whole.v[0].bulge = bulge;
    const double eps = detail::clipFrame(region.bounds(), whole, floorOpt).eps;
    const double c = hypot(A.x - C.x, A.y - C.y);
    double worst = 0.0;
    long worstStretches = 0;
    for (const double off : {0.9, 1.0, 1.1}) {
        // The arc moved by off eps (a bulge of the same family: the sagitta changes by off eps),
        // from 0.2 to 0.7 of its length.
        Path on = whole;
        on.v[0].bulge = bulge + 2.0 * off * eps / c;
        Path part = genOpen({pointAt(on, 0.2 * length(on)), pointAt(on, 0.7 * length(on))});
        part.v[0].bulge = tan(0.5 * atan(on.v[0].bulge));
        for (int rev = 0; rev < 2; ++rev) {
            const Path path = rev ? reversedCopy(part) : part;
            const detail::ClipFrame frame = detail::clipFrame(region.bounds(), path, floorOpt);
            std::size_t nPath = 1, nRegion = 1;
            detail::aboveRadiusCap(path.v[0].p, path.v[1].p, path.v[0].bulge, frame.eps, 0.5 * frame.eps, nPath);
            detail::aboveRadiusCap(C, A, bulge, frame.eps, 0.5 * frame.eps, nRegion);
            std::vector<detail::ClipSpan> spans;
            detail::ClipStats st;
            detail::clipSpans(table, false, path, frame, spans, &st);
            const long work = st.regionPieces + st.coverPieces + st.coverPairs;
            const double ratio = static_cast<double>(work)
                                 / static_cast<double>(static_cast<long>(nPath + nRegion) + st.stretches);
            worst = std::max(worst, ratio);
            worstStretches = std::max(worstStretches, st.stretches);
            std::printf("C4.18 %.1f eps off%s: %zu + %zu chords, %ld stretches, %ld region pieces formed, "
                        "%ld path pieces and %ld pairs in the cover test, %ld kernel calls, %zu pieces\n",
                        off, rev ? ", reversed" : "", nPath, nRegion, st.stretches, st.regionPieces,
                        st.coverPieces, st.coverPairs, st.contactCalls, spans.size());
            CHECK(nRegion > 1000 && st.stretches > 1000);
            CHECK_MSG(st.coverPieces > 0, "C4.18: the cover test was not asked");
            GUARANTEE("C4.18 cover-test work per chord and stretch of a path along part of a capped arc", ratio, 8.0);
            GUARANTEE("C4.18 kernel calls per chord of a path along part of a capped arc",
                      static_cast<double>(st.contactCalls) / static_cast<double>(nPath + nRegion), 8.0);
            const std::vector<ClipPiece> pieces = clipOpen(Paths(1, path), region, floorOpt);
            CHECK(!pieces.empty() && pieces.front().s0 == 0.0);
        }
    }
    std::printf("C4.18: worst %.2f per chord and stretch (%ld stretches at most)\n", worst, worstStretches);
}

// ---- C4.19 region segments longer than DBL_MAX.
//
// A square [-h, h]^2 with h from 8.9e307 to 1.19e308 has edges of 1.78e308 to 2.38e308: from
// h = 9e307 on they are longer than DBL_MAX, a region normalizePath accepts. A half disc of
// radius h has a half-turn arc of length pi h, beyond the doubles from h = 5.8e307, and from
// h = DBL_MAX / 4 = 4.49e307 its chord times 1 + b^2 overflows (the curvature of the kernel's
// curve, 4 b / (c (1 + b^2)), was 0 there: the arc was a line). A line out
// across an edge (horizontal, at h / 2 and -0.9 h, vertical, and for the half disc along the
// axis of symmetry and a diagonal) leaves the region at a known arc length: two pieces, Inside
// then Outside, the cut within 4 eps of it; locate puts the middle of each piece on its side,
// sides, within and crosses agree, and the corpus checks of validate hold. Taken as one kernel
// piece the edge would have infinite length, or a half turn would be taken as a line, the clip
// would find no crossing and the whole line would be Inside.

void testHugeRegionEdges()
{
    long cases = 0, bad = 0;
    double worstCut = 0.0;
    auto run = [&](const Region& region, const Path& path, double cutAt, const char* what) {
        ++cases;
        const double eps = epsOf(region, Paths(1, path));
        const std::vector<ClipPiece> pieces = clipOpen(Paths(1, path), region);
        bool ok = pieces.size() == 2 && pieces[0].side == Side::Inside && pieces[1].side == Side::Outside;
        if (ok) {
            const double cutErr = fabs(pieces[0].s1 - cutAt) / eps;
            worstCut = std::max(worstCut, cutErr);
            ok = cutErr <= 4.0;
        }
        for (const ClipPiece& pc : pieces) {
            const Point mid = pointAt(pc.path, 0.5 * length(pc.path));
            const Location l = locate(region, mid, eps);
            if (pc.side == Side::Inside)
                ok = ok && l == Location::Inside;
            else if (pc.side == Side::Outside)
                ok = ok && l == Location::Outside;
        }
        const PathSides sd = sides(path, region);
        ok = ok && sd.inside && sd.outside && !sd.boundary;
        ok = ok && !within(path, region) && crosses(path, region);
        if (!ok)
            ++bad;
        CHECK_MSG(ok, std::string(what) + ": a line across an edge longer than DBL_MAX clipped wrong");
        validate(region, Paths(1, path), what);
    };
    // Beyond the doubles: outside the input domain, refused.
    long refused = 0;
    for (const double h : {8.9e307, 9e307, 1e308, 1.19e308}) {
        const Region square = regionOf(Paths{genRect(-h, -h, h, h)}, {-1});
        const Path line = genOpen({pt(0, 0), pt(1.5 * h, 0)});
        ++refused;
        CHECK_MSG(!inDomain(square) && clipOpen(Paths(1, line), square).empty() && !sides(line, square).inside,
                  "C4.19 square beyond the doubles: refused");
    }
    for (const double h : {3e307, 4.5e307, 5e307, 5.8e307, 6e307, 1e308}) {
        Path d = genPolygon({pt(0, -h), pt(0, h)});
        d.v[1].bulge = 1.0;
        const Region half = regionOf(Paths{d}, {-1});
        ++refused;
        CHECK_MSG(!inDomain(half) && clipOpen(Paths(1, genOpen({pt(-0.5 * h, 0), pt(-1.5 * h, 0)})), half).empty(),
                  "C4.19 half disc beyond the doubles: refused");
    }
    // At the upper edge of the domain: lines out to 1.5 h <= 2^250.
    for (const double h : {0x1p+248, 0x1.4cccccccccccdp+249}) {
        const Region square = regionOf(Paths{genRect(-h, -h, h, h)}, {-1});
        run(square, genOpen({pt(0, 0), pt(1.5 * h, 0)}), h, "C4.19 square, across its right edge");
        run(square, genOpen({pt(0, 0.5 * h), pt(1.5 * h, 0.5 * h)}), h, "C4.19 square, at h / 2");
        run(square, genOpen({pt(0, -0.9 * h), pt(-1.5 * h, -0.9 * h)}), h, "C4.19 square, at -0.9 h, to the left");
        run(square, genOpen({pt(0.3 * h, 0), pt(0.3 * h, 1.5 * h)}), h, "C4.19 square, across its top edge");
    }
    for (const double h : {0x1p+248, 0x1.4cccccccccccdp+249}) {
        // The half disc left of the y axis: up the axis, then the half turn back through (-h, 0).
        Path d = genPolygon({pt(0, -h), pt(0, h)});
        d.v[1].bulge = 1.0;
        const Region half = regionOf(Paths{d}, {-1});
        run(half, genOpen({pt(-0.5 * h, 0), pt(-1.5 * h, 0)}), 0.5 * h, "C4.19 half disc, across its arc");
        // From (-h / 10, -h / 10) out along the diagonal to 1.5 h from the centre.
        const double k = 1.5 * h / sqrt(2.0), a = 0.1 * h;
        run(half, genOpen({pt(-a, -a), pt(-k, -k)}), h - a * sqrt(2.0), "C4.19 half disc, diagonal across its arc");
    }
    std::printf("C4.19: %ld lines across edges up to 2^250.4 long, %ld wrong, cut worst %.3g eps from the edge; %ld "
                "regions beyond the doubles refused\n",
                cases, bad, worstCut, refused);
    GUARANTEE("C4.19 lines across region edges longer than DBL_MAX clipped wrong", static_cast<double>(bad), 0.0);
    GUARANTEE("C4.19 cut from the edge [eps]", worstCut, 4.0);
}

// ---- C4.20 the clip, and its cover test, over the whole input domain.
//
// The input domain (options.h) is |x| <= 2^250 for every coordinate and a half diagonal
// in [2^-250, 2^250] for every path and region with an extent. Every drawing below is made at
// scale 1 (near the origin; the runs of C4.7 also moved 2^20 and 2^40 times their size from
// it) and then scaled by 2^k, exactly, for every k that keeps it inside the domain: the k at
// both ends of that range, the two next to them, and every multiple of 16 between (of the
// random corpus every fourth case so, the other three at the two ends and at scale 1; the fixed
// cases at the two ends and the steps next to them). At each scale:
//
//   G3 and the rest of validate (P20.1 to P20.4, P20.7) by the long double oracle;
//   G14: the pieces are those at scale 1 scaled by 2^k, bit for bit;
//   the cover test found its witnesses: ClipStats::coverWitnesses of every path is the count
//     at scale 1, and the drawings of the cover test (the runs at about eps from the boundary
//     of C4.7) have at least one at every scale;
//
// and one step beyond each end (k - 1 at the lower, k + 1 at the upper) the drawing is outside
// the domain and refused: no piece for a path outside, no piece at all for a region outside,
// and every predicate false.
//
// The corpora:
//
//   the drawings of the cover test (coverCases): the concentric arc of C4.7 at r + eps and
//     r - eps past the end of the region arc, r + eps stepped by units of the last place
//     (j from -8 to 8) at 40 radii, both directions; those whose cover test finds a witness at
//     scale 1. Near the origin only: moved away, the samples decide every such drawing (no
//     drawing moved by 4 sizes or more is decided by the cover test), and C4.22 checks the
//     cover test there directly;
//   the runs of C4.7 (bandCases): one radius, 10.31, five offsets c eps (c = 0.5, 0.99, 1,
//     1.01, 2) on both sides: the concentric arc past the end of the region arc and its
//     reverse, the line along an edge past its corner and the path along two edges; near the
//     origin and 2^20 and 2^40 sizes out;
//   the random corpus of C4.3 (24 cases);
//   the fixed cases of C4.1, against their closed forms at both ends of their range, in two
//     orientations.

struct DomainCase {
    Paths            loops;
    std::vector<int> parent;
    Paths            paths;
    const char*      what = "";
};

// The range of k for which the case scaled by 2^k is inside the domain: region and every path.
bool domainRange(const DomainCase& dc, int& kmin, int& kmax)
{
    auto inside = [&](int k) {
        const Paths loops = scalePow2(dc.loops, k);
        if (!loops.empty() && !inDomain(regionOf(loops, dc.parent)))
            return false;
        for (const Path& p : dc.paths)
            if (!inDomain(scalePow2(p, k)))
                return false;
        return true;
    };
    if (!inside(0))
        return false;
    kmin = 0;
    while (kmin > -600 && inside(kmin - 1))
        --kmin;
    kmax = 0;
    while (kmax < 600 && inside(kmax + 1))
        ++kmax;
    return true;
}

std::vector<int> domainScales(int kmin, int kmax)
{
    std::vector<int> ks{kmin, kmin + 1, kmin + 2, kmax - 2, kmax - 1, kmax, 0};
    for (int k = (kmin / 16) * 16; k <= kmax; k += 16)
        if (k > kmin && k < kmax)
            ks.push_back(k);
    std::sort(ks.begin(), ks.end());
    ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
    return ks;
}

// ---- C4.23 the work of the clip over the whole input domain.
//
// clip promises to end on every input (options.h). Every count of the clip of one path is
// bounded by the pieces it is made of: P kernel pieces of the path (ClipStats::pathPieces), R
// distinct kernel pieces of the region segments it asked for (regionDistinct: each segment
// counted once, however often its pieces are formed again), D those segments, n
// segments of the path, and in the cover test the path pieces p, pairs x and parts q (one per
// segment a stretch meets) it looked at:
//
//   W1  kernel calls <= P R: each pairs one path piece with one region piece, once;
//   W2  stretches <= n + 12 kernel calls: a stretch lies between two breaks, and the breaks are
//       the n + 1 vertices and at most 6 contacts and 3 overlaps of two ends each per call;
//   W3  cover pairs <= p R: for one path piece each region segment is met once and gives each
//       of its pieces once;
//   W4  cover breaks <= 2 q + 2 p + 12 x: a part has its two ends, the two fractions of every
//       piece it meets, and at most 12 meeting points per pair (coverBreaks: at most six
//       lines and circles, each meeting A at most twice);
//   W5  requests for the pieces of a region segment <= (n + p) D: one box-tree query per path
//       segment for the kernel and per cover piece for the cover test, each segment once;
//   W6  region pieces formed (regionPieces) <= requests times the most pieces of one segment.
//
// Each is a polynomial in the size of the input, so the clip ends; measured as the ratio of
// the count to its bound (at most 1) for every path of every case-scale of C4.20, with the
// largest counts printed.
struct WorkTally {
    long   paths = 0;
    double w1 = 0.0, w2 = 0.0, w3 = 0.0, w4 = 0.0, w5 = 0.0, w6 = 0.0;
    long   mostCalls = 0, mostStretches = 0, mostPairs = 0, mostBreaksPart = 0;
};
WorkTally g_work;

double workRatio(long count, double bound)
{
    if (count == 0)
        return 0.0;
    return bound > 0.0 ? static_cast<double>(count) / bound : HUGE_VAL;
}

void recordWork(const Path& p, const detail::ClipStats& st)
{
    const double R = static_cast<double>(st.regionDistinct);
    const double n = static_cast<double>(detail::segCount(p));
    ++g_work.paths;
    g_work.w1 = std::max(g_work.w1, workRatio(st.contactCalls, static_cast<double>(st.pathPieces) * R));
    g_work.w2 = std::max(g_work.w2, workRatio(st.stretches, n + 12.0 * static_cast<double>(st.contactCalls)));
    g_work.w3 = std::max(g_work.w3, workRatio(st.coverPairs, static_cast<double>(st.coverPieces) * R));
    g_work.w4 = std::max(g_work.w4, workRatio(st.coverBreaks, 2.0 * static_cast<double>(st.coverParts)
                                                                  + 2.0 * static_cast<double>(st.coverPieces)
                                                                  + 12.0 * static_cast<double>(st.coverPairs)));
    g_work.w5 = std::max(g_work.w5, workRatio(st.regionEntries, (n + static_cast<double>(st.coverPieces))
                                                                    * static_cast<double>(st.regionSegments)));
    g_work.w6 = std::max(g_work.w6, workRatio(st.regionPieces, static_cast<double>(st.regionEntries)
                                                                   * static_cast<double>(st.regionPiecesMost)));
    g_work.mostCalls = std::max(g_work.mostCalls, st.contactCalls);
    g_work.mostStretches = std::max(g_work.mostStretches, st.stretches);
    g_work.mostPairs = std::max(g_work.mostPairs, st.coverPairs);
    g_work.mostBreaksPart = std::max(g_work.mostBreaksPart, st.coverBreaksMost);
}

// The cover witnesses of every path of the case (clipSpans with the frame of clipOpen); the
// work of each clip goes to C4.23.
std::vector<long> coverWitnessesOf(const Region& region, const Paths& paths)
{
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    std::vector<long> out;
    for (const Path& p : paths) {
        const detail::ClipFrame frame = detail::clipFrame(region.bounds(), p, Options());
        std::vector<detail::ClipSpan> spans;
        detail::ClipStats st;
        detail::clipSpans(table, region.empty(), p, frame, spans, &st);
        out.push_back(st.coverWitnesses);
        if (inDomain(region) && inDomain(p))
            recordWork(p, st);
    }
    return out;
}

// The refusal of a case outside the domain: a path outside has no piece, a region outside
// gives no piece at all, and the predicates of a refused input are false. Returns the number
// of answers that were not refusals.
long refusalsMissed(const Region& region, const Paths& paths)
{
    long missed = 0;
    const bool regionIn = inDomain(region);
    const std::vector<ClipPiece> pieces = clipOpen(paths, region);
    const Paths in = clipInside(paths, region), out = clipOutside(paths, region);
    if (!regionIn && (!pieces.empty() || !in.empty() || !out.empty()))
        ++missed;
    const Locator loc(region);
    const std::vector<ClipPiece> lp = loc.clipOpen(paths);
    if (!regionIn && !lp.empty())
        ++missed;
    for (std::size_t i = 0; i < paths.size(); ++i) {
        const Path& p = paths[i];
        if (regionIn && inDomain(p))
            continue;
        for (const ClipPiece& pc : pieces)
            if (pc.source == static_cast<int>(i))
                ++missed;
        for (const ClipPiece& pc : lp)
            if (pc.source == static_cast<int>(i))
                ++missed;
        const PathSides s = sides(p, region), ls = loc.sides(p);
        if (s.inside || s.outside || s.boundary || ls.inside || ls.outside || ls.boundary)
            ++missed;
        if (within(p, region) || avoids(p, region) || crosses(p, region))
            ++missed;
        if (loc.within(p) || loc.avoids(p))
            ++missed;
    }
    return missed;
}

struct DomainTally {
    long cases = 0;          // case-scales inside the domain
    long scaleBad = 0;       // G14 mismatches
    long witnessBad = 0;     // cover witnesses differing from scale 1
    long refused = 0;        // case-scales beyond the domain
    long refusalBad = 0;     // answers there that were not refusals
    int  kLow = 0, kHigh = 0;
};

// One case over the whole domain. witnessesAt: the sum of the cover witnesses at each scale,
// by k (for the per-scale minimum of the cover-test corpora).
void domainCase(const DomainCase& dc, DomainTally& t, std::vector<std::pair<int, long>>* witnessesAt,
                bool everyScale = true)
{
    int kmin = 0, kmax = 0;
    if (!domainRange(dc, kmin, kmax)) {
        CHECK_MSG(false, std::string(dc.what) + ": not inside the domain at scale 1");
        return;
    }
    t.kLow = std::min(t.kLow, kmin);
    t.kHigh = std::max(t.kHigh, kmax);
    const Region r0 = dc.loops.empty() ? Region() : regionOf(dc.loops, dc.parent);
    const std::vector<ClipPiece> p0 = clipOpen(dc.paths, r0);
    const std::vector<long> w0 = coverWitnessesOf(r0, dc.paths);
    const std::vector<int> ks = everyScale ? domainScales(kmin, kmax) : std::vector<int>{kmin, 0, kmax};
    for (const int k : ks) {
        ++t.cases;
        const Region rk = dc.loops.empty() ? Region() : regionOf(scalePow2(dc.loops, k), dc.parent);
        const Paths pk = scalePow2(dc.paths, k);
        const std::string at = std::string(dc.what) + " at 2^" + std::to_string(k);
        validate(rk, pk, at.c_str());
        std::vector<ClipPiece> want = p0;
        for (ClipPiece& w : want) {
            w.s0 = ldexp(w.s0, k);
            w.s1 = ldexp(w.s1, k);
            w.path = scalePow2(w.path, k);
        }
        if (!samePieces(clipOpen(pk, rk), want)) {
            ++t.scaleBad;
            CHECK_MSG(false, std::string(dc.what) + ": pieces at 2^" + std::to_string(k)
                                 + " are not those at scale 1 scaled");
        }
        const std::vector<long> wk = coverWitnessesOf(rk, pk);
        if (wk != w0) {
            ++t.witnessBad;
            CHECK_MSG(false, std::string(dc.what) + ": cover witnesses at 2^" + std::to_string(k)
                                 + " differ from those at scale 1");
        }
        if (witnessesAt) {
            long sum = 0;
            for (const long w : wk)
                sum += w;
            witnessesAt->push_back({k, sum});
        }
    }
    for (const int k : {kmin - 1, kmax + 1}) {
        ++t.refused;
        const Region rk = dc.loops.empty() ? Region() : regionOf(scalePow2(dc.loops, k), dc.parent);
        const Paths pk = scalePow2(dc.paths, k);
        bool outside = !inDomain(rk);
        for (const Path& p : pk)
            outside = outside || !inDomain(p);
        CHECK(outside);
        const long missed = refusalsMissed(rk, pk);
        if (missed > 0) {
            t.refusalBad += missed;
            CHECK_MSG(false, std::string(dc.what) + ": not refused at 2^" + std::to_string(k) + " ("
                                 + std::to_string(missed) + " answers)");
        }
    }
}

// The runs of C4.7 at scale 1, moved by shift (the offsets in eps of the moved drawing), at
// the radius 10.31.
std::vector<DomainCase> bandCases(Point shift)
{
    std::vector<DomainCase> out;
    const double r = 10.31;
    const double a0 = -1.0, a1 = 0.995;
    Path wedge = genPolygon({pt(0, 0), pt(r * cos(a0), r * sin(a0)), pt(r * cos(a1), r * sin(a1))});
    wedge.v[1].bulge = tan((a1 - a0) / 4);
    const Paths wedgeLoops = moved(Paths{wedge}, shift);
    const double eps = tolerance(regionOf(wedgeLoops, {-1}).bounds());
    const Paths squareLoops = moved(Paths{genRect(0, 0, r, r)}, shift);
    const double epsSq = tolerance(regionOf(squareLoops, {-1}).bounds());
    for (const double c : {0.5, 0.99, 1.0, 1.01, 2.0}) {
        for (const int sgn : {1, -1}) {
            const double rr = r + sgn * c * eps;
            Path arc = genOpen({pt(rr * cos(-0.5), rr * sin(-0.5)), pt(rr * cos(1.0), rr * sin(1.0))});
            arc.v[0].bulge = tan(1.5 / 4);
            out.push_back({wedgeLoops, {-1}, Paths{moved(arc, shift)}, "C4.20 concentric arc past the end of a region arc"});
            out.push_back({wedgeLoops, {-1}, Paths{moved(reversedCopy(arc), shift)}, "C4.20 concentric arc, reversed"});
            const double y = -sgn * c * epsSq;
            out.push_back({squareLoops, {-1}, Paths{moved(genOpen({pt(0.25 * r, y), pt(1.5 * r, y)}), shift)},
                           "C4.20 line along an edge past its corner"});
            out.push_back({squareLoops, {-1},
                           Paths{moved(genOpen({pt(0.25 * r, y), pt(r + c * epsSq, y), pt(r + c * epsSq, 0.5 * r)}), shift)},
                           "C4.20 path along two edges at c eps"});
        }
    }
    return out;
}

// The drawings of the cover test: a path arc concentric with the region arc of the
// wedge of C4.7 at eps from it, inside and outside, that runs past the end of the region arc.
// The kernel's band ends at eps (no overlap, no end contact) while locate puts every sample
// within eps, and the part past the end lies after the last sample: only the cover test finds
// the point farther than 2 eps that decides the stretch. Whether a given arc falls in that gap
// depends on the rounding of its distance, so the radius r + eps is stepped by units of the
// last place of the drawing (j from -8 to 8) at 40 radii and both directions, and the drawings
// whose cover test finds a witness at scale 1 are the corpus.
std::vector<DomainCase> coverCases(Point shift, long& tried)
{
    std::vector<DomainCase> out;
    for (int ri = 0; ri < 40; ++ri) {
        const double r = 3.0 + ri * 0.731;
        const double a0 = -1.0, a1 = 0.995;
        Path wedge = genPolygon({pt(0, 0), pt(r * cos(a0), r * sin(a0)), pt(r * cos(a1), r * sin(a1))});
        wedge.v[1].bulge = tan((a1 - a0) / 4);
        const Paths loops = moved(Paths{wedge}, shift);
        const Region region = regionOf(loops, {-1});
        const double eps = tolerance(region.bounds());
        const double size = std::max(r, std::max(fabs(shift.x), fabs(shift.y)));
        const double step = ldexp(1.0, ilogb(size) - 52);
        for (const int sgn : {1, -1})
            for (int j = -8; j <= 8; ++j) {
                const double rr = r + sgn * eps + j * step;
                Path arc = genOpen({pt(rr * cos(-0.5), rr * sin(-0.5)), pt(rr * cos(1.0), rr * sin(1.0))});
                arc.v[0].bulge = tan(1.5 / 4);
                for (int rev = 0; rev < 2; ++rev) {
                    const Path path = moved(rev ? reversedCopy(arc) : arc, shift);
                    ++tried;
                    if (coverWitnessesOf(region, Paths(1, path)).front() > 0)
                        out.push_back({loops, {-1}, Paths(1, path), "C4.20 concentric arc decided by the cover test"});
                }
            }
    }
    return out;
}

void testWholeDomain(const Args& args)
{
    const Tally nearTally = g_tally;
    g_tally = Tally();
    g_prefix = "C4.20 domain: ";

    // The cover-test corpora, near the origin and far from it, and the runs of C4.7.
    {
        DomainTally t;
        long minWitnesses = -1, totalWitnesses = 0, tried = 0, found = 0;
        // Near the origin only: moved away, the coordinates are rounded at the place of the
        // drawing and the distance of such an arc varies along it by more than the gap, so the
        // samples decide (no drawing moved by 4 sizes or more is decided by the cover test).
        // There the cover test itself is checked directly by C4.22.
        for (const int far : {0}) {
            const Point shift = far == 0 ? Point() : farShift(far, far / 10, 64.0);
            const std::vector<DomainCase> cases = coverCases(shift, tried);
            found += static_cast<long>(cases.size());
            std::vector<std::pair<int, long>> at;
            for (const DomainCase& dc : cases)
                domainCase(dc, t, &at);
            // The sum over the corpus at each scale; at least one witness at every scale.
            std::sort(at.begin(), at.end());
            long setMin = 0;
            bool any = false;
            for (std::size_t i = 0; i < at.size();) {
                long sum = 0;
                const int k = at[i].first;
                for (; i < at.size() && at[i].first == k; ++i)
                    sum += at[i].second;
                setMin = any ? std::min(setMin, sum) : sum;
                any = true;
                if (k == 0)
                    totalWitnesses += sum;
            }
            std::printf("C4.20 cover corpus %s: %zu drawings decided by the cover test, fewest witnesses at a scale %ld\n",
                        far == 0 ? "near the origin" : ("2^" + std::to_string(far) + " sizes out").c_str(), cases.size(),
                        setMin);
            minWitnesses = minWitnesses < 0 ? setMin : std::min(minWitnesses, setMin);
        }
        const long coverCaseScales = t.cases;
        for (const int far : {0, 20, 40})
            for (const DomainCase& dc : bandCases(far == 0 ? Point() : farShift(far, far / 10, 64.0)))
                domainCase(dc, t, nullptr);
        std::printf("C4.20 cover corpora: %ld of %ld drawings decided by the cover test, %ld case-scales; with the runs "
                    "of C4.7 %ld case-scales from 2^%d to 2^%d, %ld refused beyond; cover witnesses at scale 1 %ld, "
                    "fewest at any scale of a set %ld\n",
                    found, tried, coverCaseScales, t.cases, t.kLow, t.kHigh, t.refused, totalWitnesses, minWitnesses);
        CHECK(t.cases > 0 && t.kLow <= -250 && t.kHigh >= 200);
        GUARANTEE("C4.20 cover corpora: pieces at 2^k not those at scale 1 scaled (G14)", static_cast<double>(t.scaleBad), 0.0);
        GUARANTEE("C4.20 cover corpora: cover witnesses differing from scale 1", static_cast<double>(t.witnessBad), 0.0);
        GUARANTEE_AT_LEAST("C4.20 cover witnesses of a cover corpus at every scale of the domain",
                           static_cast<double>(minWitnesses), 1.0);
        GUARANTEE("C4.20 cover corpora: answers beyond the domain not refused", static_cast<double>(t.refusalBad), 0.0);
    }

    // The random corpus of C4.3.
    {
        Rng rng(args.seed * 104729u + 11u);
        DomainTally t;
        for (int c = 0; c < 24; ++c) {
            DomainCase dc;
            dc.loops = randomLoopWithHoles(rng, rng.range(3, 40), pt(0, 0), 20.0, 45.0, 0.4, 3);
            dc.parent.assign(dc.loops.size(), 0);
            dc.parent[0] = -1;
            for (int i = 0; i < 3; ++i)
                dc.paths.push_back(randomOpenPath(rng, rng.range(1, 8), Box{-60, -60, 60, 60}, 0.4, 2.0));
            dc.what = "C4.20 random corpus";
            domainCase(dc, t, nullptr, c % 4 == 0);
        }
        std::printf("C4.20 random corpus: %ld case-scales from 2^%d to 2^%d, %ld refused beyond\n", t.cases, t.kLow,
                    t.kHigh, t.refused);
        CHECK(t.cases > 0);
        GUARANTEE("C4.20 random corpus: pieces at 2^k not those at scale 1 scaled (G14)", static_cast<double>(t.scaleBad), 0.0);
        GUARANTEE("C4.20 random corpus: cover witnesses differing from scale 1", static_cast<double>(t.witnessBad), 0.0);
        GUARANTEE("C4.20 random corpus: answers beyond the domain not refused", static_cast<double>(t.refusalBad), 0.0);
    }

    // The fixed cases of C4.1 against their closed forms at both ends of the domain.
    {
        long bad = 0, cases = 0, refusalBad = 0;
        for (const Fixed& fc : fixedCases()) {
            DomainCase dc{fc.loops, fc.parent, Paths(1, fc.path), fc.name.c_str()};
            int kmin = 0, kmax = 0;
            if (!domainRange(dc, kmin, kmax))
                continue;                    // a path of no extent and no region: no edge to find
            if (kmin <= -600 || kmax >= 600)
                continue;
            for (const int orient : {0, 5}) {
                for (const int k : {kmin, kmin + 1, kmax - 1, kmax}) {
                    ++cases;
                    fixedCase(fc, orient, k, bad);
                }
                for (const int k : {kmin - 1, kmax + 1}) {
                    const Paths loops = scalePow2(orient8(fc.loops, orient), k);
                    const Region region = fc.loops.empty() ? Region() : regionOf(loops, fc.parent);
                    const long missed = refusalsMissed(region, Paths(1, scalePow2(orient8(fc.path, orient), k)));
                    refusalBad += missed;
                    if (missed > 0)
                        CHECK_MSG(false, "C4.20 " + fc.name + ": not refused at 2^" + std::to_string(k) + " ("
                                             + std::to_string(missed) + " answers)");
                }
            }
        }
        std::printf("C4.20 fixed cases: %ld at the ends of the domain\n", cases);
        CHECK(cases > 0);
        GUARANTEE("C4.20 fixed cases failing at the ends of the domain", static_cast<double>(bad), 0.0);
        GUARANTEE("C4.20 fixed cases: answers beyond the domain not refused", static_cast<double>(refusalBad), 0.0);
    }

    GUARANTEE(gid("P20.1 pieces not partitioning their path").c_str(), static_cast<double>(g_tally.partition), 0.0);
    GUARANTEE(gid("P20.2 middles disagreeing with locate").c_str(), static_cast<double>(g_tally.middles), 0.0);
    GUARANTEE(gid("G3 far samples on the wrong side").c_str(), static_cast<double>(g_tally.sideBad), 0.0);
    GUARANTEE(gid("P20.3 sides disagreeing with the pieces").c_str(), static_cast<double>(g_tally.sidesBad), 0.0);
    GUARANTEE(gid("P20.4 Locator differing from the plain forms").c_str(), static_cast<double>(g_tally.locatorBad), 0.0);
    GUARANTEE(gid("P20.4 clipInside / clipOutside not the selections").c_str(), static_cast<double>(g_tally.selectBad), 0.0);
    GUARANTEE(gid("P20.7 paths whose pieces depend on the other paths of the call").c_str(),
              static_cast<double>(g_tally.independentBad), 0.0);
    std::printf("C4.20 domain: %ld cases, %ld pieces (%ld Boundary), %ld samples farther than 4 eps checked, "
                "%ld nearer skipped\n",
                g_tally.cases, g_tally.pieces, g_tally.boundaryPieces, g_tally.farSamples, g_tally.nearSamples);
    CHECK(g_tally.cases > 0 && g_tally.farSamples > 0);
    g_prefix.clear();
    g_tally = nearTally;

    // C4.23: the work of every clip above against its bound.
    std::printf("C4.23 work over the domain: %ld clips of a path; W1 kernel calls / (P R) worst %.3g, W2 stretches / "
                "(n + 12 calls) worst %.3g, W3 cover pairs / (p R) worst %.3g, W4 cover breaks / (2 q + 2 p + 12 x) "
                "worst %.3g, W5 requests / ((n + p) D) worst %.3g, W6 pieces formed / (requests x most of one) worst %.3g; "
                "most kernel calls %ld, stretches %ld, cover pairs %ld, breaks of one part %ld\n",
                g_work.paths, g_work.w1, g_work.w2, g_work.w3, g_work.w4, g_work.w5, g_work.w6, g_work.mostCalls,
                g_work.mostStretches,
                g_work.mostPairs, g_work.mostBreaksPart);
    CHECK(g_work.paths > 0 && g_work.mostCalls > 0 && g_work.mostPairs > 0);
    GUARANTEE("C4.23 W1 kernel calls of a clip / (path pieces x distinct region pieces)", g_work.w1, 1.0);
    GUARANTEE("C4.23 W2 stretches of a clip / (segments + 12 kernel calls)", g_work.w2, 1.0);
    GUARANTEE("C4.23 W3 cover pairs of a clip / (cover path pieces x distinct region pieces)", g_work.w3, 1.0);
    GUARANTEE("C4.23 W4 cover breaks of a clip / (2 parts + 2 cover pieces + 12 cover pairs)", g_work.w4, 1.0);
    GUARANTEE("C4.23 W5 region piece requests / ((segments + cover pieces) x distinct region segments)", g_work.w5,
              1.0);
    GUARANTEE("C4.23 W6 region pieces formed / (requests x most pieces of one segment)", g_work.w6, 1.0);
}

// ---- C4.22 the cover test itself over the whole input domain.
//
// farWitness (clipcore.h) is asked directly for the whole of each path, with delta = 2 eps, on
// drawings whose answer is known by construction, at every scale of domainScales (both ends of
// the domain, the steps next to them, every multiple of 16) and near the origin and moved 2^20,
// 2^30 and 2^40 times their size from it (eps = 32 ulp(X) there):
//
//   witness Outside: a line along the bottom edge of a square at c eps outside it or on it
//     (c = 0, 0.5, 1, 1.5) that runs on past the corner by t = 4 and 8 eps (its end is
//     farther than 4 eps from the square); the concentric arcs of C4.7 at r + c eps and
//     r - c eps that run past the end of the region arc by 0.005 of a radian and 8 eps more,
//     whose part beyond is outside the wedge;
//   witness Inside: a line from c eps inside the bottom edge rising to 8 eps above it;
//   no witness (OnBoundary): the line along the edge at c eps (c <= 1) that stops t = 1 eps
//     past the corner (every point within sqrt 2 eps), and the concentric arcs at c <= 1
//     wholly beside the region arc (angles -0.5 to 0.9).
//
// The answer must be the expected one at every scale and place: the cover test finds every
// witness and invents none. Each probe is also asked with the caller's largest eps, 2^250
// (delta 2^251, up to 2^500 times the drawing at the low end of the domain): no witness. The margins (at least half an eps between every point and 2 eps)
// are far above the rounding of the coordinates far out (eps / 64).

struct CoverProbe {
    Paths    loops;
    Path     path;
    Location want = Location::OnBoundary;
    const char* what = "";
};

Location farWitnessOf(const Region& region, const Path& path, const Options& opt = Options())
{
    detail::SegTable table;
    const Paths loops = region.paths();
    table.build(loops);
    const detail::ClipFrame frame = detail::clipFrame(region.bounds(), path, opt);
    const std::size_t n = detail::segCount(path);
    std::vector<double> len(n), cum(n + 1, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const detail::Seg s = detail::segOf(path, i);
        len[i] = detail::same(s.a, s.b) ? 0.0 : detail::segLength(s.a, s.b, s.bulge);
        cum[i + 1] = cum[i] + len[i];
    }
    return detail::farWitness(table, path, frame, cum, len, 0.0, cum[n], 2.0 * frame.eps);
}

std::vector<CoverProbe> coverProbes(Point shift)
{
    std::vector<CoverProbe> out;
    const double r = 10.31;
    const Paths squareLoops = moved(Paths{genRect(0, 0, r, r)}, shift);
    const double e = tolerance(regionOf(squareLoops, {-1}).bounds());
    for (const double c : {0.0, 0.5, 1.0, 1.5}) {
        for (const double t : {4.0, 8.0})
            out.push_back({squareLoops, moved(genOpen({pt(0.25 * r, -c * e), pt(r + t * e, -c * e)}), shift),
                           Location::Outside, "line past a corner"});
        out.push_back({squareLoops, moved(genOpen({pt(0.25 * r, c * e), pt(0.5 * r, 8.0 * e)}), shift),
                       Location::Inside, "line rising from an edge"});
        if (c <= 1.0)
            out.push_back({squareLoops, moved(genOpen({pt(0.25 * r, -c * e), pt(r + e, -c * e)}), shift),
                           Location::OnBoundary, "line ending an eps past a corner"});
    }
    const double a0 = -1.0, a1 = 0.995;
    Path wedge = genPolygon({pt(0, 0), pt(r * cos(a0), r * sin(a0)), pt(r * cos(a1), r * sin(a1))});
    wedge.v[1].bulge = tan((a1 - a0) / 4);
    const Paths wedgeLoops = moved(Paths{wedge}, shift);
    const double ew = tolerance(regionOf(wedgeLoops, {-1}).bounds());
    for (const double c : {0.0, 0.5, 1.0, 1.5})
        for (const int sgn : {1, -1}) {
            const double rr = r + sgn * c * ew;
            // Past the end of the region arc (0.995) by 0.005 and by 8 eps along the arc (far
            // out eps is up to a twentieth of r).
            const double end = 1.0 + 8.0 * ew / r;
            Path past = genOpen({pt(rr * cos(-0.5), rr * sin(-0.5)), pt(rr * cos(end), rr * sin(end))});
            past.v[0].bulge = tan((end + 0.5) / 4);
            out.push_back({wedgeLoops, moved(past, shift), Location::Outside, "concentric arc past the end of the region arc"});
            out.push_back({wedgeLoops, moved(reversedCopy(past), shift), Location::Outside, "the same, reversed"});
            if (c <= 1.0) {
                Path beside = genOpen({pt(rr * cos(-0.5), rr * sin(-0.5)), pt(rr * cos(0.9), rr * sin(0.9))});
                beside.v[0].bulge = tan(1.4 / 4);
                out.push_back({wedgeLoops, moved(beside, shift), Location::OnBoundary, "concentric arc beside the region arc"});
            }
        }
    return out;
}

void testCoverDirect()
{
    long cases = 0, wrong = 0, witnesses = 0, refusedProbes = 0;
    int kLow = 0, kHigh = 0;
    for (const int far : {0, 20, 30, 40}) {
        const Point shift = far == 0 ? Point() : farShift(far, far / 10, 64.0);
        long setWitnesses = -1;
        std::vector<std::pair<int, long>> at;
        for (const CoverProbe& cp : coverProbes(shift)) {
            const DomainCase dc{cp.loops, {-1}, Paths(1, cp.path), cp.what};
            int kmin = 0, kmax = 0;
            if (!domainRange(dc, kmin, kmax)) {
                ++refusedProbes;
                CHECK_MSG(false, std::string("C4.22 ") + cp.what + ": not inside the domain at scale 1");
                continue;
            }
            kLow = std::min(kLow, kmin);
            kHigh = std::max(kHigh, kmax);
            for (const int k : domainScales(kmin, kmax)) {
                ++cases;
                const Region rk = regionOf(scalePow2(cp.loops, k), {-1});
                const Location got = farWitnessOf(rk, scalePow2(cp.path, k));
                if (got != cp.want) {
                    ++wrong;
                    char buf[200];
                    std::snprintf(buf, sizeof buf, "C4.22 %s, %d sizes out, at 2^%d: %d, want %d", cp.what, far, k,
                                  static_cast<int>(got), static_cast<int>(cp.want));
                    CHECK_MSG(false, buf);
                }
                if (cp.want != Location::OnBoundary)
                    at.push_back({k, got == cp.want ? 1L : 0L});
                // The caller's largest eps, 2^250: delta = 2^251 is far beyond the drawing at
                // every scale (at the lowest the drawing is 2^-500 of it), so every point is
                // within delta of the boundary and there is no witness.
                ++cases;
                Options huge;
                huge.eps = kDomainLimit;
                if (farWitnessOf(rk, scalePow2(cp.path, k), huge) != Location::OnBoundary) {
                    ++wrong;
                    CHECK_MSG(false, std::string("C4.22 ") + cp.what + ", eps 2^250: a witness farther than 2^251");
                }
            }
        }
        // The witnesses found at each scale of the set (every probe that has one counts at the
        // scales of its range).
        std::sort(at.begin(), at.end());
        for (std::size_t i = 0; i < at.size();) {
            long sum = 0;
            const int k = at[i].first;
            for (; i < at.size() && at[i].first == k; ++i)
                sum += at[i].second;
            witnesses += sum;
            setWitnesses = setWitnesses < 0 ? sum : std::min(setWitnesses, sum);
        }
        std::printf("C4.22 %s: fewest witnesses found at a scale %ld\n",
                    far == 0 ? "near the origin" : ("2^" + std::to_string(far) + " sizes out").c_str(), setWitnesses);
        GUARANTEE_AT_LEAST("C4.22 witnesses found by the cover test at every scale and place of the domain",
                           static_cast<double>(setWitnesses), 1.0);
    }
    std::printf("C4.22: %ld probe-scales from 2^%d to 2^%d, %ld witnesses found, %ld answers wrong\n", cases, kLow,
                kHigh, witnesses, wrong);
    CHECK(cases > 0 && kLow <= -250 && kHigh >= 200 && refusedProbes == 0);
    GUARANTEE("C4.22 cover test answers differing from the construction", static_cast<double>(wrong), 0.0);
}

// ---- C4.21 every public entry point of clip at the edges of the input domain.
//
// Just inside each edge the answers are those of the closed form; one double beyond it the
// input is refused (no piece, an empty selection, every predicate false, no interval, the
// empty box). Upper edge: the square [-2^249, 2^249]^2 and a line across it from x = -2^250 to
// 2^250 (half diagonal exactly 2^250); beyond: the line's ends at the next double, a line whose
// half diagonal passes 2^250 by a part in 2^102, the region [-2^250, 2^250] x [-2^200, 2^200].
// Lower edge: the region [-2^-250, 2^-250] x [-2^-270, 2^-270] (half diagonal just over
// 2^-250) and a line across it from y = -2^-250 to 2^-250 (half diagonal exactly 2^-250);
// beyond: the line's ends at the double before, the region with x ends at the double before
// 2^-250 and y ends 2^-300 (half diagonal under 2^-250). The eps of Options at 2^-250 and
// 2^250 is taken; the doubles beside them, 0 below, NaN, infinity and negative values refused.

void testDomainEdges()
{
    long bad = 0, checks = 0;
    auto expect = [&](bool ok, const char* what) {
        ++checks;
        if (!ok) {
            ++bad;
            CHECK_MSG(false, std::string("C4.21 ") + what);
        }
    };
    auto refused = [&](const Region& region, const Path& path, const Options& opt, const char* what) {
        const Paths ps(1, path);
        const PathSides s = sides(path, region, opt);
        bool ok = clipOpen(ps, region, opt).empty() && clipInside(ps, region, opt).empty()
                  && clipOutside(ps, region, opt).empty();
        ok = ok && !s.inside && !s.outside && !s.boundary;
        ok = ok && !within(path, region, opt) && !avoids(path, region, opt) && !crosses(path, region, opt);
        if (opt.eps == 0.0) {
            const Locator loc(region);
            const PathSides ls = loc.sides(path);
            ok = ok && loc.clipOpen(ps).empty() && !ls.inside && !ls.outside && !ls.boundary;
            ok = ok && !loc.within(path) && !loc.avoids(path);
        }
        expect(ok, what);
    };
    // Three pieces Outside, Inside, Outside with cuts within 4 eps of c0 and c1, and the
    // predicates and Locator forms agreeing.
    auto threePieces = [&](const Region& region, const Path& path, double c0, double c1, const Options& opt,
                           const char* what) {
        const std::vector<ClipPiece> got = clipOpen(Paths(1, path), region, opt);
        const double eps = detail::clipFrame(region.bounds(), path, opt).eps;
        bool ok = got.size() == 3 && got[0].side == Side::Outside && got[1].side == Side::Inside
                  && got[2].side == Side::Outside;
        ok = ok && fabs(got[0].s1 - c0) <= 4 * eps && fabs(got[1].s1 - c1) <= 4 * eps;
        const PathSides s = sides(path, region, opt);
        ok = ok && s.inside && s.outside && !s.boundary && crosses(path, region, opt);
        ok = ok && !within(path, region, opt) && !avoids(path, region, opt);
        const Locator loc(region);
        if (opt.eps == 0.0)
            ok = ok && samePieces(loc.clipOpen(Paths(1, path)), got);
        ok = ok && clipInside(Paths(1, path), region, opt).size() == 1
             && clipOutside(Paths(1, path), region, opt).size() == 2;
        expect(ok, what);
        if (ok)
            validate(region, Paths(1, path), what);
    };
    const double up = 0x1p250, upNext = std::nextafter(up, HUGE_VAL);
    const double lo = 0x1p-250, loPrev = std::nextafter(lo, 0.0);
    const Options automatic;

    // Upper edge.
    const Region square = regionOf(Paths{genRect(-0x1p249, -0x1p249, 0x1p249, 0x1p249)}, {-1});
    const Path across = genOpen({pt(-up, 0x1p247), pt(up, 0x1p247)});
    expect(inDomain(square) && inDomain(across), "upper edge: the inputs are inside");
    threePieces(square, across, 0x1p249, 0x1p249 + 0x1p250, automatic, "upper edge: a line across the square");
    {
        const std::vector<Interval> iv = levelIntervalsY(square, 0x1p248);
        expect(iv.size() == 1 && iv[0].lo == -0x1p249 && iv[0].hi == 0x1p249, "upper edge: levelIntervalsY");
        const std::vector<Interval> ix = levelIntervalsX(square, -0x1p248);
        expect(ix.size() == 1 && ix[0].lo == -0x1p249 && ix[0].hi == 0x1p249, "upper edge: levelIntervalsX");
        const Box b = boundsInWindow(square, Box{0.0, -HUGE_VAL, HUGE_VAL, HUGE_VAL});
        expect(b.xmin == 0.0 && b.xmax == 0x1p249 && b.ymin == -0x1p249 && b.ymax == 0x1p249,
               "upper edge: boundsInWindow of a half-plane");
    }
    refused(square, genOpen({pt(-upNext, 0x1p247), pt(upNext, 0x1p247)}), automatic,
            "upper edge: a line with ends at the next double after 2^250 refused");
    refused(square, genOpen({pt(-up, 0x1p247), pt(up, 0x1p247 + 0x1p200)}), automatic,
            "upper edge: a line of half diagonal just over 2^250 refused");
    {
        const Region wide = regionOf(Paths{genRect(-up, -0x1p200, up, 0x1p200)}, {-1});
        expect(!inDomain(wide), "upper edge: the region just over 2^250 is outside");
        refused(wide, genOpen({pt(0, -1), pt(0, 1)}), automatic, "upper edge: a region of half diagonal just over 2^250 refused");
        expect(levelIntervalsY(wide, 0.0).empty() && levelIntervalsX(wide, 0.0).empty(),
               "upper edge: level intervals of a region outside refused");
        expect(boundsInWindow(wide, Box{-1, -1, 1, 1}).empty(), "upper edge: boundsInWindow of a region outside refused");
        expect(levelIntervalsY(square, upNext).empty(), "upper edge: a level beyond 2^250 refused");
    }

    // Lower edge.
    const Region thin = regionOf(Paths{genRect(-lo, -0x1p-270, lo, 0x1p-270)}, {-1});
    const Path up2 = genOpen({pt(0x1p-252, -lo), pt(0x1p-252, lo)});
    expect(inDomain(thin) && inDomain(up2), "lower edge: the inputs are inside");
    threePieces(thin, up2, lo - 0x1p-270, lo + 0x1p-270, automatic, "lower edge: a line across a thin region");
    {
        const std::vector<Interval> iv = levelIntervalsY(thin, 0.0);
        expect(iv.size() == 1 && iv[0].lo == -lo && iv[0].hi == lo, "lower edge: levelIntervalsY");
        const Box b = boundsInWindow(thin, Box{0.0, -1.0, 1.0, 1.0});
        expect(b.xmin == 0.0 && b.xmax == lo && b.ymin == -0x1p-270 && b.ymax == 0x1p-270,
               "lower edge: boundsInWindow");
    }
    refused(thin, genOpen({pt(0x1p-252, -loPrev), pt(0x1p-252, loPrev)}), automatic,
            "lower edge: a line of half diagonal one double under 2^-250 refused");
    {
        const Region under = regionOf(Paths{genRect(-loPrev, -0x1p-300, loPrev, 0x1p-300)}, {-1});
        expect(!inDomain(under), "lower edge: the region just under 2^-250 is outside");
        refused(under, up2, automatic, "lower edge: a region of half diagonal just under 2^-250 refused");
        expect(levelIntervalsY(under, 0.0).empty(), "lower edge: level intervals of a region outside refused");
        expect(boundsInWindow(under, Box{-1, -1, 1, 1}).empty(), "lower edge: boundsInWindow of a region outside refused");
    }

    // The eps of Options.
    {
        Options e;
        e.eps = lo;
        threePieces(square, across, 0x1p249, 0x1p249 + 0x1p250, e, "eps 2^-250 (raised to the floor)");
        e.eps = up;
        const std::vector<ClipPiece> big = clipOpen(Paths(1, across), square, e);
        expect(!big.empty() && big.front().s0 == 0.0, "eps 2^250 taken");
        for (const double bad_eps : {loPrev, upNext, -1.0, -lo, std::nan(""), HUGE_VAL}) {
            e.eps = bad_eps;
            refused(square, across, e, "an eps outside the domain refused");
        }
    }
    std::printf("C4.21: %ld checks at the edges of the input domain, %ld failed\n", checks, bad);
    GUARANTEE("C4.21 clip entry points wrong at the edges of the input domain", static_cast<double>(bad), 0.0);
}

// ---- C4.6 lead tests through a Locator.

void leadTiming(const Region& region, const char* id)
{
    using clock = std::chrono::steady_clock;
    const Locator loc(region);
    const Paths loops = region.paths();
    const Box b = region.bounds();
    const double ext = std::max(b.xmax - b.xmin, b.ymax - b.ymin);
    Rng rng(4242);
    Paths leads;
    for (int i = 0; i < 10000; ++i) {
        const Path& l = loops[static_cast<std::size_t>(rng.range(0, static_cast<int>(loops.size()) - 1))];
        const Point a = l.v[static_cast<std::size_t>(rng.range(0, static_cast<int>(l.v.size()) - 1))].p;
        const Point p0 = pt(a.x + rng.uniform(-0.01, 0.01) * ext, a.y + rng.uniform(-0.01, 0.01) * ext);
        const double ang = rng.uniform(0, 2 * kPi), len = 0.01 * ext;
        const Point p1 = pt(p0.x + len * cos(ang), p0.y + len * sin(ang));
        const Point p2 = pt(p1.x + len * cos(ang + 1.0), p1.y + len * sin(ang + 1.0));
        Path lead = genOpen({p0, p1, p2});
        lead.v[1].bulge = 0.4;
        leads.push_back(lead);
    }
    double best = HUGE_VAL;
    long in = 0, out = 0, both = 0;
    SlowdownProbe probe;   // reference loops between the timed runs (timing.h)
    for (int run = 0; run < 3; ++run) {
        probe.sample();
        in = out = both = 0;
        const auto t0 = clock::now();
        for (const Path& lead : leads) {
            const PathSides s = loc.sides(lead);
            in += s.inside ? 1 : 0;
            out += s.outside ? 1 : 0;
            both += s.inside && s.outside ? 1 : 0;
        }
        best = std::min(best, std::chrono::duration<double, std::micro>(clock::now() - t0).count());
    }
    probe.sample();
    std::printf("%s: %zu segments, 10000 leads: %.2f microseconds per lead (%ld with inside, %ld with "
                "outside, %ld crossing)\n",
                id, region.segmentCount(), best / 10000.0, in, out, both);
    CHECK(both > 0 && in > both && out > both);
    // The budget is that of a quiet reference PC (CAMCLIP_TIMING_GATES; timing.h):
    // within it the gate passes; over it, it fails there and is printed against it on a host that
    // is not quiet, as with the gates off.
    TIMING_GATE(std::string(id) + " sides() per lead [us]", best / 10000.0, 20.0, probe.slowdown());
}

void testLeadTiming()
{
    const std::string file = std::string(sampleDir()) + "/bird1.dxf";
    if (fileExists(file.c_str())) {
        DxfDrawing d;
        std::string error;
        if (readDxf(file, d, &error)) {
            Paths loops;
            for (const DxfContour& c : d.contours)
                if (c.path.closed)
                    loops.push_back(c.path);
            const Nesting n = nest(loops);
            leadTiming(regionOf(loops, n.parent), "C4.6 bird1");
        } else {
            CHECK_MSG(false, "bird1.dxf: " + error);
        }
    } else {
        SKIP("bird1.dxf is missing from the sample directory; only the stand-in is timed");
    }
    leadTiming(regionOf(Paths{genDigitisedOutline(1)}, {-1}), "C4.6 stand-in");
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 1, 300);
    testFixed();
    testLevels(args);
    testScaling(args);
    testWindowFixed();
    testNearPasses();
    testBands();
    testEarlyExit();
    testFlatArcs();
    testCallIndependence();
    testTinyBulges();
    testNearFullArcs();
    testNearFullMidSweep();
    testOverlapIndex();
    testBeyondDoubles();
    testCappedArcCost();
    testCoverCost();
    testHugeRegionEdges();
    testWholeDomain(args);
    testCoverDirect();
    testDomainEdges();
    testFar(args);
    testHistograms(args);
    testRandom(args, nullptr);
    testDeterminism(args);
    testLeadTiming();

    GUARANTEE(gid("P20.1 pieces not partitioning their path").c_str(), static_cast<double>(g_tally.partition), 0.0);
    GUARANTEE(gid("P20.2 middles disagreeing with locate").c_str(), static_cast<double>(g_tally.middles), 0.0);
    GUARANTEE(gid("G3 far samples on the wrong side").c_str(), static_cast<double>(g_tally.sideBad), 0.0);
    GUARANTEE(gid("P20.3 sides disagreeing with the pieces").c_str(), static_cast<double>(g_tally.sidesBad), 0.0);
    GUARANTEE(gid("P20.4 Locator differing from the plain forms").c_str(), static_cast<double>(g_tally.locatorBad), 0.0);
    GUARANTEE(gid("P20.4 clipInside / clipOutside not the selections").c_str(), static_cast<double>(g_tally.selectBad), 0.0);
    GUARANTEE(gid("P20.7 paths whose pieces depend on the other paths of the call").c_str(),
              static_cast<double>(g_tally.independentBad), 0.0);
    std::printf("%ld cases, %ld pieces (%ld Boundary), %ld samples farther than 4 eps checked, %ld nearer skipped\n",
                g_tally.cases, g_tally.pieces, g_tally.boundaryPieces, g_tally.farSamples,
                g_tally.nearSamples);
    return finish();
}
