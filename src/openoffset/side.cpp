// CamClip v1. SPDX-License-Identifier: MIT
//
// offsetSide: the valid part of the raw curve on one side of an
// open path, as open paths in the order and direction of the source, and the tags of the source
// segments none of whose offset survived.
//
// The path Q is the source itself for delta < 0 (the right side) and the source reversed for
// delta > 0 (the right of the reversed path is the left of the source). Q walked there and back
// is the source loop of openoffset_impl.h; its raw curve at d = |delta| + bias on the right
// (step 1 of the offset, without the reductions of step 2, so that its elements stay in the order of
// the walk and none is cut or replaced) holds, on the way out, the offsets of the segments of Q
// and the joins at its interior vertices on the right: the candidates. The way back, the caps and
// the connectors are the rest of the raw curve, which goes in so that every change of validity is
// a meeting point (fact 3 of the offset: validity along a raw piece changes only where the border
// between clear and covered crosses it, and that border lies on the raw curve, fact 1).
//
// Instead of a noding of the whole raw curve, each candidate is cut at the points
// where it meets any other element of the raw curve: the contact kernel on the pairs
// of kernel pieces whose boxes come within eps, found with a box tree. No faces are needed, only
// the cuts along the candidates (the offsets and joins on the way out, and the connectors of at
// most 4 eps there). Each stretch between two consecutive cuts is valid where its least exact
// distance from the source (sourceDistance) keeps the limit of C8 (the vote of step 4: d - 5/2 eps
// with safeSide, d - 3/2 eps without), consecutive valid stretches of one element are merged, and every
// merged stretch, as the output segment it becomes, is measured exactly against the source
// (sourceDistance, OffsetCheck::Exact of 6.3 step 6): it must keep |delta| with safeSide (G4) and
// |delta| - 3 eps without. A stretch that fails is halved until its parts pass (each part that
// still fails at the depth limit is left out and counted in Report::rejectedEdges, Status::Repaired);
// so every point of every piece keeps the bound by construction, whatever the kernel's cuts.
//
// A cut is written at the meeting point the kernel computed (the same doubles from both pieces of
// the pair: contacts() is symmetric bit for bit), so the valid stretch before a crossing and the
// one after it on the other element share their end point, and consecutive valid stretches whose
// ends are the same point are one piece: a self-intersection of the offset (at a concave vertex,
// or a global one where the path comes back near itself) is crossed as the valid curve crosses it.
// A piece segment of at most eps then goes into a neighbouring line.

#include <algorithm>
#include <cmath>

#include "core/pathops.h"
#include "geom/curve.h"
#include "geom/primdist.h"
#include "kernel/contacts.h"
#include "openoffset/openoffset_impl.h"
#include "core/fpenv.h"

namespace camclip {

namespace {

using namespace detail;

// A kernel piece of a raw element: the element itself, or one half of an arc over a quarter turn
// (the kernel takes arcs of at most half a turn; a cusp join can exceed half a turn by rounding).
struct KPiece {
    Curve        cv;
    Point        p0, p1;     // local frame
    double       len = 0.0;
    double       f0 = 0.0, f1 = 1.0;   // the fraction of the element it spans
    std::int32_t elem = -1;
};

// A cut of a candidate element: its fraction, and the point to write there (a meeting point of
// the kernel, the same doubles from both pieces) if one is known.
struct Cut {
    double f = 0.0;
    Point  p;
    bool   hasPoint = false;
};

struct Part {
    Point  a, b;
    double bulge = 0.0;
    Tag    tag;
    std::int32_t item = -1;
    bool   offset = false;
};

Point toLocal(Point p, Point o) { return pt(p.x - o.x, p.y - o.y); }

} // namespace

SideOffset offsetSide(const Path& openPath, double delta, const OffsetOptions& opt, Report* report)
{
    const detail::ExtendedPrecision precision;   // the library's FP environment (fpenv.h)
    SideOffset out;
    Report rep;
    auto finish = [&]() {
        out.status = rep.status;
        if (report)
            *report = rep;
        return out;
    };
    if (!inDomain(openPath) || !inDomain(opt) || openPath.closed || !std::isfinite(delta) ||
        std::fabs(delta) > kDomainLimit) {
        rep.status = Status::InvalidInput;
        return finish();
    }
    if (openPath.v.empty())
        return finish();
    const Box bounds = openBounds(Paths(1, openPath));
    {
        const Box g = BoxTree::grown(bounds, std::fabs(delta));
        if (std::fabs(g.xmin) > kDomainLimit || std::fabs(g.xmax) > kDomainLimit ||
            std::fabs(g.ymin) > kDomainLimit || std::fabs(g.ymax) > kDomainLimit) {
            rep.status = Status::InvalidInput;
            return finish();
        }
    }
    const double eps = openEps(bounds, delta, opt);
    rep.eps = eps;
    Path P;
    int chorded = 0;
    if (normalizePath(openPath, eps, P, &chorded) == Status::InvalidInput) {
        rep.status = Status::InvalidInput;
        return finish();
    }
    rep.chordedArcs = chorded;
    const std::size_t m = segCount(P);
    if (m == 0)
        return finish();   // a point has no sides
    // The segment of openPath that each segment of P comes from. normalizePath splits an arc over
    // half a turn in two, chords an arc above the radius cap and removes a segment of eps / 2 or
    // less, so segment j of P is not segment j of the source, and one source segment can be many
    // of P. normalizePath reads no tag: on the path with the source segment
    // numbers as tags it gives the same segments, carrying their numbers.
    const std::size_t sourceSegs = segCount(openPath);
    std::vector<std::size_t> sourceOf(m);
    {
        Path numbered = openPath;
        for (std::size_t j = 0; j < numbered.v.size(); ++j)
            numbered.v[j].tag.seg = static_cast<std::int32_t>(std::min(j, sourceSegs - 1));
        Path N;
        normalizePath(numbered, eps, N);
        const bool sameSegments = N.v.size() == P.v.size();
        for (std::size_t j = 0; j < m; ++j)
            sourceOf[j] = sameSegments ? static_cast<std::size_t>(N.v[j].tag.seg) : std::min(j, sourceSegs - 1);
    }
    const double ad = std::fabs(delta);
    if (delta == 0.0 || (!opt.safeSide && ad <= 3.0 * eps)) {
        // The path itself: within 3 eps of the offset without safeSide (as offset() returns the
        // region), and at distance 0 = |delta| for delta = 0.
        out.pieces.push_back(P);
        return finish();
    }
    const bool left = delta > 0.0;
    const Path Q = left ? reversedPath(P) : P;
    const double bias = opt.safeSide ? 4.0 * eps : 0.0;
    rep.bias = bias;
    const double d = ad + bias;
    OpenInput in;
    in.open.push_back(Q);
    OffsetSource src;
    buildOpenSource(in, src);
    RawCurve raw;
    buildRawCurve(src, d, +1, eps, false, raw);
    if (raw.loops.empty()) {
        for (std::size_t j = 0; j < sourceSegs; ++j)
            out.dropped.push_back(openPath.v[j].tag);
        return finish();
    }
    const std::vector<camclip::Vertex>& L = raw.loops[0].v;
    const std::size_t ne = L.size();
    auto elemSeg = [&](std::size_t k) {
        Seg s;
        s.a = L[k].p;
        s.b = L[(k + 1) % ne].p;
        s.bulge = L[k].bulge;
        return s;
    };
    auto candidate = [&](std::size_t k) {
        const RawElem& e = raw.elem[k];
        if (e.item < 0)
            return false;
        const std::size_t it = static_cast<std::size_t>(e.item);
        if (e.kind == RawConnector) {
            // A connector of at most 4 eps on the way out: the chord that buildRawCurve puts at
            // a vertex whose turn is zero to rounding (a line meeting a tangent arc, a collinear
            // break) when the rounded turn comes out towards the side, or at a nearly flat
            // concave vertex, or an inverted arc that collapsed to a point. Its ends are the ends
            // of the elements on either side, so without it the valid curve would stop there and
            // start again up to 4 eps away; it is a candidate like any
            // other and its stretches are voted and measured as such. Every point of it is within
            // 2 eps of an end, so within 2 eps of the elementary offset (S2).
            if (it >= m)
                return false;
            const Seg s = elemSeg(k);
            return dist(s.a, s.b) <= 4.0 * eps;
        }
        return (e.kind == RawOffset && it < m) || (e.kind == RawJoin && it + 1 < m);
    };

    // The kernel pieces of every element, in the local frame about the middle of the work.
    const Box work = BoxTree::grown(src.bounds, d);
    const Point origin = pt(0.5 * work.xmin + 0.5 * work.xmax, 0.5 * work.ymin + 0.5 * work.ymax);
    std::vector<KPiece> kp;
    kp.reserve(2 * ne);
    std::vector<std::int32_t> firstPiece(ne + 1, 0);
    for (std::size_t k = 0; k < ne; ++k) {
        firstPiece[k] = static_cast<std::int32_t>(kp.size());
        const Seg s = elemSeg(k);
        if (same(s.a, s.b))
            continue;
        auto add = [&](Point a, Point b, double bulge, double f0, double f1) {
            const Point la = toLocal(a, origin), lb = toLocal(b, origin);
            if (same(la, lb))
                return;
            KPiece q;
            q.cv = makeCurve(la, lb, bulge);
            q.p0 = la;
            q.p1 = lb;
            q.len = segLength(la, lb, bulge);
            q.f0 = f0;
            q.f1 = f1;
            q.elem = static_cast<std::int32_t>(k);
            if (q.len > 0.0)
                kp.push_back(q);
        };
        if (std::fabs(s.bulge) > 0.41421356237309503) {
            const Point apex = arcApex(s.a, s.b, s.bulge);
            const double hb = halfBulge(s.bulge);
            add(s.a, apex, hb, 0.0, 0.5);
            add(apex, s.b, hb, 0.5, 1.0);
        } else {
            add(s.a, s.b, s.bulge, 0.0, 1.0);
        }
    }
    firstPiece[ne] = static_cast<std::int32_t>(kp.size());
    std::vector<Box> boxes(kp.size());
    for (std::size_t i = 0; i < kp.size(); ++i) {
        const KPiece& q = kp[i];
        const Seg s = elemSeg(static_cast<std::size_t>(q.elem));
        // The box of the piece itself (local): a half of an arc has half the bulge.
        const double bu = (q.f0 == 0.0 && q.f1 == 1.0) ? s.bulge : halfBulge(s.bulge);
        boxes[i] = BoxTree::grown(segBounds(q.p0, q.p1, bu), eps);
    }
    BoxTree tree;
    if (!boxes.empty())
        tree.build(boxes);
    auto pieceOf = [&](std::size_t i) {
        const KPiece& q = kp[i];
        return pieceOfSegment(q.cv, q.p0, q.p1, q.len, static_cast<std::int32_t>(i));
    };

    // The limits: the vote of step 4 at the limit of C8, and the bound of the
    // guarantee for the exact measure of the output.
    const double voteLimit = d - (opt.safeSide ? 2.5 : 1.5) * eps;
    const double outLimit = opt.safeSide ? ad : ad - 3.0 * eps;
    std::vector<Part> parts;
    std::vector<std::uint8_t> survived(m, 0);
    std::vector<Cut> cuts;
    int rejected = 0;
    for (std::size_t k = 0; k < ne; ++k) {
        if (!candidate(k))
            continue;
        const Seg s = elemSeg(k);
        if (same(s.a, s.b))
            continue;
        const RawElem& e = raw.elem[k];
        cuts.clear();
        for (std::int32_t i = firstPiece[k]; i < firstPiece[k + 1]; ++i) {
            const std::size_t ui = static_cast<std::size_t>(i);
            const ContactPiece A = pieceOf(ui);
            const KPiece& qa = kp[ui];
            tree.overlaps(boxes[ui], [&](std::int32_t j) {
                const std::size_t uj = static_cast<std::size_t>(j);
                if (kp[uj].elem == qa.elem)
                    return;
                const ContactResult r = contacts(A, pieceOf(uj), eps);
                for (int c = 0; c < r.count; ++c) {
                    Cut cut;
                    cut.f = qa.f0 + (qa.f1 - qa.f0) * (r.c[c].tA / qa.len);
                    cut.p = add(r.c[c].p, origin);
                    cut.hasPoint = true;
                    cuts.push_back(cut);
                }
                for (int o = 0; o < r.overlaps; ++o)
                    for (const double t : {r.o[o].tA0, r.o[o].tA1}) {
                        Cut cut;
                        cut.f = qa.f0 + (qa.f1 - qa.f0) * (t / qa.len);
                        cuts.push_back(cut);
                    }
            });
        }
        // The cuts in order, the ends of the element first and last; equal fractions are one cut
        // (the one with a point), and a cut whose point is that of the cut before is dropped.
        Cut c0, c1;
        c0.f = 0.0;
        c0.p = s.a;
        c0.hasPoint = true;
        c1.f = 1.0;
        c1.p = s.b;
        c1.hasPoint = true;
        std::sort(cuts.begin(), cuts.end(), [](const Cut& x, const Cut& y) {
            return x.f < y.f || (x.f == y.f && x.hasPoint && !y.hasPoint);
        });
        std::vector<Cut> b;
        b.push_back(c0);
        for (const Cut& c : cuts) {
            if (!(c.f > 0.0 && c.f < 1.0) || c.f == b.back().f)
                continue;
            Cut x = c;
            if (!x.hasPoint) {
                x.p = pointOnSeg(s.a, s.b, s.bulge, x.f);
                x.hasPoint = true;
            }
            if (same(x.p, b.back().p) || same(x.p, s.b))
                continue;
            b.push_back(x);
        }
        b.push_back(c1);
        // The valid stretches, merged.
        std::vector<std::uint8_t> valid(b.size() - 1, 0);
        for (std::size_t i = 0; i + 1 < b.size(); ++i) {
            // The vote is on the least distance of the whole stretch, not of its middle: between
            // two cuts the stretch is clear or covered throughout (fact 3), and a covered stretch
            // next to a crossing at a shallow angle goes into the cover linearly from 0 at the
            // crossing, so its middle can keep the limit while its far end does not.
            Seg st;
            st.a = b[i].p;
            st.b = b[i + 1].p;
            st.bulge = s.bulge == 0.0 ? 0.0 : partBulge(s.bulge, b[i + 1].f - b[i].f);
            valid[i] = sourceSegCloser(src, st, d, voteLimit, -1) ? 0 : 1;
        }
        Tag tag = e.kind == RawOffset ? src.tag[static_cast<std::size_t>(e.item)]
                                      : src.tag[static_cast<std::size_t>(left ? e.item + 1 : e.item)];
        tag.kind = e.kind == RawOffset ? SegKind::Offset : SegKind::Join;
        tag.flags = 0;
        // The exact measure of a stretch as the output segment it becomes, halved where it fails.
        auto emit = [&](double fa, Point pa, double fb, Point pb) {
            struct Item {
                double fa, fb;
                Point  pa, pb;
                int    depth;
            };
            std::vector<Item> stack;
            std::vector<Part> kept;
            stack.push_back(Item{fa, fb, pa, pb, 0});
            while (!stack.empty()) {
                const Item it = stack.back();
                stack.pop_back();
                Part p;
                p.a = it.pa;
                p.b = it.pb;
                p.bulge = s.bulge == 0.0 ? 0.0 : partBulge(s.bulge, it.fb - it.fa);
                p.tag = tag;
                p.item = e.item;
                p.offset = e.kind == RawOffset;
                if (same(p.a, p.b))
                    continue;
                Seg q;
                q.a = p.a;
                q.b = p.b;
                q.bulge = p.bulge;
                if (!sourceSegCloser(src, q, d, outLimit, -1)) {
                    kept.push_back(p);
                    continue;
                }
                if (it.depth >= 24) {
                    ++rejected;
                    continue;
                }
                const double fm = 0.5 * (it.fa + it.fb);
                const Point pm = pointOnSeg(s.a, s.b, s.bulge, fm);
                // Last in, first out: the second half below the first.
                stack.push_back(Item{fm, it.fb, pm, it.pb, it.depth + 1});
                stack.push_back(Item{it.fa, fm, it.pa, pm, it.depth + 1});
            }
            for (const Part& p : kept)
                parts.push_back(p);
            if (!kept.empty() && e.kind == RawOffset)
                survived[static_cast<std::size_t>(e.item)] = 1;
        };
        std::size_t i = 0;
        while (i < valid.size()) {
            if (!valid[i]) {
                ++i;
                continue;
            }
            std::size_t j = i + 1;
            while (j < valid.size() && valid[j])
                ++j;
            emit(b[i].f, b[i].p, b[j].f, b[j].p);
            i = j;
        }
    }
    // The pieces: consecutive parts whose ends are the same point are one piece.
    Path cur;
    // A segment of a piece no longer than eps (a join or connector at a vertex whose turn is zero
    // to rounding, or the end of a cut) goes into a neighbouring line: the vertex between them is
    // removed and the merged segment is measured exactly again, so the bound still holds by
    // construction; the ends of the piece never move. A merge that fails the measure is
    // not made.
    auto mergeTiny = [&](Path& pc) {
        std::size_t i = 0;
        while (pc.v.size() > 2 && i + 1 < pc.v.size()) {
            if (dist(pc.v[i].p, pc.v[i + 1].p) > eps) {
                ++i;
                continue;
            }
            // Into the line before (vertex i goes), else into the line after (vertex i + 1 goes); an
            // arc keeps its ends, so that its centre stays where G7 puts it.
            bool merged = false;
            if (i > 0 && pc.v[i - 1].bulge == 0.0) {
                Seg q;
                q.a = pc.v[i - 1].p;
                q.b = pc.v[i + 1].p;
                q.bulge = pc.v[i - 1].bulge;
                if (!same(q.a, q.b) && !sourceSegCloser(src, q, d, outLimit, -1)) {
                    pc.v.erase(pc.v.begin() + static_cast<std::ptrdiff_t>(i));
                    merged = true;
                }
            }
            if (!merged && i + 2 < pc.v.size() && pc.v[i + 1].bulge == 0.0) {
                Seg q;
                q.a = pc.v[i].p;
                q.b = pc.v[i + 2].p;
                q.bulge = pc.v[i + 1].bulge;
                if (!same(q.a, q.b) && !sourceSegCloser(src, q, d, outLimit, -1)) {
                    pc.v[i].bulge = pc.v[i + 1].bulge;
                    pc.v[i].tag = pc.v[i + 1].tag;
                    pc.v.erase(pc.v.begin() + static_cast<std::ptrdiff_t>(i + 1));
                    merged = true;
                }
            }
            if (!merged)
                ++i;
        }
    };
    auto flush = [&]() {
        if (cur.v.size() >= 2) {
            mergeTiny(cur);
            out.pieces.push_back(cur);
        }
        cur = Path();
    };
    for (const Part& p : parts) {
        if (cur.v.empty() || !same(cur.v.back().p, p.a)) {
            flush();
            camclip::Vertex v;
            v.p = p.a;
            cur.v.push_back(v);
        }
        cur.v.back().bulge = p.bulge;
        cur.v.back().tag = p.tag;
        camclip::Vertex w;
        w.p = p.b;
        w.tag = p.tag;
        cur.v.push_back(w);
    }
    flush();
    if (left) {
        std::reverse(out.pieces.begin(), out.pieces.end());
        for (Path& p : out.pieces)
            p = reversedPath(p);
    }
    // The segments of the source none of whose offset survived, in source order, each once with
    // its own tag: a source segment survives when the offset of any of its segments of P does
    // (segment j of P is segment m - 1 - j of Q when Q is reversed); one removed by normalizePath
    // has no offset and is dropped.
    std::vector<std::uint8_t> sourceSurvived(sourceSegs, 0);
    for (std::size_t j = 0; j < m; ++j) {
        const std::size_t q = left ? m - 1 - j : j;
        if (survived[q])
            sourceSurvived[sourceOf[j]] = 1;
    }
    for (std::size_t j = 0; j < sourceSegs; ++j)
        if (!sourceSurvived[j])
            out.dropped.push_back(openPath.v[j].tag);
    rep.rejectedEdges = rejected;
    rep.status = rejected > 0 ? Status::Repaired : Status::Ok;
    return finish();
}

} // namespace camclip
