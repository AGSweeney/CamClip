// CamClip v1. SPDX-License-Identifier: MIT
//
// Differential test against Clipper2 2.0.1: contacts(A, B) of
// random pairs of pieces against the crossings Clipper2 finds between fine flattenings.
//
// Each piece is flattened with its vertices on the curve at the chord tolerance e and closed
// into a ring (an arc by its chord, a line by a far apex). The exclusive-or of the two rings
// has a vertex wherever the two boundaries cross. A vertex of the result that lies within
// e + 2 g of both exact curves (g the Clipper2 grid) is a witness of a crossing of the pieces
// (Clipper2 rounds the input vertices onto its grid and the computed crossing again, each by
// up to g / sqrt 2);
// the closing edges keep away from the other piece, because the cases are generic: every end
// of a piece is far from the other piece, the curves cross at 0.1 rad or more, and they have
// no near tangency.
//
//   D2.1  every contact of the kernel has a witness within (e + 2 g) / sin(phi / 2) + eps,
//         phi the angle of the crossing (a point within d of both curves lies within
//         d / sin(phi / 2) of their crossing; the bracket states e + g, which holds for a
//         crossing at a right angle and one rounding of the grid)
//   D2.2  every witness has a contact of the kernel within the same distance
//   D2.3  the kernel finds crossings only (no end contact, touch or overlap in generic cases)
//         and no point fails its residual check
//
// Clipper2 sees only the flattened rings.

#include <cmath>
#include <cstdio>
#include <vector>

#include "camclip/options.h"
#include "camclip/polyline.h"
#include "camclip/types.h"
#include "check.h"
#include "clipper_oracle.h"
#include "contact_oracle.h"
#include "gen.h"
#include "geom/arcmath.h"
#include "geom/curve.h"
#include "geom/primdist.h"
#include "kernel/contacts.h"

using namespace camclip;
using namespace camclip::test;

namespace {

Point pt(double x, double y)
{
    Point p;
    p.x = x;
    p.y = y;
    return p;
}

struct Piece {
    Point     a, b;
    double    bulge = 0.0;
    detail::Curve curve;
    RefCurve  ref;
    double    length = 0.0;
};

Piece makePiece(Point a, Point b, double bulge)
{
    Piece p;
    p.a = a;
    p.b = b;
    p.bulge = bulge;
    p.curve = detail::makeCurve(a, b, bulge);
    p.ref = refCurveOf(a, b, bulge);
    p.length = detail::segLength(a, b, bulge);
    return p;
}

Path pathOf(const Piece& p)
{
    Path path;
    Vertex v0, v1;
    v0.p = p.a;
    v0.bulge = p.bulge;
    v1.p = p.b;
    path.v.push_back(v0);
    path.v.push_back(v1);
    path.closed = false;
    return path;
}

Ring ringOf(const Piece& p, double e, double apexDistance)
{
    Ring ring = flatten(pathOf(p), e, ChordSide::Inside);
    if (p.bulge == 0.0) {
        // A line: a triangle with a far apex on its left.
        const double dx = p.b.x - p.a.x, dy = p.b.y - p.a.y;
        const double len = std::hypot(dx, dy);
        ring.push_back(pt(0.5 * (p.a.x + p.b.x) - dy / len * apexDistance,
                          0.5 * (p.a.y + p.b.y) + dx / len * apexDistance));
    }
    return ring;
}

bool nearPiece(const Piece& p, Point v, double tol)
{
    if (!(std::fabs(refSd(p.ref, v.x, v.y)) <= tol))
        return false;
    RealL s = refParam(p.ref, v.x, v.y);
    if (p.ref.arc && s < -0.5L * p.length)
        s += 2.0L * 3.14159265358979323846264338327950288L * p.ref.r;
    return s >= -10.0L * tol && s <= p.length + 10.0L * tol;
}

// Points of the two curves where they are closest without crossing (line and circle: on the
// normal through the centre; two circles: on the line of the centres), if they lie on both
// pieces: the gap there. Infinite if there is none.
double nearTangency(const Piece& A, const Piece& B)
{
    const RefCurve& a = A.ref;
    const RefCurve& b = B.ref;
    double best = HUGE_VAL;
    // (x1, y1) on the curve of A, (x2, y2) on that of B; counted if each is on its piece.
    auto consider = [&](RealL x1, RealL y1, RealL x2, RealL y2) {
        const Point p1 = pt(static_cast<double>(x1), static_cast<double>(y1));
        const Point p2 = pt(static_cast<double>(x2), static_cast<double>(y2));
        if (detail::distPointSeg(A.a, A.b, A.bulge, p1) > 1e-6 || detail::distPointSeg(B.a, B.b, B.bulge, p2) > 1e-6)
            return;
        const double d = static_cast<double>(std::sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2)));
        if (d < best)
            best = d;
    };
    if (!a.arc && !b.arc)
        return best;
    if (!a.arc || !b.arc) {
        const RefCurve& line = a.arc ? b : a;
        const RefCurve& arc = a.arc ? a : b;
        const RealL nx = -line.uy, ny = line.ux;
        const RealL h = (arc.cx - line.ax) * nx + (arc.cy - line.ay) * ny;
        const RealL fx = arc.cx - h * nx, fy = arc.cy - h * ny;
        const RealL sg = h >= 0 ? -1.0L : 1.0L;
        const RealL px = arc.cx + sg * arc.r * nx, py = arc.cy + sg * arc.r * ny;
        if (a.arc)
            consider(px, py, fx, fy);
        else
            consider(fx, fy, px, py);
        return best;
    }
    const RealL dx = b.cx - a.cx, dy = b.cy - a.cy;
    const RealL D = std::sqrt(dx * dx + dy * dy);
    if (D == 0)
        return best;
    const RealL ux = dx / D, uy = dy / D;
    for (int i = -1; i <= 1; i += 2)
        for (int j = -1; j <= 1; j += 2)
            consider(a.cx + i * a.r * ux, a.cy + i * a.r * uy, b.cx + j * b.r * ux, b.cy + j * b.r * uy);
    return best;
}

RealL sinHalf(const Piece& A, const Piece& B, Point p)
{
    RealL ax, ay, bx, by;
    refTangent(A.ref, p.x, p.y, ax, ay);
    refTangent(B.ref, p.x, p.y, bx, by);
    RealL c = std::fabs(ax * bx + ay * by);
    if (c > 1)
        c = 1;
    return std::sqrt(0.5L * (1 - c));
}

Piece randomPiece(Rng& rng, double S)
{
    Point a, b;
    do {
        a = pt(rng.uniform(-S, S), rng.uniform(-S, S));
        b = pt(rng.uniform(-S, S), rng.uniform(-S, S));
    } while (std::hypot(b.x - a.x, b.y - a.y) < 0.05 * S);
    double bulge = 0.0;
    if (rng.coin(0.6)) {
        bulge = rng.uniform(-1.0, 1.0);
        if (std::fabs(bulge) < 1e-2)
            bulge = 0.0;
    }
    return makePiece(a, b, bulge);
}

} // namespace

int main(int argc, char** argv)
{
    const Args args = parseArgs(argc, argv, 3, 3000);
    std::printf("Clipper2 %s\n", c2Version());
    Rng rng(args.seed);
    const double S = 50.0;
    const int precision = 6;
    const double g = c2Grid(precision);
    const double e = 1e-6;
    const double far = 1000.0 * (e + g);
    const Box box = {-S, -S, S, S};
    const double eps = tolerance(box);
    long done = 0, tries = 0, witnesses = 0, contactsSeen = 0;
    long nearEnd = 0, tangent = 0, shallow = 0;
    double minSh = 1.0;
    while (done < args.count && tries < 50 * args.count) {
        ++tries;
        const Piece A = randomPiece(rng, S);
        const Piece B = randomPiece(rng, S);
        // Generic only: ends far from the other piece, no near tangency.
        if (detail::distPointSeg(B.a, B.b, B.bulge, A.a) < far || detail::distPointSeg(B.a, B.b, B.bulge, A.b) < far ||
            detail::distPointSeg(A.a, A.b, A.bulge, B.a) < far || detail::distPointSeg(A.a, A.b, A.bulge, B.b) < far) {
            ++nearEnd;
            continue;
        }
        if (nearTangency(A, B) < far) {
            ++tangent;
            continue;
        }
        const detail::ContactPiece pa = detail::pieceOfSegment(A.curve, A.a, A.b, A.length, 1);
        const detail::ContactPiece pb = detail::pieceOfSegment(B.curve, B.a, B.b, B.length, 2);
        const detail::ContactResult r = detail::contacts(pa, pb, eps);
        bool steep = true;
        for (int i = 0; i < r.count; ++i) {
            const double sh = static_cast<double>(sinHalf(A, B, r.c[i].p));
            minSh = std::fmin(minSh, sh);
            if (sh < std::sin(0.05))
                steep = false;
        }
        if (!steep) {
            ++shallow;
            continue;
        }
        ++done;
        int notCross = r.overlaps;
        for (int i = 0; i < r.count; ++i)
            notCross += r.c[i].kind != detail::ContactKind::Cross;
        GUARANTEE("D2.3 non-crossings in generic cases", notCross, 0);
        GUARANTEE("D2.3 residual failures", r.residualFailures, 0);

        const Rings ra = {ringOf(A, e, 4 * S)}, rb = {ringOf(B, e, 4 * S)};
        const Rings x = c2Boolean(C2Op::Xor, ra, rb, C2Fill::EvenOdd, precision);
        std::vector<Point> wit;
        for (const Ring& ring : x)
            for (const Point& v : ring)
                if (nearPiece(A, v, e + 2 * g) && nearPiece(B, v, e + 2 * g))
                    wit.push_back(v);
        witnesses += static_cast<long>(wit.size());
        contactsSeen += r.count;
        for (int i = 0; i < r.count; ++i) {
            const Point p = r.c[i].p;
            const double sh = static_cast<double>(sinHalf(A, B, p));
            double best = HUGE_VAL;
            for (const Point& v : wit)
                best = std::fmin(best, std::hypot(v.x - p.x, v.y - p.y));
            if (!GUARANTEE("D2.1 contact to a witness", best * sh, e + 2 * g + eps * sh)) {
                double nearest = HUGE_VAL;
                Point nv = pt(0, 0);
                for (const Ring& ring : x)
                    for (const Point& v : ring)
                        if (std::hypot(v.x - p.x, v.y - p.y) < nearest) {
                            nearest = std::hypot(v.x - p.x, v.y - p.y);
                            nv = v;
                        }
                std::printf("  D2.1: A (%.9g %.9g)-(%.9g %.9g) b %.6g, B (%.9g %.9g)-(%.9g %.9g) b %.6g; "
                            "contact (%.9g %.9g); nearest vertex %.3g away, sd %.3g %.3g; %zu rings\n",
                            A.a.x, A.a.y, A.b.x, A.b.y, A.bulge, B.a.x, B.a.y, B.b.x, B.b.y, B.bulge, p.x, p.y,
                            nearest, static_cast<double>(refSd(A.ref, nv.x, nv.y)),
                            static_cast<double>(refSd(B.ref, nv.x, nv.y)), x.size());
            }
        }
        for (const Point& v : wit) {
            double best = HUGE_VAL;
            for (int i = 0; i < r.count; ++i) {
                const Point p = r.c[i].p;
                const double sh = static_cast<double>(sinHalf(A, B, p));
                best = std::fmin(best, std::hypot(v.x - p.x, v.y - p.y) * sh);
            }
            GUARANTEE("D2.2 witness to a contact", best, e + 2 * g + eps);
        }
    }
    std::printf("rejected: %ld with an end near the other piece, %ld near tangent, %ld crossing under "
                "0.1 rad; smallest sin(phi / 2) %.3g\n", nearEnd, tangent, shallow, minSh);
    std::printf("%ld generic pairs (%ld tried), %ld contacts, %ld Clipper2 witnesses\n", done, tries,
                contactsSeen, witnesses);
    CHECK(done == args.count);
    CHECK(contactsSeen > done / 8);
    return finish();
}
