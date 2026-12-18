#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Write arc-vs-polygon.svg: an arc and its offset, kept as arcs and flattened to chords.

The part is a slot (two half circles joined by two lines), offset outwards by a tool radius.
Left: the arcs stay arcs, and the offset of an arc is an arc on the same centre.
Right: the half circles are flattened to chords at a given arc tolerance, as a polygon library
needs, and the chords are offset with mitred corners. Every number in the picture is computed
here. Python standard library only:

    python docs/images/make_arc_vs_polygon.py            # writes docs/images/arc-vs-polygon.svg
"""
import math
import os
import sys

R = 12.0          # half-circle radius, mm
HALF = 15.0       # distance from the slot centre to each arc centre, mm
D = 4.0           # offset distance (tool radius), mm
TOL_DRAW = 1.0    # arc tolerance used for the drawing, mm (coarse, so the chords can be seen)
TOL_FINE = 0.01   # a typical CAM arc tolerance, mm, quoted in the caption

W, H = 900, 360
BLUE, ORANGE, INK, GREY, MUTE, RULE = "#1f5fd1", "#c2410c", "#101418", "#8a94a0", "#4b5563", "#d0d7de"
FONT = "system-ui,-apple-system,'Segoe UI',Helvetica,Arial,sans-serif"


def chords_for(r, tol, sweep=math.pi):
    """Chords over `sweep` so that no chord is further than `tol` from the arc."""
    theta_max = 2.0 * math.acos(1.0 - tol / r)
    n = math.ceil(sweep / theta_max - 1e-12)
    theta = sweep / n
    return n, theta, r * (1.0 - math.cos(theta / 2.0))


N, THETA, SAG = chords_for(R, TOL_DRAW)
N_FINE, THETA_FINE, SAG_FINE = chords_for(R, TOL_FINE)
MITRE_OUT = D * (1.0 / math.cos(THETA / 2.0) - 1.0)   # how far a mitred corner sits outside


def f(v):
    s = f"{v:.2f}".rstrip("0").rstrip(".")
    return "0" if s == "-0" else s


def slot_polygon(r):
    """Chord polygon of the slot, counter-clockwise, vertices on the arcs."""
    pts = []
    for cx, a0 in ((HALF, -math.pi / 2), (-HALF, math.pi / 2)):
        for i in range(N + 1):
            a = a0 + i * THETA
            pts.append((cx + r * math.cos(a), r * math.sin(a)))
    return pts


def offset_mitre(pts, d):
    """Offset a convex counter-clockwise polygon outwards by d with mitred corners."""
    n = len(pts)
    lines = []
    for i in range(n):
        (x0, y0), (x1, y1) = pts[i], pts[(i + 1) % n]
        L = math.hypot(x1 - x0, y1 - y0)
        nx, ny = (y1 - y0) / L, -(x1 - x0) / L          # outward normal for a CCW polygon
        lines.append(((x0 + d * nx, y0 + d * ny), (x1 - x0, y1 - y0)))
    out = []
    for i in range(n):
        (p, u), (q, v) = lines[i - 1], lines[i]
        den = u[0] * v[1] - u[1] * v[0]
        if abs(den) < 1e-12:
            out.append(q)
            continue
        t = ((q[0] - p[0]) * v[1] - (q[1] - p[1]) * v[0]) / den
        out.append((p[0] + t * u[0], p[1] + t * u[1]))
    return out


class View:
    """World mm (y up) to screen px; optional rotation about a centre for the close-ups."""

    def __init__(self, ox, oy, k, centre=(0.0, 0.0), angle=0.0, shift=(0.0, 0.0)):
        self.ox, self.oy, self.k = ox, oy, k
        self.c, self.shift = centre, shift
        self.cs, self.sn = math.cos(angle), math.sin(angle)

    def __call__(self, x, y):
        x, y = x - self.c[0], y - self.c[1]
        u, v = x * self.cs + y * self.sn, -x * self.sn + y * self.cs
        u, v = u - self.shift[0], v - self.shift[1]
        return self.ox + self.k * u, self.oy - self.k * v

    def poly(self, pts, close):
        s = "M" + " L".join(f"{f(a)} {f(b)}" for a, b in (self(*p) for p in pts))
        return s + (" Z" if close else "")

    def arc(self, cx, cy, r, a0, a1):
        """Counter-clockwise world arc from angle a0 to a1 (screen y is flipped, so sweep 0)."""
        x0, y0 = self(cx + r * math.cos(a0), cy + r * math.sin(a0))
        x1, y1 = self(cx + r * math.cos(a1), cy + r * math.sin(a1))
        large = 1 if (a1 - a0) > math.pi else 0
        return f"M{f(x0)} {f(y0)} A{f(r * self.k)} {f(r * self.k)} 0 {large} 0 {f(x1)} {f(y1)}"

    def slot(self, r):
        """The slot outline with true arcs: lines and half circles, one closed path."""
        p = lambda x, y: "{} {}".format(*map(f, self(x, y)))
        rk = f(r * self.k)
        return (f"M{p(-HALF, -r)} L{p(HALF, -r)} A{rk} {rk} 0 0 0 {p(HALF, r)} "
                f"L{p(-HALF, r)} A{rk} {rk} 0 0 0 {p(-HALF, -r)} Z")


def path(d, stroke, width, extra=""):
    return f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{width}" {extra}/>'


def text(x, y, s, size=13, fill=INK, weight=400, anchor="start"):
    return (f'<text x="{f(x)}" y="{f(y)}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
            f'text-anchor="{anchor}">{s}</text>')


def dim(x, y0, y1, label, colour, side=1):
    """A short vertical dimension from y0 to y1 at x with a label beside it."""
    a = 4
    out = [path(f"M{f(x)} {f(y0)} V{f(y1)}", colour, 1.2),
           path(f"M{f(x - a)} {f(y0)} H{f(x + a)} M{f(x - a)} {f(y1)} H{f(x + a)}", colour, 1.2)]
    out.append(text(x + side * 7, (y0 + y1) / 2 + 4, label, 12, colour, 600, "start" if side > 0 else "end"))
    return out


def panel(x0, title, sub, colour, chords):
    out = [text(x0 + 24, 38, title, 22, colour, 700), text(x0 + 24, 58, sub, 13, MUTE)]

    # Whole part.
    k = 3.9
    main = View(x0 + 140, 170, k)
    out.append(path(main.slot(R), GREY, 1, 'stroke-dasharray="3 3"') if chords else
               path(main.slot(R), INK, 2))
    if chords:
        poly = slot_polygon(R)
        off = offset_mitre(poly, D)
        out.append(path(main.slot(R + D), GREY, 1, 'stroke-dasharray="3 3"'))
        out.append(path(main.poly(poly, True), INK, 2))
        out.append(path(main.poly(off, True), colour, 2.2, 'stroke-linejoin="miter"'))
        out += [f'<circle cx="{f(a)}" cy="{f(b)}" r="2" fill="{INK}"/>' for a, b in (main(*p) for p in poly)]
    else:
        out.append(path(main.slot(R + D), colour, 2.2))
        cx, cy = main(HALF, 0)
        out.append(f'<circle cx="{f(cx)}" cy="{f(cy)}" r="2" fill="{INK}"/>')
        ex, ey = main(HALF + (R + D) * math.cos(-0.9), (R + D) * math.sin(-0.9))
        out.append(path(f"M{f(cx)} {f(cy)} L{f(ex)} {f(ey)}", MUTE, 0.8, 'stroke-dasharray="2 2"'))
        out.append(text((cx + ex) / 2 - 6, (cy + ey) / 2 + 2, f"r {f(R + D)}", 11, MUTE, 600, "end"))

    # Close-up of the chord from 0 to theta on the right half circle, radial direction up.
    mid = THETA / 2.0
    K = 26.0
    bx, by, bw, bh = x0 + 285, 82, 150, 176
    base = R * math.cos(THETA / 2.0)
    zoom = View(bx + bw / 2, by + bh - 22, K, centre=(HALF, 0.0), angle=mid - math.pi / 2, shift=(0.0, base))
    # The close-up's window, marked on the whole part.
    hu, v_lo, v_hi = bw / 2 / K, -22 / K, (bh - 22) / K
    corners = []
    for u, v in ((-hu, v_lo), (hu, v_lo), (hu, v_hi), (-hu, v_hi)):
        a = mid - math.pi / 2
        x = (u * math.cos(a) - (v + base) * math.sin(a)) + HALF
        y = (u * math.sin(a) + (v + base) * math.cos(a))
        corners.append((x, y))
    out.append(path(main.poly(corners, True), MUTE, 1))
    tx, ty = main(*corners[2])
    out.append(path(f"M{f(tx)} {f(ty)} L{f(bx)} {f(by)}", MUTE, 0.8, 'stroke-dasharray="2 3"'))
    clip = f"clip{x0}"
    out.append(f'<clipPath id="{clip}"><rect x="{bx}" y="{by}" width="{bw}" height="{bh}"/></clipPath>')
    out.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#f6f8fa" stroke="{MUTE}" stroke-width="1"/>')
    g = [f'<g clip-path="url(#{clip})">']
    a0, a1 = mid - 0.5, mid + 0.5
    if chords:
        g.append(path(zoom.arc(HALF, 0, R, a0, a1), GREY, 1.2, 'stroke-dasharray="4 3"'))
        g.append(path(zoom.arc(HALF, 0, R + D, a0, a1), GREY, 1.2, 'stroke-dasharray="4 3"'))
        poly = slot_polygon(R)
        off = offset_mitre(poly, D)
        g.append(path(zoom.poly(poly, False), INK, 2))
        g.append(path(zoom.poly(off, False), colour, 2.4))
        g += [f'<circle cx="{f(a)}" cy="{f(b)}" r="3" fill="{INK}"/>' for a, b in (zoom(*p) for p in poly)]
    else:
        g.append(path(zoom.arc(HALF, 0, R, a0, a1), INK, 2))
        g.append(path(zoom.arc(HALF, 0, R + D, a0, a1), colour, 2.4))
    g.append("</g>")
    out += g
    out.append(text(bx + bw - 6, by + 16, f"×{K / k:.1f}", 12, MUTE, 600, "end"))
    # Dimensions at the middle of the chord.
    cx = bx + bw / 2
    y_chord, y_arc = zoom(*(HALF + base * math.cos(mid), base * math.sin(mid)))[1], \
        zoom(*(HALF + R * math.cos(mid), R * math.sin(mid)))[1]
    y_off_chord = y_chord - D * K
    y_off_arc = y_arc - D * K
    if chords:
        out += dim(cx + 30, y_chord, y_arc, "s", INK)
        out += dim(cx + 30, y_off_chord, y_off_arc, "s", colour)
        out += dim(cx - 34, y_chord, y_off_chord, f"{f(D)} mm", MUTE, -1)
    else:
        out += dim(cx - 34, y_arc, y_off_arc, f"{f(D)} mm", MUTE, -1)
        out.append(text(cx + 8, (y_arc + y_off_arc) / 2 + 4, "chord error 0", 12, colour, 600))
    return out


def build():
    cam = panel(0, "CamClip", "Arcs stay arcs", BLUE, chords=False)
    poly = panel(450, "Polygon library", f"Arcs flattened to chords, arc tolerance {f(TOL_DRAW)} mm", ORANGE, chords=True)
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
        f'font-family="{FONT}" role="img" aria-label="An arc and its offset in CamClip, and the same '
        f'arc flattened to chords and offset in a polygon library">',
        f"<title>Arc-native offset against a flattened offset</title>",
        f'<rect x="0.5" y="0.5" width="{W - 1}" height="{H - 1}" rx="10" fill="#ffffff" stroke="{RULE}"/>',
        f'<path d="M450 20 V{H - 20}" stroke="{RULE}" stroke-width="1"/>',
    ]
    lines += cam + poly
    y = 292
    cap_cc = [
        f"Slot with r {f(R)} mm ends, offset {f(D)} mm: the offset ends are",
        f"arcs of r {f(R + D)} mm on the same centres. 2 arcs and 2 lines in,",
        "2 arcs and 2 lines out, with no chord error.",
    ]
    cap_pl = [
        f"Each half circle becomes {N} chords (chord angle θ = {f(math.degrees(THETA))}°). Sagitta",
        f"s = r(1 − cos θ/2) = {SAG:.2f} mm: the offset of the chords runs up to s",
        "inside the true offset, so the program must add s as a margin.",
        f"At {f(TOL_FINE)} mm: {N_FINE} chords per half circle, s = {SAG_FINE:.4f} mm.",
    ]
    for i, s in enumerate(cap_cc):
        lines.append(text(24, y + i * 18, s, 13, INK))
    for i, s in enumerate(cap_pl):
        lines.append(text(474, y - 10 + i * 18, s, 13, INK))
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "arc-vs-polygon.svg")
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(build())
    print(f"wrote {out}: {N} chords, theta {math.degrees(THETA):.2f} deg, sagitta {SAG:.4f} mm, "
          f"mitred corners {MITRE_OUT:.4f} mm outside; at {TOL_FINE} mm {N_FINE} chords, sagitta {SAG_FINE:.5f} mm")


if __name__ == "__main__":
    main()
