# G-code Trim: writes the made-up sample files of this folder. SPDX-License-Identifier: MIT
#
#   python make_samples.py
#
# part.dxf               outer loop with arcs (LWPOLYLINE with bulges, mm) and one round hole
# facing.nc              facing raster in G1, G2/G3 arcs (I J and R form), a full circle, a
#                        ramp, an incremental (G91) stretch; mm
# facing_inch.nc         the same program in inch (G20), for the unit conversion
# profile_and_face.nc    a closed profile pass (the boundary from the program) and a facing
#                        raster over the whole stock
import math, os

HERE = os.path.dirname(os.path.abspath(__file__))


def f(v, d=4):
    s = "%.*f" % (d, v)
    return "0." + "0" * d if s == "-0." + "0" * d else s


# ---- part.dxf ---------------------------------------------------------------------------------

def q(sweep_deg):
    return math.tan(math.radians(sweep_deg) / 4.0)


outer = [  # (x, y, bulge of the segment that starts here)
    (20, 10, 0), (100, 10, q(90)), (110, 20, q(60)), (110, 60, q(90)), (100, 70, 0),
    (20, 70, q(90)), (10, 60, 0), (10, 20, q(90)),
]


def dxf_text():
    g = []

    def add(code, value):
        g.append("%d\n%s\n" % (code, value))
    add(0, "SECTION"); add(2, "HEADER")
    add(9, "$INSUNITS"); add(70, 4)
    add(0, "ENDSEC")
    add(0, "SECTION"); add(2, "ENTITIES")
    add(0, "LWPOLYLINE"); add(8, "PART"); add(90, len(outer)); add(70, 1)
    for x, y, b in outer:
        add(10, f(x, 6)); add(20, f(y, 6))
        if b:
            add(42, "%.12f" % b)
    add(0, "CIRCLE"); add(8, "PART"); add(10, "40.0"); add(20, "40.0"); add(30, "0.0"); add(40, "10.0")
    add(0, "LINE"); add(8, "NOTES"); add(10, "0.0"); add(20, "-5.0"); add(11, "30.0"); add(21, "-5.0")
    add(0, "ENDSEC"); add(0, "EOF")
    return "".join(g)


# ---- programs ---------------------------------------------------------------------------------

def facing_program(scale=1.0, inch=False, profile=False):
    d = 5 if inch else 4
    s = scale

    def c(v):
        return f(v * s, d)
    L = []
    L.append("%")
    L.append("(made-up sample for gcode_trim: facing, arcs, full circle)")
    L.append("G90 G17 G94 G91.1 " + ("G20" if inch else "G21"))
    L.append("T1 M6 (6 mm flat end mill)")
    L.append("S12000 M3")
    L.append("G0 Z" + c(5))
    if profile:
        # Profile pass at Z-2 around a rounded rectangle, climb, G1 and G3, with a lead-in.
        L.append("(profile pass)")
        L.append("G0 X" + c(15) + " Y" + c(5))
        L.append("G1 Z" + c(-2) + " F" + f(250 * s, 1))
        L.append("G1 X" + c(15) + " Y" + c(15) + " F" + f(900 * s, 1))  # lead-in
        pts = [(15, 15), (105, 15), (105, 65), (15, 65)]
        # corners radius 8: go around counter-clockwise starting mid-bottom
        r = 8.0
        L.append("G1 X" + c(23) + " Y" + c(15))
        L.append("G1 X" + c(97) + " Y" + c(15))
        L.append("G3 X" + c(105) + " Y" + c(23) + " I" + c(0) + " J" + c(8))
        L.append("G1 X" + c(105) + " Y" + c(57))
        L.append("G3 X" + c(97) + " Y" + c(65) + " I" + c(-8) + " J" + c(0))
        L.append("G1 X" + c(23) + " Y" + c(65))
        L.append("G3 X" + c(15) + " Y" + c(57) + " I" + c(0) + " J" + c(-8))
        L.append("G1 X" + c(15) + " Y" + c(23))
        L.append("G3 X" + c(23) + " Y" + c(15) + " I" + c(8) + " J" + c(0))
        L.append("G1 X" + c(30) + " Y" + c(8))  # lead-out
        L.append("G0 Z" + c(5))
    L.append("(facing raster, 4 mm stepover)")
    L.append("G0 X" + c(-5) + " Y" + c(2))
    L.append("G1 Z" + c(-1) + " F" + f(200 * s, 1))
    L.append("G1 X" + c(125) + " F" + f(1200 * s, 1))
    y = 2.0
    left = False
    n = 0
    while y + 4 <= 78:
        y += 4
        n += 1
        line = "Y" + c(y)
        if n % 5 == 0:
            line = "N%d " % (1000 + n) + line
        L.append(line)
        L.append(("X" + c(-5)) if not left else ("X" + c(125)))
        left = not left
    L.append("G0 Z" + c(5))
    L.append("(wavy pass of arcs at Z-1.5, I J form) ; crosses the part edge and the hole")
    L.append("G0 X" + c(0) + " Y" + c(40))
    L.append("G1 Z" + c(-1.5) + " F" + f(200 * s, 1))
    x = 0.0
    for k in range(8):
        cw = (k % 2 == 0)
        L.append(("G2" if cw else "G3") + " X" + c(x + 15) + " Y" + c(40) + " I" + c(7.5) + " J" + c(0)
                 + (" F" + f(900 * s, 1) if k == 0 else ""))
        x += 15
    L.append("G0 Z" + c(5))
    L.append("(R-form arcs, both signs)")
    L.append("G0 X" + c(30) + " Y" + c(2))
    L.append("G1 Z" + c(-1) + " F" + f(200 * s, 1))
    L.append("G2 X" + c(90) + " Y" + c(2) + " R" + c(40) + " F" + f(900 * s, 1))
    L.append("G3 X" + c(60) + " Y" + c(75) + " R" + c(-40))
    L.append("G0 Z" + c(5))
    L.append("(full circle crossing the right edge)")
    L.append("G0 X" + c(93) + " Y" + c(40))
    L.append("G1 Z" + c(-1) + " F" + f(200 * s, 1))
    L.append("G2 X" + c(93) + " Y" + c(40) + " I" + c(12) + " J" + c(0) + " F" + f(900 * s, 1))
    L.append("G0 Z" + c(5))
    L.append("(ramp across the left edge, then a short incremental pass)")
    L.append("G0 X" + c(0) + " Y" + c(30))
    L.append("G1 Z" + c(0) + " F" + f(200 * s, 1))
    L.append("G1 X" + c(20) + " Y" + c(30) + " Z" + c(-1) + " F" + f(600 * s, 1))
    L.append("G91")
    L.append("G1 X" + c(-25) + " F" + f(900 * s, 1))
    L.append("Y" + c(6))
    L.append("X" + c(30))
    L.append("G90")
    L.append("G0 Z" + c(5))
    L.append("M5")
    L.append("G0 X" + c(0) + " Y" + c(0))
    L.append("M30")
    L.append("%")
    return "\n".join(L) + "\n"


def write(name, text):
    with open(os.path.join(HERE, name), "w", newline="\n") as fh:
        fh.write(text)


write("part.dxf", dxf_text())
write("facing.nc", facing_program())
write("facing_inch.nc", facing_program(1 / 25.4, inch=True))
write("profile_and_face.nc", facing_program(profile=True))
