# Arc fitting: dense DXF polylines to lines and arcs (prototype)

A traced or exported outline often reaches a CAM program as thousands of short lines. This
example reads a DXF, fits lines and arcs to every run of lines, keeps the arcs the drawing
already has, and writes a self-contained HTML page with the input and the fitted paths.

```
cmake --build build --target fit_arcs
build/bin/fit_arcs part.dxf 0.01 part.html
```

The second argument is the largest allowed deviation in mm (default 0.01).

## In the browser

`web.html` does the same fitting in the browser, with no build: open it, then open or drop a
DXF. The file is read locally and not uploaded. It shows the input and the fitted paths, the
measured deviation, and saves the fitted drawing as a DXF (R12 POLYLINE with bulges). It opens
with a made-up sample part. Same method and the same results as the C++ program on the two
large outlines in the table below (261 and 661 segments at 0.01 mm).

The drawing can be scaled, rotated by 90° steps and mirrored before it is fitted. The sheet shows
the exact bounding box (arc extremes included) with its size and the drawing origin; the rail
takes a scale ratio, or a width or height that sets the ratio, and what stays in place: the
drawing origin (the G-code's X0 Y0), the lower-left corner, or the centre. Only uniform scales
are offered: a uniform scale and a rotation keep every bulge and a mirror negates it, so arcs stay
exact arcs, while a different scale in X and Y would turn them into ellipses. The fitting runs on
the transformed drawing, so the tolerance holds at the final size. The saved DXF and the G-code
are of the transformed drawing, and the G-code header gives its size and the transform.

It also writes G-code that runs on the fitted lines (no tool offset), arcs as G2/G3 with I/J, in
the order of `examples/profile_lines`: paths inside other loops first, then the nearest path,
started at its nearest vertex. The rail sets the head, feed and speed or power:

* Spindle: tool number (`T… M6` at safe Z; 0 writes none), spindle speed (`M3 S…` and a 2 s
  dwell; 0 writes no M3/M5), safe Z for the retract between paths, cut depth and plunge feed.
* Laser: power (`M4 S…` before each path and `M5` after it, so no traverse is lit even without
  laser mode), no Z moves.

Inch drawings give a G20 program with 5 decimals, others G21 in mm with 4. Z0 is the top of the
stock and X0 Y0 the drawing's origin. The page shows the worst arc end-radius mismatch of the
written numbers (what grbl checks as error 33). On a 12-loop inch drawing its moves are the
same, number for number, as those of `profile_lines`.

## Method

Per run of lines; a closed loop of lines starts at its sharpest corner. From the current point,
the longest span is found by doubling and bisection. A span is:

- a line, if every inner vertex is within the tolerance of the chord and the projections run
  forward;
- else an arc through its first, middle and last vertex, if the vertices run round the arc in
  order, the arc turns at most half a turn, and
  `max |distance to centre - r| + max over edges of len^2 / (8 r) <= tol`.
  The second term bounds how far an edge of the polyline leaves the arc between two vertices.

Arc ends are input vertices, so a closed loop stays exactly closed.

The page reports the deviation measured with CamClip's exact distance queries, both ways: from
every input vertex to the fitted path, and from points along every fitted segment back to the
input.

## Measured

Tolerance 0.01 mm, Release, MinGW g++ 13 (times include the measuring). bird1 and bird2 are
large traced outlines from the optional sample drawings (`CAMCLIP_SAMPLE_DIR`), which are not
distributed with CamClip; run the program on any DXF of your own:

| Drawing | Segments in | Segments out | Worst deviation, mm | Time, ms |
|---|---|---|---|---|
| bird1 | 18,684 lines | 261 (238 arcs, 23 lines) | 0.00998 | 382 |
| bird2 | 20,075 lines | 661 (605 arcs, 56 lines) | 0.00998 | 200 |

## Status

This is a prototype written for the example. The library function `fitArcs`
(`include/camclip/polyline.h`) has its own numbered checks; this code has not been through
them. It reads the DXF with the test-support reader (`tests/support/dxfmin`),
which is test input, not a product reader.
