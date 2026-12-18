# G-code Trim

A Qt 6 desktop tool that trims a G-code toolpath program to a closed boundary. It keeps the cuts
inside the boundary (trim to the part) or outside it (keep-out zones, such as clamps). Arcs stay
arcs: the XY feed moves are clipped as lines and arcs with CamClip's open-path clipping
(`Locator::clipOpen`), and a split arc is written again as G2/G3 with I J from its centre.

## What it does

1. **Reads the program** (`.nc .ngc .gcode .tap .txt`), grblHAL-style: G0/G1/G2/G3 (modal),
   X Y Z, I J (incremental, G91.1, the default; G90.1 absolute), R-form arcs of both signs, F, S,
   T, M, G90/G91, G20/G21, G17, comments in `( )` and after `;`, N numbers. G53, G28, G30,
   canned cycles and anything it does not know are passed through unchanged (the position of the
   axes they move becomes unknown until an absolute word sets it again). Arcs in G18/G19 are not
   clipped and are passed through with a warning. A full circle (G2/G3 back to its start) works;
   like a grbl controller, an arc whose end is within 5e-7 rad of its start about the centre is a
   full circle.
2. **Builds the boundary** from any mix of three sources:
   * **a DXF**: every closed loop (LWPOLYLINE/POLYLINE with bulges, CIRCLE, chained LINE/ARC),
     on the layers you tick. Units: `$INSUNITS` against the program's G20/G21, with overrides for
     both. A DXF without `$INSUNITS` is taken to be in the program units.
   * **closed chains of the program itself**: runs of consecutive G1/G2/G3 at one Z that come
     back to a start point within one unit of the program's last decimal (a profile or finishing
     pass). Tick one in the list or click it in the preview. It is already a tool-centre path.
     By default its own moves are passed through unclipped; a checkbox clips them too.
   * **typed shapes**: rectangles (x, y, width, height) and circles (centre, radius) in program
     units, in an editable table.

   Loops are nested with `nest()`: outer loops, holes, islands. Loops that cross or duplicate one
   another are refused with an error; combining overlapping sources is not supported.
3. **Clips** only the feed moves (G1/G2/G3) in the XY plane at constant Z at cutting depth:
   below Z 0 by default, or at or below a Z you set. Rapids, moves above that depth and pure Z
   moves pass through. A move that changes Z and XY at once (ramp, helix) and leaves the kept
   side is kept whole and listed as a warning with its line number.
   The program's own plunge to cutting depth at a point on the removed side is left out (the
   tool stays up), so that a keep-out zone is not entered by a plunge.
4. **Rewrites**: a move kept whole is written exactly as it was. A split move becomes new
   G1/G2/G3 lines (in the program's units and decimals; 4 for mm, 5 for inch when the program
   shows none), and its other words (F, S, M, comments) go on a line of their own before them.
   For each removed stretch, at the exit point: `G0 Z<safe>`, `G0 X.. Y..` to the re-entry point,
   `G1 Z<depth> F<plunge feed>`, then `F<the program's feed>`. Consecutive kept pieces stay one
   cut without a retract. When the program itself leaves a removed stretch upward, the tool
   follows it in Z and catches up in XY at safe Z when needed. Modal state is kept right: a
   kept line that relied on modal G2/G3 after an inserted G1 gets its motion word, and inserted
   lines in a G91 program are bracketed by G90/G91.
   Safe Z defaults to the highest Z of the program, the plunge feed to the program's last
   G1 plunge feed. The first line is a comment: trimmed by gcode_trim, the boundary, the mode
   and the date.
5. **Preview**: the boundary (grey, holes dashed), the original toolpath (faint), kept feed lines
   (blue) and arcs (orange), new rapids (dashed red), retract (magenta) and plunge (green)
   points, the program's closed chains (green dash-dot). Wheel zooms about the cursor, drag pans,
   Fit fits; Y is up. Each layer can be hidden. The Result panel gives the counts and lengths
   and the result of the verification below; click a warning to show its move.

## Build

It needs CMake 3.20 or later, a C++17 compiler and, for the window, Qt 6 (Widgets) built for the
same compiler (for example Qt's `mingw_64` kit with its MinGW on Windows, or `gcc_64` on Linux).
From the top of the CamClip tree:

```sh
cmake -S examples/gcode_trim -B examples/gcode_trim/build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<Qt 6 prefix, for example .../6.x/mingw_64>
cmake --build examples/gcode_trim/build -j4
ctest --test-dir examples/gcode_trim/build --output-on-failure
cmake --build examples/gcode_trim/build --target deploy
```

This is a standalone project. It builds the CamClip library from this tree (with
`CAMCLIP_BUILD_TESTS` off) and compiles the minimal DXF reader `tests/support/dxfmin.cpp` (with
`gen.cpp`, which it uses) into the tool. It does not change the root CMakeLists. The `deploy`
target copies `gcode_trim.exe` and `gcode_trim_cli.exe` to `build/deploy` and runs `windeployqt`
there, so that the folder runs on its own (Windows only). `-DGCODE_TRIM_GUI=OFF` builds the
command line tool and its checks without Qt.

## Use

The window: `gcode_trim [in.nc] [boundary.dxf] [options]`, then Open G-code, Open boundary DXF,
tick layers, program loops or add shapes, choose the mode and Z values, and Save trimmed as.

The command line (`gcode_trim --cli ...` or `gcode_trim_cli ...`, the same code):

```
gcode_trim --cli in.nc [boundary.dxf] out.nc [options]
  --outside                keep the cuts outside the boundary (keep-out zone)
  --cut-z v                clip feed moves at Z <= v (default: Z < 0)
  --safe-z v               retract height (default: highest Z of the program)
  --plunge-feed v          plunge feed (default: the program's last plunge feed)
  --boundary-from-gcode N  the closed chain of moves holding line N (repeatable)
  --clip-boundary-chain    also clip the boundary chain's own moves
  --rect x,y,w,h           a rectangle (repeatable), program units
  --circle cx,cy,r         a circle (repeatable), program units
  --layers a,b             DXF layers to use (default: all with closed loops)
  --dxf-units mm|inch|auto     --program-units mm|inch|auto
  --date YYYY-MM-DD        date in the header comment (default: today)
  --verify                 check the result; exit 2 on failure
gcode_trim --screenshot shot.png in.nc [boundary.dxf] [options]
```

It prints the program and boundary it read, the counts and lengths, the warnings and, with
`--verify`, the check. `--screenshot` opens the window with the files, saves an image of it and
exits.

## Verification

`--verify` parses the output again with the same parser and checks:

* every XY feed move at cutting depth lies on the kept side, with CamClip's own predicates
  (`Locator::within` for inside, `Locator::avoids` for outside); a move that fails is measured
  (the largest distance to the boundary of its wrong-side pieces) and accepted only within the
  rounding of the output, two units of the last decimal;
* kept length + removed length = the original cutting length, to 1e-9 relative, both from the
  pieces' arc length parameters and from `length()` of the pieces; and the kept length measured
  again from the output;
* every retract / rapid / plunge sequence starts at a point on the boundary or at a move end of
  the program, re-enters at such a point, plunges to cutting depth and continues with a cut at
  that depth (or with the program's own line from its own position); every inserted XY rapid is
  at safe Z;
* G2/G3 lines are counted (arcs stay arcs: a split arc is written as G1 only when its rounded
  words would make a controller turn it the other way, and that is counted and listed).

`ctest` runs it on the samples for every boundary source: DXF inside and outside, the program's
profile pass, typed shapes in outside mode, all three sources together, and an inch program
against a mm DXF.

## Samples

`samples/` holds made-up files, written by `samples/make_samples.py`:

* `part.dxf`: an outer loop of lines and arcs (one LWPOLYLINE with bulges) and a round hole,
  layer PART, `$INSUNITS` 4 (mm); and an open line on layer NOTES, which is not used.
* `facing.nc`: a facing raster in G1 with a 4 mm stepover, a pass of G2/G3 arcs (I J), R-form
  arcs of both signs, a full circle, a ramp and a short G91 stretch, all crossing the boundary.
* `facing_inch.nc`: the same in inch (G20).
* `profile_and_face.nc`: a closed profile pass at Z-2 (lines 12 to 19) and the facing over the
  whole stock: `--boundary-from-gcode 13` trims the facing to the profile.

## Limitations

* XY plane only. G18/G19 arcs, canned cycles (G81 and the like) and probing moves are passed
  through untouched: a drill cycle inside a keep-out zone stays.
* No tool radius compensation: the boundary must already be the tool-centre boundary. A program
  loop is one by construction; a DXF part outline is not, unless it was drawn offset.
* Ramps and helices are kept whole (with a warning) when they leave the kept side; no geometry is
  invented.
* Rapids of the program are not changed. In outside mode a rapid below safe Z that crosses a
  keep-out zone is listed as a warning; safe Z must clear the clamps.
* G93 inverse time feed, lathe modes (G7/G8), expressions and parameters (`#`, `[ ]`) are not
  supported; lines with them are passed through and the position is taken as unknown.
* A program that switches between G20 and G21 with motion in both is refused.
* Loops from the sources must not cross or duplicate one another. The region is built with
  `makeRegion` (non-zero rule, holes turned clockwise by their nesting depth) in
  `assembleRegion` in `src/boundary.cpp`; the loops are taken as simple, and a self-crossing DXF
  loop is not detected.
