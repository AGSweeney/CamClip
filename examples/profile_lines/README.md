# profile_lines

Profile on the lines of a DXF: every closed loop becomes a G-code toolpath with the tool centre
on the line, and arcs stay arcs (G2/G3 with I/J centres). It is the engraving or marking pass of
a drawing, with no tool-radius offset; cutting beside the lines needs `offset`.

```
profile_lines in.dxf out.nc [--units mm|inch] [--depth v] [--feed v] [--plunge v]
              [--safe-z v] [--rpm v] [--decimals n] [--no-check]
```

| Option | Default (mm / inch drawing) |
|---|---|
| `--units` | `$INSUNITS` of the file; inch when it has none |
| `--depth` | 0.5 mm / 0.02 in, one pass |
| `--feed` | 600 / 24 per minute |
| `--plunge` | 150 / 6 per minute |
| `--safe-z` | 5 mm / 0.2 in |
| `--rpm` | 18000; 0 writes no M3/M5 |
| `--decimals` | 4 / 5 |
| `--no-check` | off: the program is read back and measured (step 4 below) |

The program is in the units of the drawing (G21 or G20), G90 G17 G94, starts the spindle with a
2 s dwell, and ends with M5, a rapid to X0 Y0 at safe Z and M30. X0 Y0 is the drawing's origin.

## How it works

1. The DXF is read with the test reader (`tests/support/dxfmin`): LINE, ARC, CIRCLE,
   LWPOLYLINE and POLYLINE, with open pieces of a layer chained. Open chains are not cut.
2. `nest()` gives each loop's depth; the deepest loops are cut first, so the outline of a part
   comes last. Within a level the next loop is the nearest one, started at its vertex nearest
   the tool (`rotateStart`).
3. Each segment is written from the path itself: a line as G1, an arc as G2/G3 from `arcOf`.
4. The program is parsed back with the parser of `examples/gcode_trim`, its cutting moves are
   rebuilt with `arcTo` from the parser's centres, and both directions are measured with
   `distance` at at least 2,000 points a loop. The run fails (exit 1) if any point is off by more
   than two units of the last decimal, or if a loop is missing.

Writing the program is fast; the check is not. On the example below, steps 1 to 3 take about
12 ms and step 4 about 13.5 s (Release build, i9-14900T), because every sample point is measured
against every cut path. `--no-check` skips step 4 and prints `CHECK: skipped`.

## Example

A drawing of 12 closed loops written by the arc fitting page (inch, not distributed), at 250 in/min:

```
DXF: 12 closed loops, 0 open chains, $INSUNITS 1
Program: 328 G1 lines, 928 G2/G3 arcs, cut length 1178.7543 in, 48129 bytes
Read back: 12 cut paths (expected 12), length 1178.754299 (drawing 1178.754277, diff 2.22e-05)
Deviation drawing -> program 6.557e-06 in, program -> drawing 6.579e-06 in
Worst arc end-radius mismatch in the program 1.334e-05 in (rounding to 5 decimals)
CHECK: PASS (limit 2.0e-05 in: two units of the last decimal)
```

The arc end-radius mismatch is what grbl and grblHAL check (error 33 above 0.005 mm and 0.1 % of
the radius); rounding to 4 decimals in mm or 5 in inches stays far under it.

## Limits

* One pass at one depth; no step-down, tabs, lead-ins or ramps.
* Loop direction is as drawn (no climb or conventional choice).
* Crossing or duplicate loops are cut as they are and listed as notes.
