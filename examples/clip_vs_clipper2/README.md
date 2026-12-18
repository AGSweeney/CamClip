# CamClip against Clipper2: clipping open arc toolpaths

Thirteen wavy toolpaths, each made of 8 arcs, are clipped to a pocket: a 120 x 70 mm rounded
rectangle with a round hole and a slot.

- **CamClip** clips the arcs as they are (`clipOpen`).
- **Clipper2 2.0.1** clips them after both the paths and the pocket are flattened into chords at
  0.1, 0.01 and 0.001 mm, on a 0.1 um grid (4 decimal places).

The program writes one self-contained HTML page with both results in two zoomable views that move
together, and a table of:

| Measure | Meaning |
|---|---|
| Segments / points | the size of the output |
| End error | the largest distance from a cut point to the true pocket edge, measured exactly by CamClip's distance query |
| Path deviation | how far Clipper2's chords stray from the toolpaths the tool was meant to follow |
| Time | the mean of 50 runs; Clipper2's time includes the flattening, since an application pays for it |

## Build and run

The example is built when the Clipper2 oracle is available, as for the differential tests:
`-DCAMCLIP_FETCH_CLIPPER2=ON` downloads the pinned release and applies the patch in `tests/diff`,
or `CAMCLIP_CLIPPER2_DIR` names a prepared copy.

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCAMCLIP_FETCH_CLIPPER2=ON
cmake --build build --target clip_vs_clipper2
build/bin/clip_vs_clipper2 clip_vs_clipper2.html
```

Open `clip_vs_clipper2.html` in a browser. It needs no server and makes no requests to other servers.

`clip_vs_clipper2.html` in this folder is a page already written by the program, so the result can
be seen without a build. `page.html` is only the template the program fills in; opened on its own,
it shows no results.

## Measured result

At a 0.01 mm chord tolerance, with CamClip 1.1.0 (Release, Windows x86-64 MinGW-w64 GCC 13.1):

| | CamClip | Clipper2 2.0.1 |
|---|---|---|
| Output | 105 segments, all arcs | 1,293 points |
| End error, mm | 1.1e-14 | 0.0098 |
| Path deviation, mm | 0 (the output is the input arcs) | 0.0096 |
| Time, ms | 0.15 | 0.54 |

Times vary with the machine and its load.

## Note

The pocket is built with `makeRegion` and the even-odd rule, so the hole and the slot cut out of
the outer loop whatever their direction.
