# Contributing to CamClip

Thank you for helping. Bug reports with a small failing case are the most useful contribution;
fixes and new tests are welcome too. For a larger change (a new operation, a change to a
guarantee or to the public API), open an issue first: the API of `include/camclip` is frozen for
1.0.

## Build and run the default suite

You need CMake 3.20 or newer and a C++17 compiler (GCC, Clang or MSVC; see the README for the
platforms). With Ninja and the presets:

```
cmake --preset release
cmake --build --preset release
ctest --preset release
```

or by hand, with any generator:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build -j4 -E "t_noding_long_f8|bench_offset" --output-on-failure
```

A clean clone runs the default suite with nothing else. Some tests are only built or only do
their full work with optional data:

- The differential tests `d_*` compare with Clipper2 2.0.1 plus a one-line `CrossProductSign`
  fix. Configure with `-DCAMCLIP_FETCH_CLIPPER2=ON` to fetch the pinned release and apply the
  patch from the repository, or set `CAMCLIP_CLIPPER2_DIR` to a prepared copy.
- `CAMCLIP_SAMPLE_DIR` points at the large sample drawings (`bird1.dxf`, `bird2.dxf`,
  `Breakme.dxf`), which are not distributed. Without it the tests that need them skip with a
  message.
- The long tests (label `long`) run only with `ctest -C Long`. Some take hours.
- `CAMCLIP_TIMING_GATES` is `OFF` by default: the timing budgets are for a quiet reference PC.

Put local paths in a `CMakeUserPresets.json`; git ignores it.

Run the default suite before you open a pull request, and say in the pull request which
compiler and platform you used and which optional data was present.

## What a test checks

Tests are plain programs: each `tests/unit/<name>.cpp`, `tests/property/<name>.cpp`,
`tests/replay/<name>.cpp` and `tests/diff/<name>.cpp` becomes one executable and one CTest entry
of the same name, with no registration by hand. The harness is `tests/support/check.h`:

- `CHECK`, `CHECK_MSG` and `CHECK_NEAR` count checks and print what failed.
- `GUARANTEE(id, measured, bound)` and `GUARANTEE_AT_LEAST(id, measured, bound)` record a
  numbered bound and its worst measured case. At the end, `finish()` prints one line per id
  (bound, worst case, fraction of the bound used, number of cases); the
  [guarantee report](docs/guarantees.md) is made from these lines.
- `SKIP` records that part of a test could not run, and why.

A good test states a property and measures it, rather than comparing with a stored answer:

- Check a guarantee of the manual against an independent measurement (an oracle in
  `tests/unit/*_oracle.h`, a brute-force distance, an exact sign), with the bound written as a
  multiple of `eps` and the worst case reported through `GUARANTEE`.
- Check the structure of every result: status, closed and simple loops, orientation, nesting,
  tags.
- Random cases take their seed and count from the command line through `parseArgs`, so a
  failure can be run again exactly. A failing random case should write its input as a `.ccl`
  file (see below).
- Keep each default test well under its timeout on a loaded machine; heavy sweeps belong in the
  long tests.
- Every example in a ```` ```cpp ```` block of the README must also appear in
  `tests/unit/t_readme.cpp`, which compiles and runs it.

## Code style and rules

- C++17 and the standard library only. The library has no dependencies; Clipper2 is a test
  oracle and must never be included or linked by the library (the `config_noclipper` test
  checks this).
- Determinism: the same input gives the same output bit for bit on the same build. The build
  uses `-ffp-contract=off` and never `-ffast-math`; do not add code whose result depends on
  fused multiply-add, the order of a hash container, addresses, timing or threads. There are no
  threads inside an operation.
- No global mutable state. Per-thread working memory goes through `perThread<T>()` in
  `src/core/threadstate.h`; a `thread_local` of the library is a pointer or a scalar.
- Nothing throws except `std::bad_alloc`. Input outside the domain gives `Status::InvalidInput`
  or the empty answer; a failed internal check gives `Repaired` or the documented `Fallback`.
- Warnings are errors (`-Wall -Wextra -Wpedantic -Wconversion`, `CAMCLIP_WERROR`). Keep the build
  warning-free on GCC and Clang.
- Follow the formatting of the file you edit: 4 spaces, lines up to about 120 columns, a brace
  on its own line after a function header. Every source file starts with
  `// CamClip v1. SPDX-License-Identifier: MIT`.
- Comments say what the code does and why, and name the guarantee or section of the manual they
  rely on.

## Reporting a geometry bug

The best report is the smallest input that shows the problem, as a captured case. Use the
"Geometry bug" issue form. Give the operation, its options, the input, what you expected and
what you got, and the `status`, `attempt` and `eps` of the `Report`.

A captured case (`.ccl`) is a line-oriented text file in which a call is saved and replayed bit
for bit. It is described in `tests/support/ccl.h`; an example:

```
camclip-case 1
# a comment: what goes wrong
op offset delta -3.0 join round safe 1 eps 0
path closed
v 0 0 0 tag 1 0 -1
v 10 0 0.41421356237309503 tag 1 1 -1
v 12 2 0 tag 1 2 -1
end
expect status ok loops 1 area 87.25 tol 1e-6
```

- `op` names the operation and its arguments; the runners in `tests/ccl/op_*.cpp` replay
  `boolean` (with `op union|intersection|difference|xor`), `offset` and `fuzz`.
- Each `path closed|open [operand <n>]` ... `end` block is one input path; `v <x> <y> <bulge>`
  is one vertex, optionally with its tag. Write numbers with 17 significant digits (`%.17g`) so
  the case reproduces exactly; `inf`, `-inf` and `nan` are allowed.
- `expect` (optional) gives the outcome that should hold: `status`, counts such as `loops`, and
  measures such as `area` within `tol`.

The test support library can write a case for you (`writeCclFile` in `tests/support/ccl.h`).
`tools/ccl_run <file.ccl | directory>` replays cases and reports each one; a case that fails
there is ready to attach. Cases in `tests/data/cases` are replayed by the `ccl_cases` test, so a
fixed bug's case can stay as a regression test.

If the input comes from a drawing, a small DXF file that shows the problem is also fine; attach
only drawings you may share.

## Licence of contributions

CamClip is under the MIT licence. By contributing, you agree that your contribution is licensed
under the same MIT licence (inbound = outbound), and you confirm that you have the right to
submit it. Do not contribute code copied from other libraries, Clipper2 included.
