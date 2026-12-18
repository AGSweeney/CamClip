## What and why

<!-- What the change does, and the issue it fixes, if any. -->

## How it was tested

<!-- Platform and compiler, the ctest command, and which optional data was present
     (Clipper2 oracle, sample drawings). New behaviour needs a test that checks a property
     or guarantee; a fixed geometry bug can add its .ccl case to tests/data/cases. -->

## Checklist

- [ ] The default suite passes (`ctest --preset release`, or the command in CONTRIBUTING.md).
- [ ] No new dependency; Clipper2 stays out of the library.
- [ ] Results stay deterministic (no fused multiply-add, hash-order or timing dependence).
- [ ] Docs and README updated if behaviour or API changed; README examples mirrored in `t_readme.cpp`.
- [ ] I agree that my contribution is licensed under the MIT licence.
