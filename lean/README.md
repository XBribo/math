# Lean formalizations

[Manuscript index](../CONTENTS.md) · [Preprints](../preprints/)

This directory is reserved for Lean 4 proofs. No formalizations have been published here yet.

## Project layout

- `XBribo/` contains modules grouped by mathematical subject.
- `XBribo.lean` imports the library.
- `lean-toolchain`, `lakefile.toml`, and `lake-manifest.json` specify the build environment.
- `formalization.yaml` maps published results to their source manuscripts and Lean declarations.

Each formalization entry should give the theorem name, the corresponding manuscript statement, and the command to check its module.
