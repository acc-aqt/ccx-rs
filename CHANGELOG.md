# Changelog

All notable changes to ccx-rs are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and each minor release finishes one epic of
the [roadmap](https://github.com/acc-aqt/ccx-rs/issues/71).

## [0.1.0] - unreleased

Baseline release: no history, only the state of ccx-rs before the first epic.

### Coverage

30 of 643 CalculiX test decks are in scope: ccx-rs runs them and compares their output with ccx 2.24.

### Performance

> **Placeholder:** filled in by the baseline release session with the ccx-rs/ccx wall-time ratio per
> size at 1 and 10 threads.

### Added

Linear static analysis (\*STATIC) on the solid elements C3D4, C3D6, C3D8, C3D8R, C3D10, C3D20 and
C3D20R, with isotropic, orthotropic and engineering-constants linear elastic materials,
\*ORIENTATION and \*TRANSFORM, \*EQUATION constraints, and the loads \*BOUNDARY (prescribed
displacements), \*CLOAD (nodal forces) and \*DLOAD (uniform face pressure and gravity), scaled by
\*AMPLITUDE. See the [keyword table in the README](README.md#migration-status) for the status of
every keyword and element type.

### Changed

Nothing yet.

### Fixed

Nothing yet.
