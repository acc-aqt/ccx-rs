# Changelog

All notable changes to ccx-rs are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and each minor release finishes one epic of the [roadmap](https://github.com/acc-aqt/ccx-rs/issues/71).

## [0.2.0] - unreleased

The epic [Constraints and kinematics (F)](https://github.com/acc-aqt/ccx-rs/issues/57) is being built. This entry is written when the epic is released ([docs/releases.md](docs/releases.md)).

## [0.1.0] - 2026-12-08

First release. It ships four epics of the roadmap in one entry, because all of them were merged before the first tag: [Finish linear static (A)](https://github.com/acc-aqt/ccx-rs/issues/54), [Nonlinear core (C)](https://github.com/acc-aqt/ccx-rs/issues/58), [Material nonlinearity (D)](https://github.com/acc-aqt/ccx-rs/issues/59) and [Contact (E)](https://github.com/acc-aqt/ccx-rs/issues/60). The numbers behind this entry are in [bench/REPORT.md](bench/REPORT.md).

### Coverage

100 of 643 CalculiX test decks pass the gate against ccx 2.24 (101 in scope, 1 excluded, 0 expected failures). All 312 series of the analytical and NAFEMS benchmarks agree with ccx 2.24; 270 meet their accuracy criteria and 42 carry a waiver for a documented element limitation.

### Performance

ccx-rs/ccx wall-time ratio (median of 5 runs, below 1 means ccx-rs is faster), measured in one session on an Apple M2 Pro with ccx 2.24 on SPOOLES. There is no earlier release to compare with.

| Case | DOF | 1 thread | 10 threads |
| --- | --- | --- | --- |
| C3D10 sweep, 1k | 675 | 0.44 | 0.48 |
| C3D10 sweep, 10k | 7,623 | 0.37 | 0.60 |
| C3D10 sweep, 100k | 91,875 | 0.31 | 0.50 |
| C3D10 sweep, 300k | 299,811 | 0.31 | 0.36 |
| C3D20R sweep, 1k | 1,128 | 0.50 | 0.62 |
| C3D20R sweep, 10k | 10,608 | 0.41 | 0.69 |
| C3D20R sweep, 100k | 91,488 | 0.33 | 0.48 |
| C3D20R sweep, 300k | 316,368 | 0.30 | 0.33 |
| NAFEMS LE10 fine, C3D20 | 43,491 | 0.73 | 0.86 |
| NAFEMS LE10 fine, C3D20R | 43,491 | 0.68 | 0.73 |

### Added

3 of 20 analysis procedures, 8 of 68 element types and 50 of 155 keywords are supported, 42 of these items partially. The [keyword table in the README](README.md#migration-status) gives the status of each one.

- **Linear static, including epic A:** \*STATIC on the solid elements C3D4, C3D6, C3D8, C3D8R, C3D10, C3D15, C3D20 and C3D20R, with isotropic, orthotropic, engineering-constants and anisotropic linear elastic materials, \*ORIENTATION and \*TRANSFORM, \*EQUATION constraints, and the loads \*BOUNDARY, \*CLOAD, \*DLOAD (pressure, gravity, centrifugal and body forces) and \*DSLOAD, scaled by \*AMPLITUDE.
- **Nonlinear core (epic C):** incremental, iterative steps with Newton-Raphson iterations, automatic and DIRECT time stepping, cutbacks, \*CONTROLS, and geometric nonlinearity (NLGEOM) on the solid elements.
- **Material nonlinearity (epic D):** \*PLASTIC with isotropic, kinematic and combined hardening, \*CYCLIC HARDENING, \*DEFORMATION PLASTICITY, \*CREEP in \*VISCO steps, \*HYPERELASTIC, \*HYPERFOAM, \*MOHR COULOMB and the built-in \*USER MATERIAL models, with PEEQ and SDV output.
- **Contact (epic E):** penalty contact in \*STATIC steps between faces of the solid elements: \*CONTACT PAIR (surface-to-surface and node-to-surface), \*SURFACE INTERACTION, \*SURFACE BEHAVIOR, \*FRICTION, \*CHANGE FRICTION, \*CHANGE SURFACE BEHAVIOR, \*CONTACT PRINT and \*CONTACT FILE.

### Changed

Nothing changed since an earlier release. The deliberate differences from ccx 2.24 are listed in [bench/REPORT.md](bench/REPORT.md#deliberate-behavioural-differences-from-ccx-224).

### Fixed

None.
