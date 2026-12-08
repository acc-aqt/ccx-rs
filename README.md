# ccx-rs

ccx-rs is a Rust reimplementation of [CalculiX CrunchiX](http://www.calculix.de/) (`ccx`), the
finite element solver. ccx-rs is an independent project. It is not affiliated with or endorsed by
the CalculiX authors (Guido Dhondt, Klaus Wittig). It reads the same input decks and writes the
same `.dat` and `.frd` result files. It covers static analysis with solid elements, linear and
geometrically nonlinear (NLGEOM). Its output is checked against ccx 2.24 on CalculiX's own test
decks, on analytical solutions and on NAFEMS benchmarks.

## Build

ccx-rs needs a stable Rust toolchain (edition 2024).

```sh
cargo build --release
cargo test --release
```

The binary is `target/release/ccx-rs`.

## Usage

```sh
ccx-rs -i job            # reads job.inp, writes job.dat, job.frd and the status file job.sta
ccx-rs -i job --timing   # also prints the wall-clock time of each phase to stderr
ccx-rs --check -i job    # only reads the deck: exit 0 if every feature it uses is supported
```

Like ccx, the solver uses `OMP_NUM_THREADS` threads (default: all cores). An unsupported keyword,
parameter or element type is a hard error that names the card and its line.

## Links

- [Benchmark report](bench/REPORT.md): accuracy against analytical solutions and NAFEMS
  benchmarks, agreement with ccx 2.24, and performance.
- [Glossary](GLOSSARY.md): the terms used here, including how coverage, agreement and accuracy are
  measured.
- [License](LICENSE): GPL-2.0-or-later, like CalculiX.

<!-- BEGIN GENERATED: migration status (tests/readme) -->
## Migration status

**117 of 643 CalculiX test decks** (18.2%) pass the gate against ccx 2.24 (118 in scope, 1 excluded, 0 expected failures; 2 more supported but not stored).

Supported: 3 of 20 analysis procedures, 9 of 68 element types and 56 of 155 keywords (48 of these items partially; 17 more keywords are accepted but have no effect).

### Analysis procedures

| Name | Status | Note | Decks using | Blocked only by this |
| --- | --- | --- | --- | --- |
| `*BUCKLE` | Not supported |  | 3 | 3 |
| `*CFD` | Not supported |  | 16 | 0 |
| `*COMPLEX FREQUENCY` | Not supported |  | 2 | 0 |
| `*COUPLED TEMPERATURE-DISPLACEMENT` | Not supported |  | 9 | 0 |
| `*CRACK PROPAGATION` | Not supported |  | 5 | 0 |
| `*DYNAMIC` | Not supported |  | 54 | 30 |
| `*ELECTROMAGNETICS` | Not supported |  | 3 | 0 |
| `*FEASIBLE DIRECTION` | Not supported |  | 3 | 0 |
| `*FREQUENCY` | Not supported |  | 90 | 13 |
| `*GREEN` | Not supported |  | 6 | 3 |
| `*HEAT TRANSFER` | Not supported |  | 131 | 4 |
| `*MODAL DYNAMIC` | Not supported |  | 19 | 0 |
| `*NO ANALYSIS` | Supported |  | 1 | — |
| `*ROBUST DESIGN` | Not supported |  | 1 | 0 |
| `*SENSITIVITY` | Not supported |  | 27 | 0 |
| `*STATIC` | Partial | Initial increment and step time period, with ccx's defaults and checks, and DIRECT. In a nonlinear step: fixed (DIRECT) increments, or ccx's automatic incrementation (growth, cutbacks, a shortened last increment) bounded by the minimum and maximum increment, with ccx's defaults for blank or too small fields and an initial increment above the maximum reduced to it. Negative minimum or maximum increments are not supported. No TIME RESET or TOTAL TIME AT START. | 355 | — |
| `*STEADY STATE DYNAMICS` | Not supported |  | 19 | 0 |
| `*SUBSTRUCTURE GENERATE` | Not supported |  | 4 | 0 |
| `*UNCOUPLED TEMPERATURE-DISPLACEMENT` | Not supported |  | 1 | 0 |
| `*VISCO` | Partial | A quasi-static step in which \*CREEP materials creep: the data line, DIRECT and the automatic incrementation of \*STATIC in a nonlinear step, and CETOL=, the largest creep strain an increment may add beyond what the creep rate at its start gives. An increment beyond it is cut back to 0.85 CETOL over that excess of its size (da of \*CONTROLS) once it has taken four iterations (i0), and stops a DIRECT step. CETOL= must be positive on the first \*VISCO and holds for later ones, as in ccx. Loads and prescribed displacements without an amplitude act at their full values from the start of the step, as in ccx; \*STEP, AMPLITUDE=RAMP, which would ramp them, is an error. NLGEOM on the card does nothing: ccx 2.24 does not know the parameter there (viscos.f reads SOLVER=, DIRECT and CETOL=), warns and runs the step with the kinematics of its \*STEP card, and so does ccx-rs, with a warning. CETOL limits only creep on isotropic \*ELASTIC: creep on orthotropic \*ELASTIC adds nothing to the criterion, as in ccx. The materials of a \*VISCO step must be ones a deck compares with ccx 2.24 in such a step: \*CREEP materials, linear elastic ones (a deck with only those and without NLGEOM solves the step as a linear static step, as ccx does) and, under NLGEOM, \*PLASTIC without \*CREEP on isotropic \*ELASTIC. Any other material law in a \*VISCO step is an error naming the material and the step (\*DEFORMATION PLASTICITY, \*HYPERELASTIC, \*HYPERFOAM, \*MOHR COULOMB, \*USER MATERIAL, \*PLASTIC without \*CREEP on orthotropic \*ELASTIC, and \*PLASTIC without \*CREEP on isotropic \*ELASTIC without NLGEOM, where ccx sizes the increments by a creep strain it never set). Negative minimum or maximum increments are not supported. | 7 | — |

<details>
<summary>Element types: 9 of 68 supported</summary>

| Name | Status | Note | Decks using | Blocked only by this |
| --- | --- | --- | --- | --- |
| `B21` | Not supported |  | 0 | 0 |
| `B31` | Not supported |  | 9 | 0 |
| `B31R` | Not supported |  | 0 | 0 |
| `B32` | Not supported |  | 13 | 0 |
| `B32R` | Not supported |  | 10 | 0 |
| `C3D10` | Supported |  | 22 | — |
| `C3D10T` | Not supported |  | 0 | 0 |
| `C3D15` | Supported |  | 3 | — |
| `C3D20` | Supported |  | 81 | — |
| `C3D20R` | Supported |  | 217 | — |
| `C3D4` | Supported |  | 0 | — |
| `C3D6` | Supported |  | 2 | — |
| `C3D8` | Supported |  | 97 | — |
| `C3D8I` | Not supported |  | 5 | 2 |
| `C3D8R` | Supported |  | 4 | — |
| `CAX3` | Not supported |  | 0 | 0 |
| `CAX4` | Not supported |  | 0 | 0 |
| `CAX4R` | Not supported |  | 0 | 0 |
| `CAX6` | Not supported |  | 2 | 1 |
| `CAX8` | Not supported |  | 14 | 0 |
| `CAX8R` | Not supported |  | 4 | 1 |
| `CPE3` | Not supported |  | 0 | 0 |
| `CPE4` | Not supported |  | 2 | 1 |
| `CPE4R` | Not supported |  | 0 | 0 |
| `CPE6` | Not supported |  | 0 | 0 |
| `CPE8` | Not supported |  | 5 | 2 |
| `CPE8R` | Not supported |  | 1 | 1 |
| `CPS3` | Not supported |  | 0 | 0 |
| `CPS4` | Not supported |  | 1 | 1 |
| `CPS4R` | Not supported |  | 0 | 0 |
| `CPS6` | Not supported |  | 0 | 0 |
| `CPS8` | Not supported |  | 2 | 0 |
| `CPS8R` | Not supported |  | 5 | 2 |
| `D` | Not supported |  | 105 | 0 |
| `DASHPOTA` | Not supported |  | 4 | 0 |
| `DC3D10` | Not supported |  | 0 | 0 |
| `DC3D15` | Not supported |  | 0 | 0 |
| `DC3D20` | Not supported |  | 0 | 0 |
| `DC3D4` | Not supported |  | 0 | 0 |
| `DC3D6` | Not supported |  | 0 | 0 |
| `DC3D8` | Not supported |  | 0 | 0 |
| `DCOUP3D` | Supported | The one-node element that names the reference node of a \*DISTRIBUTING COUPLING: it has no stiffness, needs no \*SOLID SECTION (one is accepted) and is not written to the .frd, as in ccx. A set that holds one is taken by \*SOLID SECTION and \*DISTRIBUTING COUPLING only. | 9 | — |
| `F3D4` | Not supported |  | 0 | 0 |
| `F3D6` | Not supported |  | 0 | 0 |
| `F3D8` | Not supported |  | 15 | 0 |
| `F3D8R` † | Not supported |  | 1 | 0 |
| `GAPUNI` | Not supported |  | 2 | 0 |
| `M3D3` | Not supported |  | 1 | 0 |
| `M3D4` | Not supported |  | 1 | 0 |
| `M3D4R` | Not supported |  | 0 | 0 |
| `M3D6` | Not supported |  | 0 | 0 |
| `M3D8` | Not supported |  | 1 | 0 |
| `M3D8R` | Not supported |  | 0 | 0 |
| `MASS` | Not supported |  | 4 | 0 |
| `S3` | Not supported |  | 5 | 0 |
| `S4` | Not supported |  | 0 | 0 |
| `S4R` | Not supported |  | 0 | 0 |
| `S6` | Not supported |  | 2 | 0 |
| `S8` | Not supported |  | 20 | 1 |
| `S8R` | Not supported |  | 20 | 1 |
| `SPRING1` | Not supported |  | 1 | 0 |
| `SPRING2` | Not supported |  | 1 | 0 |
| `SPRINGA` | Not supported |  | 15 | 0 |
| `T2D2` | Not supported |  | 1 | 0 |
| `T3D2` | Not supported |  | 2 | 1 |
| `T3D3` | Not supported |  | 1 | 1 |
| `U1` † | Not supported |  | 3 | 0 |
| `US3` † | Not supported |  | 6 | 0 |

</details>

<details>
<summary>Keywords: 56 of 155 supported</summary>

| Name | Status | Note | Decks using | Blocked only by this |
| --- | --- | --- | --- | --- |
| `*AMPLITUDE` | Partial | Tabular (time, amplitude) pairs (DEFINITION=TABULAR or none), with or without TIME=TOTAL TIME. In a nonlinear step a \*BOUNDARY, \*CLOAD or pressure (\*DLOAD Pn, \*DSLOAD) value with an amplitude is the value times the amplitude at each increment's time, as in ccx; amplitudes on \*DLOAD body loads (GRAV, CENTRIF, BX/BY/BZ) are not supported in nonlinear steps. No other DEFINITION, USER, SHIFTX, SHIFTY or VALUE=RELATIVE. | 69 | — |
| `*ASSEMBLY` † | Accepted (no effect) | Abaqus assembly card that ccx skips as unknown; ccx-rs skips it too. | 0 | — |
| `*BASE MOTION` | Not supported |  | 2 | 0 |
| `*BEAM SECTION` | Not supported |  | 35 | 0 |
| `*BEAMGENERALSECTION` † | Not supported |  | 0 | 0 |
| `*BOUNDARY` | Partial | Translational DOFs 1-3 with OP=, AMPLITUDE= and FIXED. On the reference node of a \*COUPLING with \*KINEMATIC also the DOFs 4-6, the rotation about it, which ccx-rs like ccx holds on DOFs 1-3 of a node it makes for the card; a range may run across DOFs 3 and 4. FIXED cannot be combined with AMPLITUDE=. No DOFs 4-6 on any other node, no USER, SUBMODEL, MASS FLOW, TIME DELAY or LOAD CASE. | 617 | — |
| `*BOUNDARYF` † | Not supported |  | 0 | 0 |
| `*BUCKLE` | Not supported |  | 3 | 3 |
| `*CFD` | Not supported |  | 16 | 0 |
| `*CFLUX` | Not supported |  | 6 | 0 |
| `*CHANGE CONTACT TYPE` | Not supported |  | 2 | 0 |
| `*CHANGE FRICTION` | Partial | INTERACTION= with the name of a surface interaction, in a step: the \*FRICTION card that follows it in the step replaces the friction of that interaction from this step on, also in the steps after it (ccx changefrictions.f); an interaction without friction gets it this way. As in ccx a \*FRICTION card in a step belongs to the last \*CHANGE card before it and needs a \*CHANGE FRICTION card in its step. The changed interaction is checked like one before the first step, with every contact pair that uses it. Compared with ccx for surface-to-surface contact only: the suite decks that change the friction of a node-to-surface pair are not in scope. An interaction that is not defined and a card outside a step are errors. | 2 | — |
| `*CHANGE MATERIAL` | Not supported |  | 2 | 0 |
| `*CHANGE PLASTIC` | Not supported |  | 2 | 0 |
| `*CHANGE SOLID SECTION` | Not supported |  | 2 | 1 |
| `*CHANGE SURFACE BEHAVIOR` | Partial | INTERACTION= with the name of a surface interaction, in a step: the \*SURFACE BEHAVIOR card that follows it in the step replaces the pressure-overclosure of that interaction from this step on, also in the steps after it (ccx changesurfacebehaviors.f). A tied interaction can become a linear one and the other way round; the contact points keep their state, so surfaces that are tied later are tied where they are then. As in ccx a \*SURFACE BEHAVIOR card in a step belongs to the last \*CHANGE card before it and needs a \*CHANGE SURFACE BEHAVIOR card in its step. The changed interaction is checked like one before the first step, with every contact pair that uses it: what \*SURFACE BEHAVIOR does not take there is an error here too. An interaction that is not defined and a card outside a step are errors. | 1 | — |
| `*CLEARANCE` | Not supported |  | 1 | 0 |
| `*CLOAD` | Partial | Forces on DOFs 1-3 with OP=, AMPLITUDE= and TIME DELAY= (the amplitude is read that much earlier, in linear and nonlinear steps). On the reference node of a \*COUPLING with \*KINEMATIC also moments on DOFs 4-6. Loads on \*TRANSFORM nodes act in the local axes of the undeformed node, also under NLGEOM. No DOFs 4-6 on any other node, no USER, SUBMODEL, SECTOR, LOAD CASE or OMEGA0. | 239 | — |
| `*COMPLEX FREQUENCY` | Not supported |  | 2 | 0 |
| `*CONDUCTIVITY` | Accepted (no effect) | Heat-transfer material data: only used by thermal analyses, which ccx-rs does not support. | 95 | — |
| `*CONSTRAINT` | Not supported |  | 3 | 0 |
| `*CONTACT DAMPING` | Not supported |  | 3 | 0 |
| `*CONTACT FILE` | Partial | CDIS and CSTR (also written CDISP, CSTRE, CSTRESS), with FREQUENCY=. Either one writes the CONTACT block of the .frd file as ccx does: for every node with surface-to-surface contact, per contact element with node-to-surface contact. No CELS or PCON, no other spelling of a label, no parameter besides FREQUENCY=, and not in a deck without a contact pair. | 14 | — |
| `*CONTACT OUTPUT` | Not supported |  | 0 | 0 |
| `*CONTACT PAIR` | Partial | TYPE=SURFACE TO SURFACE or TYPE=NODE TO SURFACE (ccx's penalty contact), INTERACTION= and one data line per pair with the slave and the master surface; several pairs may share a surface interaction, and the slave surface of a node-to-surface pair may be a surface of nodes. With surface to surface also ADJUST= with a distance or with the name of a node set; SMALL SLIDING is accepted with a warning and has no effect, as in ccx 2.24. As in ccx the card makes every step nonlinear. No MORTAR, LINMORTAR, PGLINMORTAR or MASSLESS, no card without TYPE= (an error in ccx 2.24 too), no deck with pairs of both types, no LINEAR, no negative ADJUST=, no ADJUST= or SMALL SLIDING with node to surface, and no pair in a deck with a \*VISCO step. Not ported (see the behaviour differences): the removal of contact elements at random from iterations that do not settle (the increment is reattempted instead), and iterations without a limit in a DIRECT step (the run stops at 60). | 74 | — |
| `*CONTACT PRINT` | Partial | CDIS, CSTR, CELS and CF (CDIS and CSTR also written CDISP, CSTRE, CSTRESS), with TOTALS= and FREQUENCY=. CF needs SLAVE= and MASTER=, the surfaces of a contact pair. NSET= is accepted with a warning and has no effect, as in ccx 2.24. As in ccx a step after the first cannot be the first to request CELS. No CFN, CFS or CNUM, no CF with node-to-surface contact, no other spelling of a label, no TIME POINTS=, no SLAVE= or MASTER= without CF, and not in a deck without a contact pair. | 10 | — |
| `*CONTROLS` | Partial | PARAMETERS=TIME INCREMENTATION: the iteration and incrementation constants of a nonlinear step (i0 ir ip ic il ig ia, df dc dd, and da for the cutback of a \*VISCO increment beyond CETOL; db, is, ds, dh and wg are read and act only in analyses ccx-rs does not support, db only with contact: as in ccx, an increment converging in more than il iterations leaves the next increment size unchanged). They hold from where the card appears (model or history data) until changed, as in ccx; a linear static step does not use them. PARAMETERS=LINE SEARCH: one line of five numbers, of which the second and the third act, the smallest and the largest factor of the line search of surface-to-surface contact (0.25 and 1.01 unless given); the others are read and, as in ccx 2.24, do nothing. They hold from where the card appears until changed. RESET, FIELD, CONTACT, other parameter sets and a card without PARAMETERS= act only in nonlinear steps in ccx: they are accepted with no effect in a deck without a nonlinear step and are errors in a deck with one, so the contact constants of PARAMETERS=CONTACT cannot be changed. | 15 | — |
| `*CORRELATION LENGTH` | Not supported |  | 1 | 0 |
| `*COUPLED TEMPERATURE-DISPLACEMENT` | Not supported |  | 9 | 0 |
| `*COUPLING` | Partial | REF NODE=, SURFACE=, CONSTRAINT NAME= and ORIENTATION=, before the first step, followed by \*KINEMATIC. REF NODE= is a node or a node set of one node; the surface is one of nodes or of element faces, and its nodes are taken once each in ascending order, as in ccx. ccx-rs like ccx makes a node at the reference node whose DOFs 1-3 hold the rotation about it, and reads \*BOUNDARY and \*CLOAD on DOFs 4-6 of the reference node as DOFs 1-3 of that node. No \*DISTRIBUTING (the card after \*COUPLING must be \*KINEMATIC), no reference node that is a node of the surface or the reference node of another coupling, no node of the coupling with a \*TRANSFORM, no ORIENTATION= that uses a \*DISTRIBUTION, no ORIENTATION= in a deck with a nonlinear step (NLGEOM, a nonlinear material), and no deck with a \*CONTACT PAIR. | 15 | — |
| `*CRACK PROPAGATION` | Not supported |  | 5 | 0 |
| `*CREEP` | Partial | The Norton law (the default, or LAW=NORTON) with its constants A, n, m at one temperature: the equivalent creep strain rate is A q^n t^m, with q the von Mises stress, or under a \*PLASTIC with isotropic hardening the stress above the yield stress, and t the total time. On isotropic \*ELASTIC, with or without a \*PLASTIC before it in the material; small-strain without NLGEOM and finite-strain under NLGEOM, as in ccx. On orthotropic \*ELASTIC (TYPE=ORTHO or ENGINEERING CONSTANTS), with or without a \*PLASTIC before it in the material, which ccx integrates with another routine (ortho_plas.f, 20 state variables): it takes the logarithmic strain under NLGEOM, gives the CETOL criterion of \*VISCO nothing and never asks for a smaller increment. The material creeps in \*VISCO steps only: in a \*STATIC step it is its elastic or plastic part, as in ccx. As in ccx the card makes every step nonlinear. The suite decks have creep without \*PLASTIC (on orthotropic \*ELASTIC) and after a \*PLASTIC with isotropic hardening under NLGEOM (on isotropic \*ELASTIC); hand-written decks compare the rest of what is accepted with ccx 2.24: creep without \*PLASTIC on isotropic \*ELASTIC without and under NLGEOM, creep after a \*PLASTIC with isotropic hardening without NLGEOM and with kinematic and with combined hardening without and under NLGEOM on isotropic \*ELASTIC, and on orthotropic \*ELASTIC creep with an \*ORIENTATION, creep under NLGEOM, and creep after a \*PLASTIC with isotropic and with combined hardening under NLGEOM and with kinematic hardening without NLGEOM. LAW=USER and any other LAW, \*CREEP on anisotropic \*ELASTIC (as in ccx) and temperature tables are errors, and so is a nonpositive A or n, which ccx does not check on orthotropic \*ELASTIC; orthotropic creep on a section with an \*ORIENTATION is an error in a step under NLGEOM, where ccx applies the orientation twice. | 6 | — |
| `*CYCLIC HARDENING` | Partial | The isotropic part of combined hardening: the size of the yield surface against the equivalent plastic strain at one temperature, at most 200 points by increasing plastic strain. As in ccx it must follow a \*PLASTIC with HARDENING=COMBINED or KINEMATIC in its material, on isotropic or orthotropic \*ELASTIC, and is an error after any other \*PLASTIC. Temperature tables are errors. | 1 | — |
| `*CYCLIC SYMMETRY MODEL` | Not supported |  | 32 | 2 |
| `*DAMAGE INITIATION` | Not supported |  | 2 | 0 |
| `*DAMPING` | Accepted (no effect) | Only used by dynamic analyses, which ccx-rs does not support. | 6 | — |
| `*DASHPOT` | Not supported |  | 4 | 0 |
| `*DEFORMATION PLASTICITY` | Partial | The Ramberg-Osgood law from E, nu, yield stress, exponent and yield offset at one temperature. As in ccx the card makes every step nonlinear and switches NLGEOM on, and the law is evaluated at the logarithmic strain. Constants the law cannot be evaluated with (yield stress or yield offset not positive, exponent below 1) are an error. Temperature tables and the material in a \*VISCO step are not supported. | 4 | — |
| `*DENSITY` | Partial | One constant value (used by GRAV and CENTRIF loads). No temperature dependence. | 342 | — |
| `*DEPVAR` | Partial | The number of state variables per integration point, one integer on one data line. As in ccx the largest value of the deck is the number of values every integration point and node gets in the SDV output, zeros beyond what its law keeps. A user material that keeps state variables (SINGLE_CRYSTAL 60, SINGLE_CRYSTAL_CREEP 24) needs the card in its own material with at least that value: a smaller value or no card is an error, where ccx does not check. Parameters are errors. | 3 | — |
| `*DESIGN RESPONSE` | Not supported |  | 27 | 0 |
| `*DESIGN VARIABLES` | Not supported |  | 27 | 0 |
| `*DFLUX` | Not supported |  | 6 | 0 |
| `*DISTRIBUTING` | Not supported |  | 9 | 7 |
| `*DISTRIBUTING COUPLING` | Partial | ELSET=, the set of the one DCOUP3D element whose node is the reference node, and lines of a node or node set with its weight, before the first step. Per direction one MPC makes the weighted mean displacement of the listed nodes the displacement of the reference node, the first listed node being the dependent one (ccx distributingcouplings.f); a force on the reference node so reaches the nodes in proportion to their weights. As in ccx the card may stand before the sets it names. No node listed twice on one card and no reference node among the listed nodes (ccx 2.24 keeps the two terms apart and loses a part of the load), no zero weight on the first node, no card in a step. | 9 | — |
| `*DISTRIBUTION` | Partial | Rectangular element orientations for an \*ORIENTATION used by a \*SOLID SECTION, one per element or element set. No TABLE=, LOCATION=, cylindrical systems or per-integration-point orientations. | 2 | — |
| `*DISTRIBUTIONTABLE` † | Not supported |  | 0 | 0 |
| `*DLOAD` | Partial | Uniform face pressure Pn (on elements, element sets or surfaces), PnNP with the pressure given by a \*BOUNDARY on DOF 2 of the node (no fluid network pressure), GRAV, CENTRIF (one per element) and BX/BY/BZ, with OP= and AMPLITUDE=. Under NLGEOM a pressure Pn follows the deformed face as in ccx's static steps: it acts on the geometry of the previous iteration and adds nothing to the tangent stiffness. A nonlinear step takes no PnNP or CENTRIF loads (a CENTRIF load removed by OP=NEW ramps down over the step that removes it and stops counting after it) and no AMPLITUDE= on GRAV, CENTRIF or BX/BY/BZ (\*STEP, AMPLITUDE=STEP applies their full value from the first increment). No NEWTON, non-uniform (user subroutine) or edge loads. | 159 | — |
| `*DSLOAD` | Partial | Uniform pressure P on an element-face surface, with OP= and AMPLITUDE=; under NLGEOM it follows the deformed faces, as \*DLOAD Pn does. No PnNU or other labels, TIME DELAY, LOAD CASE, SECTOR, SUBMODEL, STEP or DATASET. | 4 | — |
| `*DYNAMIC` | Not supported |  | 54 | 30 |
| `*EL FILE` | Partial | Outputs S, E, ERR, NOE, PEEQ, PE, CEEQ and SDV, with GLOBAL= and FREQUENCY=. POSITION= is accepted with a warning and has no effect whatever its value, as in ccx 2.24, which does not know the parameter and writes values at the nodes in any case. PEEQ is the equivalent plastic strain, a scalar (creep strain included), as in ccx, which writes its PEEQ for PE and CEEQ; in a deck without a plastic or creep material the request is dropped with a warning, as in ccx. SDV is the state variables of the material laws in ccx's number and order, extrapolated to the nodes like the stress; as in ccx every node gets as many as the material of the deck with the most has (the largest \*DEPVAR, 60 with the user material SINGLE_CRYSTAL and 24 with SINGLE_CRYSTAL_CREEP, 20 with \*PLASTIC or \*CREEP on orthotropic \*ELASTIC, 14 with \*CREEP and 13 with \*PLASTIC on isotropic \*ELASTIC, 7 with \*MOHR COULOMB, 1 with \*DEFORMATION PLASTICITY), with zeros where a law has fewer. No NSET, TIME POINTS or OUTPUT=. | 140 | — |
| `*EL PRINT` | Partial | Outputs S, E, PEEQ, PE, CEEQ, SDV, COORD, CENT and ELSE, with ELSET=, TOTALS=, GLOBAL= and FREQUENCY=. SDV is the state variables of the material laws on one line per integration point, as many as on \*EL FILE and always in global axes, as in ccx. PEEQ is the equivalent plastic strain, a scalar (creep strain included), as in ccx, which writes its PEEQ for PE and CEEQ; in a deck without a plastic or creep material the request is dropped with a warning, as in ccx. ELSE is the internal energy of each element: the work of the stress on the mechanical strain per reference volume, summed over the increments by the trapezoidal rule as in ccx (resultsmech.f), integrated over the element; a linear step counts from the undeformed state. TOTALS=YES adds the total over the set and TOTALS=ONLY prints the total alone; as in ccx only ELSE has a total, and the other outputs print the same with any TOTALS. As in ccx a nonlinear step after the first step cannot be the first to request ELSE. ENER is that energy per reference volume at each integration point, for linear elastic material (\*ELASTIC of any TYPE) in steps that do not iterate. No ENER with another material law or in a nonlinear step, no ELKE, EVOL, EMAS, EBHE or other outputs, and no TIME POINTS. | 183 | — |
| `*ELASTIC` | Partial | All TYPEs (ISO, ORTHO, ENGINEERING CONSTANTS, ANISO) at one temperature; as in ccx, constants 11-16 missing from the second ANISO line read as 0. As in ccx an \*ELASTIC after another card that gave the material a law (\*PLASTIC, \*USER MATERIAL, ...) replaces that law by linear elasticity, while the output keeps what the replaced card added: PEEQ and its number of state variables in SDV are still written, as zeros. No temperature tables. | 476 | — |
| `*ELECTRICAL CONDUCTIVITY` | Accepted (no effect) | Only used by electromagnetic analyses, which ccx-rs does not support. | 3 | — |
| `*ELECTROMAGNETICS` | Not supported |  | 3 | 0 |
| `*ELEMENT` | Partial | TYPE= one of the supported element types, with ELSET=. No PARENT=. | 637 | — |
| `*ELEMENT OUTPUT` | Not supported |  | 0 | 0 |
| `*ELSET` | Supported |  | 233 | — |
| `*END STEP` | Supported |  | 642 | — |
| `*ENDASSEMBLY` † | Accepted (no effect) | Abaqus assembly card that ccx skips as unknown; ccx-rs skips it too. | 2 | — |
| `*ENDINSTANCE` † | Accepted (no effect) | Abaqus assembly card that ccx skips as unknown; ccx-rs skips it too. | 0 | — |
| `*ENDPART` † | Accepted (no effect) | Abaqus assembly card that ccx skips as unknown; ccx-rs skips it too. | 0 | — |
| `*EQUATION` | Partial | Translational DOFs 1-3, before the first \*STEP only. No REMOVE or REMOVE ALL. | 59 | — |
| `*EXPANSION` | Accepted (no effect) | Thermal expansion: ccx-rs has no temperature loads, so it has no effect. | 63 | — |
| `*FEASIBLE DIRECTION` | Not supported |  | 3 | 0 |
| `*FILM` | Not supported |  | 14 | 0 |
| `*FILTER` | Not supported |  | 14 | 0 |
| `*FLUID CONSTANTS` | Accepted (no effect) | Only used by fluid and network analyses, which ccx-rs does not support. | 115 | — |
| `*FLUID SECTION` | Not supported |  | 105 | 0 |
| `*FREQUENCY` | Not supported |  | 90 | 13 |
| `*FRICTION` | Partial | Under a \*SURFACE INTERACTION, before the first step: a positive friction coefficient and the stick slope, the shear stress per tangential displacement of a contact point that sticks. A contact point (a slave integration point of a surface-to-surface pair, a slave node of a node-to-surface pair) sticks while its shear stress is below the friction coefficient times its pressure and slides at that stress from there (Coulomb friction, ccx springforc_f2f.f and springforc_n2f.f). With PRESSURE-OVERCLOSURE=TIED the surfaces never slide and the coefficient is not used. In a step only after a \*CHANGE FRICTION card, which it then belongs to. As in ccx the last line of the card counts. No stick slope that is not positive (ccx then takes half the first constant of the first material), and not for \*TIE. | 34 | — |
| `*GAP` | Not supported |  | 2 | 0 |
| `*GAP CONDUCTANCE` | Not supported |  | 3 | 0 |
| `*GAP HEAT GENERATION` | Not supported |  | 2 | 0 |
| `*GEOMETRIC CONSTRAINT` | Not supported |  | 0 | 0 |
| `*GEOMETRIC TOLERANCES` | Not supported |  | 1 | 0 |
| `*GREEN` | Not supported |  | 6 | 3 |
| `*HCF` | Not supported |  | 2 | 0 |
| `*HEADING` | Supported |  | 304 | — |
| `*HEAT TRANSFER` | Not supported |  | 131 | 4 |
| `*HYPERELASTIC` | Partial | NEO HOOKE (C10, D1) and OGDEN with N=1 (mu1, alpha1, D1), at one temperature. As in ccx the card makes every step nonlinear and switches NLGEOM on for every step, and a zero D1 is replaced by the value that gives a Poisson's ratio of 0.475, with a warning. ARRUDA-BOYCE, MOONEY-RIVLIN, POLYNOMIAL (ccx's default without a model), REDUCED POLYNOMIAL, VAN DER WAALS, YEOH, OGDEN with N=2 or N=3, temperature tables and the material in a \*VISCO step are errors. | 2 | — |
| `*HYPERFOAM` | Partial | N=2 (mu1, alpha1, mu2, alpha2, nu1, nu2), at one temperature. As in ccx the card makes every step nonlinear and switches NLGEOM on for every step. N=1 (ccx's default without N=), N=3, temperature tables and the material in a \*VISCO step are errors. | 1 | — |
| `*INCLUDE` | Supported |  | 1 | — |
| `*INITIAL CONDITIONS` | Not supported |  | 167 | 5 |
| `*INITIAL MESH` | Not supported |  | 0 | 0 |
| `*INITIAL STRAIN INCREASE` | Not supported |  | 1 | 0 |
| `*INSTANCE` † | Accepted (no effect) | Abaqus assembly card that ccx skips as unknown; ccx-rs skips it too, so instance positioning data is ignored as in ccx. | 0 | — |
| `*KINEMATIC` | Partial | After \*COUPLING: each line first DOF[, last DOF] of DOFs 1-3. Without ORIENTATION= each node of the surface follows the reference node in these global directions by the MPC of a rigid body: in a step that does not iterate u = u_ref + w x (x - x_ref) with the coordinates of the input (ccx rigidmpc.f), in a nonlinear step the finite rotation by the rotation vector w, linearised anew in every iteration (see \*RIGID BODY). With ORIENTATION=, rectangular or cylindrical, ccx's scheme (couplings.f, mpcadd.f): every node of the surface gets a duplicate that follows the reference node in all directions, and the node is tied to its duplicate in the listed local directions at its position; the dependent DOF of such an MPC is the global DOF with the largest component of the local direction that is not a dependent DOF yet (among equal components ccx's sort may pick another one, which changes the result by round-off only). The duplicates and the rotation node are not printed and, as in ccx, not in the .frd. A rotation or translation of the reference node that moves no node of the surface is left out of the system, where ccx 2.24 keeps an unknown without stiffness: such a DOF needs a \*BOUNDARY in ccx. A node of the surface whose DOF is already the dependent DOF of an MPC is an error (ccx leaves the constraint out without a warning), as is a line with a DOF above 3 (as in ccx) and a card without a data line. With ORIENTATION= no deck with a nonlinear step: the MPCs along the local directions depend on the nonlinear MPCs of the duplicates, for which ccx makes all MPCs anew in every iteration. | 6 | — |
| `*MAGNETIC PERMEABILITY` | Accepted (no effect) | Only used by electromagnetic analyses, which ccx-rs does not support. | 3 | — |
| `*MASS` | Not supported |  | 4 | 0 |
| `*MASSFLOW` † | Not supported |  | 0 | 0 |
| `*MATERIAL` | Supported |  | 632 | — |
| `*MATRIX ASSEMBLE` | Not supported |  | 4 | 2 |
| `*MEMBRANE` † | Accepted (no effect) | Not a CalculiX keyword (test deck c3d6 uses it); ccx skips it as unknown and ccx-rs skips it too. | 1 | — |
| `*MEMBRANE SECTION` | Not supported |  | 3 | 0 |
| `*MODAL DAMPING` | Not supported |  | 22 | 0 |
| `*MODAL DYNAMIC` | Not supported |  | 19 | 0 |
| `*MODEL CHANGE` | Not supported |  | 10 | 6 |
| `*MOHR COULOMB` | Partial | The friction angle and the dilation angle in degrees at one temperature, after the isotropic \*ELASTIC of the material and followed by \*MOHR COULOMB HARDENING. As in ccx the card makes every step nonlinear, under NLGEOM the law is evaluated at the logarithmic strain (no suite deck has that; a hand-written deck compares it with ccx 2.24), and the plastic strain is not kept from one increment to the next (ccx's routine never stores it), so that only the equivalent plastic strain carries the history, through the cohesion. Where the stress returns to the apex of the yield surface the tangent is ccx's, which has two wrong signs there (mohrcoulomb.f inverts a 3x3 matrix with them) and is not the derivative of the stress: such increments converge slowly or are cut back, as in ccx. A friction angle not between 0 and 90 degrees, a dilation angle not between -90 and 90 degrees, orthotropic or anisotropic \*ELASTIC, temperature tables and the material in a \*VISCO step are errors. | 2 | — |
| `*MOHR COULOMB HARDENING` | Partial | The cohesion against the equivalent plastic strain at one temperature, at most 200 points by increasing plastic strain, after the \*MOHR COULOMB of the material. Temperature tables are errors. | 2 | — |
| `*MPC` | Partial | MEANROT before the first step, in a deck whose steps do not iterate: each node three times in a row, then the axis node, over any number of lines. The coordinates of the axis node are the direction of the axis, which runs through the centre of the nodes; its DOF 1 holds their mean rotation about it, so a \*BOUNDARY there prescribes the angle and a \*CLOAD is a moment. One MPC with the coefficients of ccx usermpc.f from the input coordinates: sum of (a x p_i)/\|p_i\|^2 . (u_i - mean u) = n theta. As in ccx the dependent DOF is the largest coefficient of the first node that has one on a DOF without an earlier \*BOUNDARY or MPC. The axis node need not belong to an element; it is printed by \*NODE PRINT and, as in ccx, left out of the .frd. No STRAIGHT, PLANE, BEAM, DIST or USER, no node set in place of the nodes, no deck with a nonlinear step (NLGEOM, a nonlinear material or contact), no node with a \*TRANSFORM, no node listed twice, no node on the axis (ccx leaves it out with a warning) and no card for which no dependent DOF is left (ccx makes no MPC and warns). | 11 | — |
| `*NETWORK MPC` | Not supported |  | 1 | 0 |
| `*NO ANALYSIS` | Supported |  | 1 | — |
| `*NODAL THICKNESS` | Not supported |  | 12 | 0 |
| `*NODE` | Supported |  | 638 | — |
| `*NODE FILE` | Partial | Outputs U and RF, with GLOBAL= and FREQUENCY=. No NSET, TIME POINTS or OUTPUT=. | 174 | — |
| `*NODE OUTPUT` | Not supported |  | 0 | 0 |
| `*NODE PRINT` | Partial | Outputs U and RF, with NSET=, TOTALS=, GLOBAL= and FREQUENCY=. No TIME POINTS. | 401 | — |
| `*NORMAL` | Not supported |  | 1 | 0 |
| `*NSET` | Supported |  | 474 | — |
| `*OBJECTIVE` | Not supported |  | 3 | 0 |
| `*ORIENTATION` | Partial | Rectangular systems (SYSTEM=R) given by the coordinates of two points (DEFINITION=COORDINATES or none), with an optional extra rotation, or by a \*DISTRIBUTION (without an extra rotation). Cylindrical systems (SYSTEM=C, two points on the axis) for the ORIENTATION= of a \*COUPLING only: on a \*SOLID SECTION they are an error. No other DEFINITION. | 21 | — |
| `*OUTPUT` | Partial | FREQUENCY=n sets which increments of a nonlinear step are written, from this step on, like FREQUENCY= on \*NODE PRINT, \*EL PRINT, \*CONTACT PRINT, \*NODE FILE, \*EL FILE and \*CONTACT FILE (every n-th and the last; 0 and negative values change nothing); a linear static step has one increment. FIELD and HISTORY are accepted with no effect, as ccx ignores them. No FREQUENCYF= or other parameters. | 1 | — |
| `*PART` † | Accepted (no effect) | Abaqus assembly card that ccx skips as unknown; ccx-rs skips it too. | 1 | — |
| `*PHYSICAL CONSTANTS` | Accepted (no effect) | Absolute zero, Stefan-Boltzmann and gravitational constants: only used by thermal, radiation and NEWTON loads, which ccx-rs does not support. | 34 | — |
| `*PLASTIC` | Partial | On isotropic or orthotropic \*ELASTIC: the stress against the equivalent plastic strain at one temperature, at most 200 points by increasing plastic strain (ccx does not check the order). Isotropic hardening (the default, or HARDENING=ISOTROPIC), kinematic hardening (HARDENING=KINEMATIC or COMBINED, which ccx does not tell apart) and combined hardening (either of the two followed by \*CYCLIC HARDENING). On isotropic \*ELASTIC small-strain without NLGEOM and finite-strain under NLGEOM, as in ccx; as in ccx the card makes every step nonlinear, and without NLGEOM the back stress of kinematic and combined hardening moves against the plastic flow (incplas_lin.f), so that a reversed load does not yield early and the result depends on the increments. On orthotropic \*ELASTIC (TYPE=ORTHO or ENGINEERING CONSTANTS) ccx integrates with another routine (ortho_plas.f, 20 state variables): it takes the logarithmic strain under NLGEOM, its yield surface moves with the plastic flow under kinematic and combined hardening, it never asks for a smaller increment, and its tangent is the one of the pass of its local iteration before the last, so the iterations of an increment are ccx's rather than those of a consistent tangent. Under NLGEOM the routine for isotropic \*ELASTIC (incplas.f) falls back to a bracketing search when its Newton iteration fails; no deck reaches that search, so it is not compared with ccx. In a \*VISCO step a \*PLASTIC without \*CREEP is accepted on isotropic \*ELASTIC under NLGEOM only (a hand-written deck compares it). HARDENING=USER and JOHNSON COOK, \*PLASTIC on anisotropic \*ELASTIC (as in ccx) and temperature tables are errors; orthotropic plasticity on a section with an \*ORIENTATION is an error in a step under NLGEOM, where ccx applies the orientation twice, and so is a \*PLASTIC without \*CREEP on isotropic \*ELASTIC in a \*VISCO step without NLGEOM, where ccx sizes the increments by a creep strain it never set. | 23 | — |
| `*PRE-TENSION SECTION` | Not supported |  | 9 | 0 |
| `*RADIATE` | Not supported |  | 10 | 0 |
| `*RANDOMFIELD` † | Not supported |  | 0 | 0 |
| `*RATE DEPENDENT` | Not supported |  | 2 | 0 |
| `*REFINE MESH` | Not supported |  | 11 | 8 |
| `*RESTART` | Accepted (no effect) | Only WRITE without READ is accepted, and ccx-rs writes no restart file. READ is rejected. | 9 | — |
| `*RETAINED NODAL DOFS` | Not supported |  | 4 | 0 |
| `*RIGID BODY` | Partial | NSET=, REF NODE= and ROT NODE=, all three required, before the first step. Each node of the set follows the translation of the reference node and the rotation held on DOFs 1-3 of the rotation node, by one MPC per direction. In a step that does not iterate it is u = u_ref + w x (x - x_ref) with the coordinates of the input (ccx rigidmpc.f, which ccx solves with unchanged there). In a nonlinear step (NLGEOM or a nonlinear material) it is the nonlinear MPC u = u_ref + (R(w) - 1)(x - x_ref) with the rotation R by the angle \|w\| about the rotation vector w, as ccx has it (nonlinmpc.f): linearised at the displacements of the start of every increment and of every iteration from the second on, with what the constraint is violated by as the inhomogeneous term of the MPC, so that the body is rigid at any rotation once the increment has converged; the convergence check has no term for it, as in ccx. The dependent DOF of such an MPC never changes. A \*BOUNDARY on DOFs 1-3 of the rotation node prescribes a rotation, a \*CLOAD there is a moment. The two nodes need not belong to an element; they are printed by \*NODE PRINT and, as in ccx, left out of the .frd. No ELSET= or PINNSET=, no card without REF NODE= or ROT NODE= (ccx then makes the node), no deck with a \*CONTACT PAIR, no node of the body with a \*TRANSFORM, and no node of the set that is the dependent DOF of an earlier MPC (ccx leaves that DOF out with a warning). In a deck with a nonlinear step no other MPC (\*EQUATION, \*TIE, ...) may have a node of the body as a term, nor govern its reference or rotation node: ccx then makes all MPCs anew in every iteration, which is not ported. | 4 | — |
| `*ROBUST DESIGN` | Not supported |  | 1 | 0 |
| `*SECTION PRINT` | Partial | SOF, SOM and SOAREA (all three print the same force and moment statistics) on an element-face surface. No DRAG or FLUX, FREQUENCYF or TIME POINTS. | 15 | — |
| `*SELECT CYCLIC SYMMETRY MODES` | Not supported |  | 24 | 0 |
| `*SENSITIVITY` | Not supported |  | 27 | 0 |
| `*SHELL SECTION` | Not supported |  | 42 | 0 |
| `*SOLID SECTION` | Supported |  | 476 | — |
| `*SPECIFIC GAS CONSTANT` | Accepted (no effect) | Only used by gas network analyses, which ccx-rs does not support. | 67 | — |
| `*SPECIFIC HEAT` | Accepted (no effect) | Heat-transfer material data: only used by thermal analyses, which ccx-rs does not support. | 34 | — |
| `*SPRING` | Not supported |  | 17 | 0 |
| `*STATIC` | Partial | Initial increment and step time period, with ccx's defaults and checks, and DIRECT. In a nonlinear step: fixed (DIRECT) increments, or ccx's automatic incrementation (growth, cutbacks, a shortened last increment) bounded by the minimum and maximum increment, with ccx's defaults for blank or too small fields and an initial increment above the maximum reduced to it. Negative minimum or maximum increments are not supported. No TIME RESET or TOTAL TIME AT START. | 355 | — |
| `*STEADY STATE DYNAMICS` | Not supported |  | 19 | 0 |
| `*STEP` | Partial | NLGEOM, kept by every later step as in ccx (NLGEOM=NO only before it), and INC= (the most increments of a nonlinear step); INCF= is accepted and has no effect. In a nonlinear step loads and prescribed displacements ramp linearly from their values at the end of the previous step, as in ccx (a newly prescribed DOF from where ccx starts it, also after OP=NEW and on transformed nodes). AMPLITUDE=STEP applies the full value of the step's load and boundary cards without an amplitude (body loads included) from the first increment; AMPLITUDE=RAMP is the default ramp. Under NLGEOM pressures follow the deformed faces. As in ccx, a deck with a nonlinear material (\*USER MATERIAL) or a contact pair solves every step by the nonlinear procedure; without NLGEOM such a step has small-strain kinematics and pressures on the undeformed faces. A nonlinear step takes no PnNP or CENTRIF loads and no AMPLITUDE= on \*DLOAD body loads yet. No PERTURBATION, other AMPLITUDE= values, SHOCK SMOOTHING or THERMAL NETWORK. | 642 | — |
| `*SUBMODEL` | Not supported |  | 9 | 4 |
| `*SUBSTRUCTURE GENERATE` | Not supported |  | 4 | 0 |
| `*SUBSTRUCTURE MATRIX OUTPUT` | Not supported |  | 4 | 0 |
| `*SURFACE` | Partial | Element-face surfaces (TYPE=ELEMENT, faces S1-Sn), and surfaces of nodes (TYPE=NODE, one node or node set per line) as the slave surface of a node-to-surface contact pair or of a \*TIE. A surface of nodes has no other use: it is no master surface, no slave surface of a surface-to-surface pair and carries no load. | 142 | — |
| `*SURFACE BEHAVIOR` | Partial | PRESSURE-OVERCLOSURE=LINEAR or TIED with its slope, and EXPONENTIAL (c0, p0) with node-to-surface contact. As in ccx the tension value and the clearance constant of LINEAR act in node-to-surface contact only. HARD is reduced to LINEAR with a warning, as in ccx 2.24, and a slope that is missing or not positive is ccx's default with a warning: 50 times the first elastic constant of the first material. In a step only after a \*CHANGE SURFACE BEHAVIOR card, which it then belongs to. No TABULAR, no EXPONENTIAL with surface-to-surface contact, no TIED with node-to-surface contact or without the stick slope of a \*FRICTION card, no LINEAR without a positive tension value in node-to-surface contact, and no default slope when the first material has another law than \*ELASTIC alone. | 76 | — |
| `*SURFACE INTERACTION` | Partial | NAME= with a \*SURFACE BEHAVIOR and, optionally (for a tied behaviour always), a \*FRICTION card; it is listed after the materials in the .frd header, as in ccx. No \*CONTACT DAMPING or \*GAP CONDUCTANCE under it. | 77 | — |
| `*TEMPERATURE` | Not supported |  | 53 | 0 |
| `*TIE` | Partial | NAME=, POSITION TOLERANCE= and ADJUST=NO with one data line, the slave and the master surface, before the first step. Each node of the slave surface (of element faces or of nodes) is fixed by one MPC per direction to the nodes of the master face it is projected onto, and moved onto that face unless ADJUST=NO (ccx tiedcontact.c, gentiedmpc.f). As in ccx a node is tied if it lies opposite a master face within 2.5 % of a mean size of the master triangles of all ties, and no further from it than POSITION TOLERANCE=, which is that same length by default. A slave node that is not tied, and a slave DOF that gets no MPC because it has a boundary condition in the first step or is the dependent DOF of an MPC, are named in a warning. No CYCLIC SYMMETRY (epic K) or MULTISTAGE, no other value of ADJUST=, no master surface of nodes, no card in a step, and no slave node with both a \*TRANSFORM and a boundary condition in the first step. | 38 | — |
| `*TIME POINTS` | Not supported |  | 4 | 1 |
| `*TRANSFORM` | Supported |  | 29 | — |
| `*TRANSFORMF` † | Not supported |  | 0 | 0 |
| `*UNCOUPLED TEMPERATURE-DISPLACEMENT` | Not supported |  | 1 | 0 |
| `*USE REFINED MESH` | Not supported |  | 1 | 1 |
| `*USER ELEMENT` | Not supported |  | 9 | 0 |
| `*USER MATERIAL` | Partial | CONSTANTS=n with the constants at one temperature, eight to a line as in ccx; a value after the last constant is the temperature and has no effect. The law is one of ccx's built-in laws, selected by the start of the material name as in ccx (umat_main.f). Built are LIN_ISO_EL (isotropic linear elasticity), ABAQUS and ABAQUSNL, CIARLET_EL (Ciarlet's compressible hyperelastic law from E and nu), UNDO_NLGEOM_LIN_ISO_EL and UNDO_NLGEOM_LIN_EL (linear elasticity of the Biot strain, which a rigid rotation under NLGEOM leaves at zero; the first isotropic and reporting the Biot strain as E, the second with 2, 9 or 21 constants in the order of \*ELASTIC, along the section's \*ORIENTATION; any other number of constants is an error), SINGLE_CRYSTAL and SINGLE_CRYSTAL_CREEP. SINGLE_CRYSTAL is viscoplastic slip of a cubic crystal on 12 octahedral and 6 cubic slip systems, with isotropic and kinematic hardening (21 constants: C1111, C1122, C1212, then K, n, c, d, phi, delta, r0, Q, b of the octahedral and of the cubic systems; 60 state variables: the plastic strain, then per system the isotropic hardening stress, the kinematic hardening stress and the accumulated slip); SINGLE_CRYSTAL_CREEP is power-law creep on the same systems (7 constants: C1111, C1122, C1212, then K, n of both families; 24 state variables: the creep strain and the accumulated slip per system), which creeps in \*STATIC steps as well and gives the CETOL criterion of \*VISCO nothing. The crystal axes are the section's \*ORIENTATION; both split the strain they get additively, the Green-Lagrange strain under NLGEOM, as in ccx. Both need a \*DEPVAR of at least their number of state variables and at least their number of constants. If SINGLE_CRYSTAL finds no slip in 100 passes of its local iteration the run stops, as in ccx; SINGLE_CRYSTAL_CREEP then asks for a quarter of the increment; no deck reaches that request, so it is not compared with ccx. ABAQUS and ABAQUSNL are ccx's interfaces for Abaqus-style routines (ABAQUSNL hands the routine the logarithmic strain) and run ccx's sample routine umat.f only: isotropic linear elasticity from E, nu; no other routine can be supplied. A name that selects another of ccx's built-in laws (ANISO_CREEP, COMPRESSION_ONLY, ELASTIC_FIBER, IDEAL_GAS, JOHNSONCOOK, LIN_EL_COROT, TENSION_ONLY) or none of them is an error: no user code is loaded (no USER routine, no @library). As in ccx the card makes every step nonlinear and switches NLGEOM off until a \*STEP, NLGEOM. A card without data lines gives the material no law: as in ccx a following \*ELASTIC is then its law, whatever the material's name; without one the deck is an error. TYPE=THERMAL, temperature tables and a user material in a \*VISCO step are not supported. | 20 | — |
| `*USER SECTION` | Not supported |  | 6 | 0 |
| `*VALUES AT INFINITY` | Not supported |  | 1 | 0 |
| `*VIEWFACTOR` | Not supported |  | 2 | 0 |
| `*VISCO` | Partial | A quasi-static step in which \*CREEP materials creep: the data line, DIRECT and the automatic incrementation of \*STATIC in a nonlinear step, and CETOL=, the largest creep strain an increment may add beyond what the creep rate at its start gives. An increment beyond it is cut back to 0.85 CETOL over that excess of its size (da of \*CONTROLS) once it has taken four iterations (i0), and stops a DIRECT step. CETOL= must be positive on the first \*VISCO and holds for later ones, as in ccx. Loads and prescribed displacements without an amplitude act at their full values from the start of the step, as in ccx; \*STEP, AMPLITUDE=RAMP, which would ramp them, is an error. NLGEOM on the card does nothing: ccx 2.24 does not know the parameter there (viscos.f reads SOLVER=, DIRECT and CETOL=), warns and runs the step with the kinematics of its \*STEP card, and so does ccx-rs, with a warning. CETOL limits only creep on isotropic \*ELASTIC: creep on orthotropic \*ELASTIC adds nothing to the criterion, as in ccx. The materials of a \*VISCO step must be ones a deck compares with ccx 2.24 in such a step: \*CREEP materials, linear elastic ones (a deck with only those and without NLGEOM solves the step as a linear static step, as ccx does) and, under NLGEOM, \*PLASTIC without \*CREEP on isotropic \*ELASTIC. Any other material law in a \*VISCO step is an error naming the material and the step (\*DEFORMATION PLASTICITY, \*HYPERELASTIC, \*HYPERFOAM, \*MOHR COULOMB, \*USER MATERIAL, \*PLASTIC without \*CREEP on orthotropic \*ELASTIC, and \*PLASTIC without \*CREEP on isotropic \*ELASTIC without NLGEOM, where ccx sizes the increments by a creep strain it never set). Negative minimum or maximum increments are not supported. | 7 | — |

</details>

### Behaviour differences from ccx 2.24

| What | ccx 2.24 | ccx-rs | Why |
| --- | --- | --- | --- |
| Singular models | Does not detect rigid-body modes from missing boundary conditions: exits 0 with displacements of about 1e11-1e12. | Stops with "the stiffness matrix is singular" and a non-zero exit code, keeping the .dat and .frd output written before it (as on any error once solving has begun). | Such a model has no unique solution, and the large displacements look like a result. These decks are not compared with ccx. |
| Unknown keywords and parameters | Warns and skips a card it cannot interpret. | Stops with a hard error naming the keyword (or parameter) and its line, except for the keywords marked Accepted (no effect). | A skipped card silently changes the model. The README's keyword table lists every skipped keyword as Accepted (no effect), with the reason it cannot change a linear static result. |
| Exact keyword matching | Matches keyword and parameter names as prefixes of the blank-stripped text: \*STATICS is read as \*STATIC, and Abaqus \*ELEMENT OUTPUT as \*ELEMENT. | Matches names exactly and rejects the rest. Parameter values keep ccx's prefix rules where ccx documents them (TYPE=ISO\*, ORTHO\*, ENGINEERING CONSTANTS\*, ANISO\*). | Prefix matching turns typos and foreign keywords into a different card without a word. |
| Long real fields | Reads real numbers as 20 characters and silently truncates longer fields (-9.52380952380952e-05 becomes -9.52). | Reads the full field and warns, with file and line, that ccx would truncate it. | Silent truncation can change a value by orders of magnitude. The benchmark generators write at most 20 characters, so both solvers see the same model. |
| \*EQUATION with a repeated DOF | A DOF that appears twice in one equation (and is not cascaded) gives unbalanced reactions. | Merges the terms and gives balanced reactions. | This is a ccx 2.24 defect. Such decks are not used in ccx comparisons. |
| MPCs that depend on each other | Resolves mutually dependent MPCs by its cascade; a dependent coefficient that becomes zero gives a warning and is replaced by 1e-5 times the smallest coefficient. | Resolves them by Gauss-Jordan elimination like the cascade; a dependent coefficient that becomes zero is an error, in check mode too. | The substituted coefficient is arbitrary and makes the constraint meaningless. The suite deck beammrlinx_same (mean rotations and a mean-displacement coupling on the same nodes) is such a deck: its ccx 2.24 reactions are polluted, and it is listed in tests/suite/excluded.txt. |
| \*TIE: the slave nodes that are not tied | Prints a warning per node and DOF and writes the nodes to the file jobname_WarnNodeMissTiedContact.nam. | Names them in at most three warnings per tie (no master face opposite, too far away, DOF already constrained) and writes no file. | The file is an input for a pre-processor, not a result; the warnings hold the same nodes. |
| Cylindrical \*ORIENTATION | Supports \*ORIENTATION, SYSTEM=C. | Accepts SYSTEM=C for the local directions of a \*COUPLING only and rejects it on a \*SOLID SECTION; SYSTEM=R is supported, and so is \*TRANSFORM, TYPE=C for boundary conditions and loads. | A cylindrical material system needs a material matrix per integration point, which ccx-rs does not have yet. |
| \*BOUNDARY, FIXED with AMPLITUDE= | Accepts FIXED together with AMPLITUDE=. | Rejects the combination with a hard error. | FIXED takes its value from the previous step; scaling it by an amplitude is not ported. |
| ELSE first requested in a later nonlinear step | Solves the steps before it, then stops with exit status 201 ("in nonlinear calculations energy output requests, if any, must be specified in the first step"), keeping their output. | Rejects the deck when reading it, with the same reason and the number of the step, before any step is solved. | The deck cannot run to its end in either solver; ccx-rs reports it before solving, as it does for other input it does not run. |
| An element in two CENTRIF loads | Applies one of them, the last in the order of the set names (mafillsm.f), and prints the first as CENT (printoutelem.f). A repeated CENTRIF line on the same set counts as a second load if its axis differs, or if its point lies beyond the old point in the axis direction (bodyadd.f); a load removed by OP=NEW still counts. | Rejects the deck with a hard error naming the element. | Which load ccx applies depends on set-name order, and the force and the CENT output disagree. |
| Empty sets with a section | Runs with section-less elements when an \*ELSET with no members is given a \*SOLID SECTION (test deck opt2). | Rejects the deck, as the CalculiX development source does. | Elements without a section are undefined behaviour in ccx 2.24. |
| Input limits | Splits lines longer than 1319 characters and truncates fields longer than 132 characters. | Does neither. More than 16 fields on a data line is an error; \*INCLUDE nests up to 9 levels, as in ccx. | Splitting and truncation silently change the input. |
| \*STATIC solver choice | Solves with the direct solver named by SOLVER= (SPOOLES, PARDISO, PASTIX) or with ITERATIVE SCALING / ITERATIVE CHOLESKY. | Accepts the direct and the iterative solvers and solves all of them with its own direct sparse Cholesky (in Newton iterations, an indefinite tangent falls back to a pivoting LBLT factorization, and the unsymmetric tangent of contact with sliding friction is solved by a sparse LU factorization with partial pivoting); for ITERATIVE SCALING / ITERATIVE CHOLESKY it prints a warning. Unknown values are hard errors. | The direct solvers give the same results; the iterative ones converge only to ccx's iterative tolerance, so the warning says results differ from ccx within that tolerance. The test deck beampis is compared at a looser tolerance and beampic is excluded (see the tolerance decision and comparison note in bench/REPORT.md). |
| Nonlinear increments that do not converge | Reattempts an increment with a smaller size after divergence or too slow convergence (not under DIRECT). It stops with exit status 201 after too many cutbacks or iterations, divergence under DIRECT, an increment below the minimum or INC= reached, keeping the output of the converged increments and adding the last iterate and its residual forces to the .frd. It prints no error message when an increment diverges under DIRECT. | Reattempts and stops at the same increments, with exit status 201 and the same .dat and .frd. Every stop prints an error naming the step, the increment and the reason, also for divergence under DIRECT. | A failed run should never look like a finished one. |
| A face pressure added in a later nonlinear step | Keeps face pressures sorted by element and label (loadadd.f) but does not shift their end-of-step values of the previous step (xloadold) when a new pressure is inserted before existing ones, so in the next nonlinear step the pressures after the inserted one ramp from the previous value of their neighbour. | Ramps every face pressure from its own value at the end of the previous step (zero for a new one). | This is a ccx 2.24 defect. A pressure added after all existing ones in that order, or a step whose loaded faces were all loaded before, ramps the same in both. |
| \*STEP, NLGEOM=NO after an NLGEOM step, or in a deck with \*HYPERELASTIC or \*HYPERFOAM | Keeps its nonlinear procedure (Newton iterations) with small-strain elements; a rubber or foam law then takes the linear strain as its Green-Lagrange strain. | Rejects the card with a hard error; before any NLGEOM step and without such a material, NLGEOM=NO is a step without NLGEOM as in ccx. | No suite deck needs the combination. |
| \*USER MATERIAL whose name selects no law | Reads the card and stops at the first stress evaluation ("no user material subroutine defined"). A name starting with USER calls the routine umat_user.f, which is empty unless ccx was rebuilt with the user's code, and a name starting with @ loads a library. | Stops when it reads the card, with an error naming the material and the line, also for USER and @ names and for the built-in laws ccx-rs does not have yet. | ccx-rs loads no user code, and check mode must be able to tell from the input alone whether a deck runs. |
| \*DEPVAR smaller than the state of a user material | Does not check the value: SINGLE_CRYSTAL uses 60 state variables and SINGLE_CRYSTAL_CREEP 24, and with a smaller value, or without the card, the routine reads and writes past the end of the state array. \*DEPVAR in any material raises the number for all of them. | Stops when it reads the deck, naming the \*DEPVAR, its value and the number the law keeps, or the user material without a \*DEPVAR. The card must be in the material of the law. | An out-of-bounds write has no behaviour to follow. |
| State of SINGLE_CRYSTAL at a point that slips in one iteration and not in the next | The routine leaves the state array untouched when a point is elastic (umat_single_crystal.f), so a point that slipped in an earlier iteration of the increment and is elastic in the converged one keeps the state of that earlier iterate. | Such a point keeps the state of the last converged increment. | The state of an abandoned iterate does not belong to the converged solution. This is read from ccx's source; the compared decks agree with ccx. |
| Tangent of a point whose law asks for a smaller increment before the first iteration | A law that cannot integrate a point returns without a tangent, and ccx goes on with the one left in memory by the point it evaluated before (resultsmech.f). At the displacements an attempt starts from this decides the first iteration. For the first point of the element with the lowest number it is what an earlier evaluation of all elements left in a variable that is not kept between calls. | Takes the tangent of the point before in the same element, or of the last point of the element with the next lower number if it has the same material, as ccx does on one thread (tests/decks/mohr_coulomb_apex). The first point of the first element, and an element after one of another material, take the elastic tangent of the law. | Memory left from an earlier call has no behaviour to follow, and with several threads ccx splits the elements differently. In a probe with \*MOHR COULOMB such an attempt was abandoned after 3 iterations in ccx-rs and after 4 in ccx 2.24, with the same increments and output; an attempt that converges could take another number of iterations and so change the next increment. |
| Steps after \*NO ANALYSIS | Reads and runs the deck one step at a time and stops after a \*NO ANALYSIS step, so later steps are neither run nor read: an error in them goes unreported. | Reads and checks the whole deck first, then also stops after the \*NO ANALYSIS step and writes the same .dat and .frd as ccx. | ccx-rs checks all input before it solves anything, so an unsupported or wrong card is never silently skipped. |
| Status and convergence files | Writes the status file job.sta, with one row per attempt of an increment (step, increment, attempt, iterations, total, step and increment time; an abandoned attempt is marked U), and job.cvg, with the residuals of every iteration. | Writes the same job.sta, also for linear steps (one attempt of one iteration each) and for a run stopped by an error. Writes no job.cvg. | The status file shows whether both solvers took the same iterations. It is a diagnostic: comparisons with ccx do not gate it. |
| Run stamps | Writes its version, local date and time, and compile time into the .frd header. | Writes VERSION "ccx-rs x.y.z", UTC date and time, and a blank COMPILETIME. | The output identifies the program that wrote it. Comparisons skip these lines. |
| \*VISCO time period ccx only complains about | Prints an error text for an initial increment or a step time that is not positive, or an initial increment above the step time, and goes on with those values. | Stops with an error. An initial increment above the maximum increment is an error too. | ccx goes on with values its own message calls an error; ccx-rs does not guess what was meant. |
| \*PLASTIC without \*CREEP in a \*VISCO step without NLGEOM | Its small-strain routine (incplas_lin.f) takes the creep strain error of the CETOL criterion for every material in a \*VISCO step: for a material without \*CREEP from a creep strain increment the routine never set and a 14th state variable the material does not have. The step runs, with cutbacks that depend on those values (39 attempts where 14 increments converge without the criterion, in the probe behind this entry). | Stops when it reads the deck, naming the material and the step. Under NLGEOM ccx takes the creep strain error of \*CREEP materials only (incplas.f); there the step runs and takes ccx's increments (tests/decks/visco_plastic_nlgeom). | Values ccx never set have no behaviour to follow. |
| Contact iterations stuck in a local minimum | When the residual is above its smallest so far while the number of contact elements has stopped changing and the corrections are small, ccx leaves out a tenth of the contact elements, chosen at random, in the next iteration and iterates on (ialeatoric in checkconvergence.c and gencontelem_f2f.f). | Reattempts the increment as after a divergence: with the contact stiffness divided by 100, the first time at the same size, later at a quarter of it. The run takes other attempts than ccx from there on, and it can end with too many cutbacks where ccx converges. | A random choice cannot be compared with a reference. Among decks made to be hard on the contact iterations the condition is frequent, mostly late in an increment when few contact elements are left; when ccx's draw then removes none of them, its iterations go on unchanged, which ccx-rs does not follow either. That is always so for a tied pair, of which ccx removes no contact element: there ccx iterates on where ccx-rs reattempts. |
| An increment with contact that reaches 60 iterations in a DIRECT step | Forces a reattempt at 60 iterations only with automatic incrementation; with DIRECT it has no limit of iterations for surface-to-surface contact and iterates until the increment converges or diverges. | Stops at 60 iterations with an error naming the step and increment. | An iteration without a limit can run forever. |
| The default slope of \*SURFACE BEHAVIOR when the first material is not linear elastic | Takes 50 times the first constant of the first material whatever its law, so C10 of a \*HYPERELASTIC material, and zero in a deck without a material. | Takes the default only from a first material defined by \*ELASTIC alone and stops with an error otherwise. | The first constant of another law is not a stiffness the contact could be scaled by. A deck that means it can give the slope on the data line. |
| ADJUST= with a negative distance on \*CONTACT PAIR | Accepts it without a message. It stores 2 plus the distance and reads the distance back from the amount of that sum, so a distance above -4 moves no node, not even a penetrating one, and one below -4 acts as its amount less 4. | Stops with an error. | A negative distance has no meaning, and what ccx does with it follows from how it stores the value. |
| \*CONTACT PAIR cards with different TYPE= in one deck | Accepts them without a message and solves every pair with the type of the last card. | Stops with an error. | A pair solved with another formulation than the one its card asks for is not what the deck says. |
| \*FRICTION without a positive stick slope | Takes half the first constant of the first material as the stick slope, with a warning. | Stops with an error. | The first constant of a material is a stiffness, not a stiffness per length, and for a law other than \*ELASTIC not even that. A deck that means it can give the stick slope on the data line. |
| A tied surface interaction without \*FRICTION, or with node-to-surface contact | Reads the deck and stops with an error in the first iteration: PRESSURE-OVERCLOSURE=TIED needs the stick slope of a \*FRICTION card, and its node-to-surface contact has no tied behaviour. | Stops with an error when it reads the deck. | The deck cannot run in either solver, and check mode must be able to tell from the input alone whether a deck runs. |
| A linear \*SURFACE BEHAVIOR without a tension value in node-to-surface contact | Takes the first constant of the first material over 70000 as the tension value. | Stops with an error. | As for the default slope: the first constant of a material that is not linear elastic is no stiffness. A deck that means it can give the value on the data line. |
| A contact pair in a deck with a \*VISCO step | Solves the \*VISCO step with its contact pairs. | Rejects the deck with a hard error. | No suite deck has both, so creep with contact cannot be compared with ccx yet. |
| Labels of \*CONTACT PRINT and \*CONTACT FILE | Takes a label by its first four characters, so CDISPLACEMENT is CDIS, and skips one it does not know with a warning. | Takes CDIS, CSTR, CELS and CF, and CDISP, CSTRE and CSTRESS as the suite decks write them; any other label is an error. | As for keywords: prefix matching turns a typo into another request, and a skipped label is output the deck asked for and does not get. |
| CF on \*CONTACT PRINT with node-to-surface contact | Skips the label with a warning: the statistics of the contact force exist for surface-to-surface contact only. | Stops with an error. | A skipped label is output the deck asked for and does not get. |
| The friction state of a contact point that sticks again after it slid | Carries the state of the slave integration points of a face to the points of the next increment through a Delaunay triangulation of the old points. These lie in symmetric patterns with four and more points on one circle, where round-off in their coordinates decides which triangles are made. | Ports the triangulation and the interpolation with the fused multiply-adds of the ccx 2.24 binary the references come from (arm64, gfortran), on which ties hang: where the triangulation scales its points back, in the plane through three old points, and where an integration point is put together from the corners of its triangle. Without them a point on the edge of the old points took the state of another old point, or lost it, and the shear stress of a point that sticks again after sliding differed from ccx by up to 9e-4 of the largest contact stress. What is left is 2e-6 of the largest contact stress in a few rows of a block that slid forth, back and forth again on a symmetric mesh; its cause is not proven. | Not resolved to the last digit: the coordinates of the integration points come out of the cut of the slave face with the master faces, which is not ported operation by operation, and agree with ccx's to round-off only. The suite decks with friction over several steps (fricloop, changefric, changesurfbeh, contact5, cubes) and the hand-written ones (tests/decks/contact_friction_\*, contact_change_\*) agree with ccx within the gate; the way back of the block is checked against the friction law only (tests/contact.rs). A ccx built by another compiler, or for a processor without fused multiply-adds, rounds differently from the binary the references come from. |
| The first iteration of a step that starts with contact points that slide | Takes the tangent of a contact point as that of a sticking or of a sliding point by comparing its shear force with the friction limit. A point that slid at the end of the last step starts the step with a shear force that equals the limit but for round-off, and the first iteration of a step is at the displacements the last step ended with, so round-off decides. In a node-to-surface block that was moved back in a new step after it slid, ccx 2.24 ended that step's first increment with contact stresses that are not symmetric on a symmetric model. | Compares the same two numbers, with its own round-off. The iterations then take another path to the same tolerance: in that block the contact stresses differed from ccx by 6e-5 of the largest one after the first increment, and by more once slave nodes that had lifted off came back. Taking every such point as sticking, or every one as sliding, changes the result by as much. | The decision is ccx's; its outcome is not reproducible. Where the motion turns round within a step the increments start from a prediction, the decision is clear and ccx-rs agrees with ccx within the gate (tests/decks/contact_n2s_friction_back, which slides forth, sticks again and slides back). A step that starts from a sticking state, or without friction, is not affected. |

The inventory comes from the manual (doc/CalculiX.tex) of the CalculiX development version (57a4e71), cross-checked against its keyword parser (src/calinput.f) and test decks. That version is newer than ccx 2.24, the baseline for ccx-rs's behaviour and accuracy. † marks items missing from the manual's lists: keywords found only in calinput.f or in the test decks, element types found only in the test decks, and Abaqus-style cards that ccx-rs skips. Decks using counts the CalculiX test decks that contain the keyword or element type; Blocked only by this counts those whose only Not supported keyword or element type it is. Both come from a static scan of keyword names and *ELEMENT TYPE= values, so parameter-level blockers (an unsupported parameter or option of a supported keyword) are not counted, and a deck counted as blocked only by an item may still need more work.

<!-- END GENERATED: migration status -->
