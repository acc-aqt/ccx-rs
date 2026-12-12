# ccx-rs

ccx-rs reimplements the CalculiX solver ccx: it reads the same input decks and writes the same
result files. Progress is measured by how many of CalculiX's own test decks it runs in agreement
with ccx 2.24, and checked against known analytical and NAFEMS answers.

## CalculiX input

**Deck**:
A CalculiX input file (`.inp`) together with the files it includes; one deck is one job.
_Avoid_: input file, model file

**Card**:
One keyword line with its parameters, followed by its data lines.
_Avoid_: block (for input), command

**Keyword**:
The name of a card, such as `*BOUNDARY` or `*STATIC`.
_Avoid_: command

**Data line**:
A non-keyword line belonging to the card above it.

**Step**:
The cards between `*STEP` and `*END STEP`: one analysis procedure with its loads, boundaries
and output requests.
_Avoid_: load case

**Increment**:
One part of a nonlinear step's time period that the solver brought to convergence. An attempt
that is abandoned and retried with a smaller part (a cutback) is not an increment.
_Avoid_: load step, substep

**Iteration**:
One correction of the solution within an increment.

**Attempt**:
One run of iterations for an increment at one size: it converges, and is then the increment, or
is abandoned. A reattempt is an attempt after an abandoned one of the same increment.
_Avoid_: try, retry, cutback (which is the abandoning)

**Step history**:
What carries over from one step to the next: loads and boundaries (kept, modified or replaced),
fixed displacements and output requests.

**Check mode**:
Running ccx-rs on a deck only to read it: it succeeds if every item the deck uses is supported,
and nothing is solved.

**Output block**:
One table of results in a `.dat` or `.frd` file, such as the displacements of a set in a step.
The unit the gate compares.
_Avoid_: section, table

**Status file**:
The `.sta` file of a job: one row per attempt of an increment, with its iterations. A cutback
shows as an attempt number above 1. It is a diagnostic: the gate does not compare it.

**Reference output**:
The `.dat` and `.frd` files ccx 2.24 writes for a deck, stored for comparison, together with its
status file.
_Avoid_: golden file, expected output

## Materials

**Mode node**:
One of the three nodes ccx adds to each C3D8I element for its incompatible modes. Its
displacement is an unknown of the system, but it is no part of the mesh and never in the output.
_Avoid_: internal node, hidden node

**Integration point**:
A point inside an element where the strain is evaluated and the material law is asked for the
stress; the element's forces and stiffness are sums over its integration points. ccx-rs numbers
them per element in ccx's order.
_Avoid_: Gauss point, material point

**Material law**:
The rule that gives the stress and its tangent at an integration point from the deformation
there, the state variables and the time. Linear elasticity (`*ELASTIC`) is one; every material
has exactly one.
_Avoid_: constitutive model, material model, material routine

**State variable**:
A number a material law keeps per integration point from one increment to the next, such as the
equivalent plastic strain. The values of the last converged increment are committed; an
iteration works on trial values, which a cutback discards.
_Avoid_: internal variable, history variable, SDV (which is the output label)

**User material**:
A material defined by `*USER MATERIAL`. Its material law is one of ccx's built-in laws,
selected by the start of the material's name (LIN_ISO_EL, ABAQUS, ...); ccx-rs loads no
user-written code.
_Avoid_: umat, user subroutine

## Structural elements

**Structural element**:
A shell, beam, membrane, truss or 2D (plane or axisymmetric) element of the deck. C3D8I is a
solid element, not a structural one.
_Avoid_: 1D/2D element

**Expansion**:
Replacing each structural element by a solid element before solving.
_Avoid_: thermal expansion (which is the `*EXPANSION` card)

**Expanded node**:
A node the expansion creates.

**Original node**:
A node of a structural element as the deck gives it.

**Composite shell**:
A shell of layers, each with its own thickness, material and orientation, from the bottom up
(`*SHELL SECTION, COMPOSITE`). Its expansion is one solid, whose layers are integrated
separately; the output shows a solid per layer.
_Avoid_: laminate, ply (for a layer)

**Knot**:
An original node where expansions with different directions, thicknesses or types meet. Its
expanded nodes move as one, by a translation and, where a shell or beam is involved, a rotation
and a stretch. The stretch is the same in all directions or, at some beams, differs in two.
Its rotation is on a node of its own, which rotations and moments at the original node act on.
_Avoid_: rigid body (which does not stretch)

## Contact

**Contact pair**:
A slave surface and a master surface that may not penetrate each other, joined by a
`*CONTACT PAIR` card under one surface interaction.
_Avoid_: contact definition, contact

**Slave surface**:
The surface of a contact pair whose contact points are checked against the other surface.
_Avoid_: dependent surface, secondary surface

**Master surface**:
The surface of a contact pair whose faces the contact points of the slave surface are checked
against.
_Avoid_: independent surface, main surface

**Formulation**:
How a contact pair is enforced: surface to surface or node to surface, both by a penalty. All
contact pairs of a deck have the same one.
_Avoid_: contact type, contact algorithm

**Contact point**:
A point of the slave surface that can come into contact: a slave integration point with
surface to surface, a slave node with node to surface.

**Contact element**:
A contact point together with the master face opposite to it, while the two are in contact;
it carries the contact force. Contact elements come and go from iteration to iteration.
_Avoid_: contact spring, gap element

**Surface interaction**:
The contact law of the contact pairs that name it: a pressure-overclosure
(`*SURFACE BEHAVIOR`) and, optionally, friction (`*FRICTION`).
_Avoid_: contact property, contact material

**Tied**:
A surface interaction that holds its contact points on the master surface in tension and
against sliding as well.
_Avoid_: glued, bonded, `*TIE` (another card)

**Softening**:
Dividing the contact stiffness by 100 in a reattempt until its iterations converge, after
which they go on at the full stiffness.
_Avoid_: scaling, relaxation

## Constraints

**MPC**:
A constraint that ties one DOF to DOFs of other nodes.
_Avoid_: equation (which is the `*EQUATION` card), constraint equation

**Nonlinear MPC**:
An MPC whose coefficients depend on the current geometry.

**Dependent DOF**:
The DOF an MPC removes from the unknowns.
_Avoid_: slave DOF, eliminated DOF

**Linearisation**:
A nonlinear MPC at the displacements of an iteration: its coefficients there and what it is
violated by.

**Geometric MPC**:
An `*MPC` of type BEAM, STRAIGHT or PLANE: it keeps nodes at their distance, on a line or in a
plane.

**Tie**:
A `*TIE` card: it fixes the nodes of a slave surface to a master surface by MPCs.
_Avoid_: tied contact, Tied (which is a surface interaction)

**Rigid body**:
A node set that moves as one, by a translation and a rotation.

**Reference node**:
The node whose displacements are the translation of a rigid body or a coupling.

**Rotation node**:
The node whose DOFs 1-3 hold the rotation of a rigid body or a coupling.

**Kinematic coupling**:
`*COUPLING` with `*KINEMATIC`: the surface follows the reference node rigidly in the chosen
DOFs.

**Distributing coupling**:
`*COUPLING` with `*DISTRIBUTING`: a load on the reference node is spread over the surface as
forces.
_Avoid_: `*DISTRIBUTING COUPLING` (another card)

**Mean-displacement coupling**:
The `*DISTRIBUTING COUPLING` card: it ties a weighted mean displacement of its nodes to the
reference node.
_Avoid_: distributing coupling

**Mean rotation**:
It ties the mean rotation of nodes about an axis to DOF 1 of the axis node: by an `*MPC`
MEANROT, or at a shell node by a rotation or moment on its DOFs 4-6.

**Axis node**:
The last node of a mean rotation, on the card or made by the expansion: its coordinates are the direction of the axis and its DOF 1
holds the angle.

**Distance limit**:
The `*MPC` DIST: it keeps two nodes from coming farther apart than a distance.

**Limit node**:
The last node of a distance limit: its first coordinate is the distance.

**Linked**:
A distance limit that holds its nodes at the distance. Below the distance it is free.
_Avoid_: active, closed, tied

## Coverage

**Suite deck**:
One of the 643 decks of CalculiX's own test suite.
_Avoid_: test deck, ccx test suite (when you mean in scope)

**Hand-written deck**:
A deck written for ccx-rs to exercise one feature, compared against its reference output.
_Avoid_: own deck, regression deck

**Benchmark deck**:
A deck generated for a series or a perf case.

**In scope**:
A suite deck that passes check mode and is compared against its reference output.
_Avoid_: supported deck, in the suite

**Unsupported deck**:
A suite deck that uses at least one item that is Not supported, or an unsupported option of a
supported item.

**Excluded deck**:
An in-scope deck that is ill-posed for a comparison with ccx and is therefore not compared.

**Not-stored deck**:
A suite deck that passes check mode but is neither stored in the repo nor compared, for a
recorded reason such as its size (tests/suite/not_stored.txt). It is not in scope and does not
count towards coverage.
_Avoid_: skipped deck, unsupported deck (it is supported)

**Expected failure**:
An in-scope deck known to fail the gate, listed until it is fixed.

**Coverage**:
The number of in-scope suite decks that pass the gate, out of 643: in-scope decks minus excluded
decks minus expected failures.
_Avoid_: decks covered, in-scope count, support rate

**Estimated coverage**:
A prediction of coverage counted from keyword and element names only: per epic, the decks only it
blocks; on the roadmap, the running total once an epic and those above it are done.
_Avoid_: decks covered, deck estimate

**Bring into scope**:
To make a suite deck in scope: support what it uses and store its reference output.
_Avoid_: add to the test suite

**Target deck**:
An unsupported suite deck the current epic will bring into scope; its reference output is stored
ahead of scope (tests/suite/targets.txt).

**Item**:
An analysis procedure, element type or keyword of CalculiX.
_Avoid_: feature (when you mean one inventory entry)

**Supported**:
The status of an item ccx-rs handles as ccx does.

**Partial**:
The status of a supported item of which only some parameters or options are handled; its note
says what is missing.

**Accepted (no effect)**:
The status of a keyword ccx-rs reads and ignores, because it changes nothing in what ccx-rs
computes.
_Avoid_: ignored, skipped

**Not supported**:
The status of an item ccx-rs rejects with a hard error naming the card and its line.

**Blocked only by**:
The suite decks whose single remaining unsupported item is the given one.

**Behaviour difference**:
A deliberate, documented divergence of ccx-rs from what ccx 2.24 does.
_Avoid_: deviation, known bug

## Verification

**Accuracy**:
How close ccx-rs comes to the exact or target value of a benchmark.
_Avoid_: agreement, correctness (when you mean matching ccx)

**Agreement**:
How close ccx-rs comes to ccx 2.24 on the same deck, judged by the gate.
_Avoid_: accuracy

**Gate**:
The tolerance for agreement: in every output block, the largest difference from the reference
output is at most 1e-6 of the reference's largest value plus 1e-12, with identical block
structure, as refined by the tolerance decisions. In a block of state variables (SDV) every
component is held to 1e-6 of its own largest reference value; in the CONTACT block of a `.frd`
file the relative displacements and the stresses are each held to 1e-6 of their own. A run that writes other increments
than the reference fails the gate: another count or numbering, or an increment time further from
the reference time than 1e-6 of it plus 1e-12.
_Avoid_: threshold, release gate

**Tolerance decision**:
A recorded, maintainer-approved refinement of the gate for outputs where the plain rule is
unattainable, such as the last printed digit of a `.frd` value.
_Avoid_: tolerance override, exception

**Gate ratio**:
The largest difference over all output blocks of a run divided by what the gate allows: at most 1
passes, 0 is identical.

**Benchmark**:
A problem with a known answer: an analytical solution (cantilever, bar under self-weight, Lamé
cylinder), a NAFEMS target value (LE1, LE10) or a reference value of a paper (the MacNeal-Harder
beams, Cook's membrane).
_Avoid_: benchmark (for timing runs)

**Series**:
One benchmark, element type and result quantity, solved on successively finer meshes. A benchmark
that is run on the coarse meshes of its paper only (one level for the MacNeal-Harder problems) has
reported series.

**Reported series**:
A series without accuracy criteria: its result is the ratio of the computed value to the reference
value, on every level. A poor ratio is a property of the element on that mesh, not a failure. The
gate applies as to any series.
_Avoid_: waived series, unjudged series

**Level**:
One mesh of a series, named by its refinement number.

**Observed rate**:
The convergence order of the error with mesh size, measured from the two finest levels above
the print-precision noise floor.

**Waiver**:
A documented element limitation that excuses a series from the accuracy criteria. A waiver never
excuses a gate failure.
_Avoid_: exception, skip

## Performance

**Perf case**:
A mesh size of the sweep or a real deck that is timed with both solvers.
_Avoid_: benchmark

**Speed ratio**:
The wall time of ccx-rs divided by that of ccx, for one perf case and thread count, measured in
the same session. Below 1 means ccx-rs is faster. It holds only for the direct solver ccx was
built with (SPOOLES for the calculix-bench ccx), so it is always shown with that solver named.
_Avoid_: speedup (which is per solver, over thread counts)

**Soft goal**:
A speed ratio of at most 1 at one thread for every perf case of at least 100k degrees of
freedom.

## Roadmap and releases

**Roadmap**:
The ordered list of epics that port the rest of ccx.

**Epic**:
A group of related items ported together, named by a letter (A, B, …).

**Parked epic**:
An epic on the roadmap that will not be worked on for now.

**Epic done**:
An epic all of whose tickets are merged, whatever its estimated coverage.

**Release**:
A tagged version of ccx-rs with a changelog entry and fresh measurements. A minor release ships
one epic; a patch release fixes features already released.

**Baseline**:
The 0.1.0 release, against which later releases are compared.

**Changelog entry**:
The record of one release: its coverage, speed ratios and what was added, changed and fixed.

**Release blocker**:
A result that stops a release: a series that fails accuracy without a waiver, or any gate
failure.
_Avoid_: release gate
