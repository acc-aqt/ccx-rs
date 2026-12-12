# ccx-rs v1 benchmark report: Agreement between ccx-rs and ccx 2.24

Part of the [benchmark report](REPORT.md).

## Agreement between ccx-rs and ccx 2.24

Gate (spec): per output block and step, max|a-b| <= 1e-6 max|b| + 1e-12, with identical block structure. Gate ratio = worst max|a-b| / allowed difference over all blocks of a run: <= 1 passes, 0 = identical. These decisions refine the spec gate (maintainer-approved):

- **.frd last printed digit**: The .frd prints values as %12.5E, i.e. 6 significant digits, so two results that agree to 1e-9 can still print one unit apart in the last digit, and a pure 1e-6 relative gate is unattainable there. The .frd gate therefore adds one unit in the last printed digit of the larger value to the allowed difference. The .dat (7 digits, %13.6E) uses the plain gate.
- **TOTALS against the set's RF scale**: A \*NODE PRINT TOTALS=YES row sums the reaction forces of a set. Over a set that mixes free and supported nodes the total cancels to round-off, and 1e-6 of a round-off-sized reference is unattainable. The total-force block is gated with 1e-6 max(max\|total_ref\|, max\|RF_ref\| of the same set's forces block in the step) + 1e-12. TOTALS=ONLY has no forces block and keeps the plain gate.
- **load1: an ill-conditioned contact with a shell**: load1 ties a 1e-10 thick shell to a solid by contact with a stiffness of 1e10, so its system is ill-conditioned. ccx-rs takes ccx 2.24's iterations and matches its reaction forces to 1e-5 of 25 and its strains to 3e-14, but its shell stresses of about 100 differ by up to 1.48e-3, 14.8 times the plain gate. ccx is no steadier there: its own szz values over the shell scatter from -100.0011 to -99.99925, and with OMP_NUM_THREADS=4 it ends elsewhere (34 iterations, a reaction force of 21.9 instead of 25). The maintainer decided on 2026-12-11 to gate the deck with 2e-5 instead of 1e-6 relative (tests/suite/tolerances.txt, read by tests/ccx_test_suite.rs and bench/report.py).
- **beampis: iterative solver**: beampis solves with SOLVER=ITERATIVE SCALING, which ccx 2.24 runs iteratively and ccx-rs directly. ccx stops within 2.3e-7 (displacements) and 1.3e-6 (stresses) relative of the direct solution, so the deck is gated with 1e-5 instead of 1e-6 relative (tests/suite/tolerances.txt, read by tests/ccx_test_suite.rs and bench/report.py).
- **Stress error estimate of round-off size**: The stress error estimate of the ERROR block (in percent) is a heuristic factor times the relative spread of a principal stress over the integration points of an element. Under uniform stress that spread is what the equilibrium and material iterations left of it (beamcr3: 4.6e-11 % in ccx 2.24, 4.3e-11 % in ccx-rs), which no two solvers share, and 1e-6 of it is unattainable. The ERROR block is therefore gated with 1e-6 max\|ref\| + 1e-12 + 1e-9 (tests/common/frd.rs, bench/outputs.py).
- **nafems_r0031_1: stress error estimate where the stress is low**: The stress error estimate is relative to the stress of its own element, and its block is gated against the largest estimate of the block. Where the stress is 1e-5 of the largest stress of the model, a stress difference of 1e-10 of that maximum, far inside the STRESS gate, is 1e-5 of the estimate. On the finest meshes of nafems_r0031_1 (C3D8 level 8, C3D20R and C3D10 level 4) ccx-rs and ccx 2.24 differ by that much, which puts the ERROR block at 1.58, 1.07 and 4.09 times the plain gate while DISP and STRESS pass. One unit in the last place of the element stiffness matrices, repeated in every element of the structured mesh, moves the block by up to 2.6 times the plain gate, and the ccx 2.24 of the benchmark environment is compiled with fused multiply-add, which ccx-rs does not use. The linear solve is not the cause: solved to round-off, 1.58 and 4.31 remain. The ERROR block of this benchmark is therefore gated with 1e-5 instead of 1e-6 relative, the other blocks with the plain gate (ERROR_BLOCK_REL in bench/accuracy.py); the measured need is 5.5e-6, up to 8.2e-6 under last-bit variations. Measurements: [#164](https://github.com/acc-aqt/ccx-rs/issues/164).
- **Increment times after a CETOL cutback**: The size of a \*VISCO increment cut back by CETOL follows from the creep strains of the abandoned attempt, so it equals ccx's only as closely as the solution does; the times of all later increments inherit that. In the hand-written decks the times agree to 2e-9 relative (tests/decks/visco_creep_cetol), which the .frd shows in the last of its ten digits. The time of every written increment, of every deck and not only after a cutback, is therefore gated like a value: it passes if it differs from the reference time by at most 1e-6 of that time plus 1e-12, in the .frd as in the .dat block headers, instead of being compared as text; the step and increment numbers must be equal (tests/common/frd.rs, tests/common/dat.rs). The comparison of the benchmark report (bench/outputs.py) reads no times: it requires the same sequence of blocks.
- **State variables component by component**: The components of an SDV block (.frd SDV, .dat internal state variables) are the state variables of a material law, quantities of different size: a hardening stress next to a slip. Against the largest value of the block the small ones would be compared with a tolerance far above 1e-6 of themselves. Every component is therefore gated with 1e-6 of its own largest reference value in the block plus 1e-12, which is stricter than the plain gate (tests/common/frd.rs, tests/common/dat.rs, bench/outputs.py).
- **CONTACT block: relative displacements and stresses apart**: The CONTACT block of a .frd file holds the relative displacements (COPEN, CSLIP1, CSLIP2) next to the contact stresses (CPRESS, CSHEAR1, CSHEAR2): in the suite deck cubes a clearance of 1e-5 next to a pressure of 100. Against the largest value of the block the clearances and slips would not be compared at all. Each of the two triples is therefore gated with 1e-6 of its own largest reference value in the block, plus the absolute floor and, in the .frd, one unit in the last printed digit. This is the scale the .dat file gives them, where \*CONTACT PRINT writes the relative displacements and the stresses as two blocks. It tightens the gate; no deck is compared more loosely for it.

How specific outputs are compared:

- **beampic: excluded, iterative solver**: beampic solves with SOLVER=ITERATIVE CHOLESKY, which ccx 2.24 runs iteratively and ccx-rs directly. ccx stops 1.7e-3 (displacements) and 1.8e-3 (stresses) relative away from the direct solution, measured against ccx 2.24 with SPOOLES on the same deck, far beyond the gate. The deck is excluded (tests/suite/excluded.txt): tests run it but do not compare it.
- **hueeber2 and hueeber3: not stored**: Each hueeber deck is 2.1 MB of input and writes a 1.8 MB .frd. hueeber1 and hueeber4 are stored and compared; they cover both parameter sets (14 and 5 iterations in ccx 2.24) and both orders of slave and master surface. hueeber2 and hueeber3 are not-stored decks (tests/suite/not_stored.txt): once ccx-rs supports them, scripts/classify_test_suite.py records them as not-stored with this reason and stores neither the decks nor their reference output. They are not in scope and do not count towards coverage.
- **friction2 and friction3: unsupported**: friction1, friction2 and friction3 are the same two cubes with a node-to-surface pair and friction. friction1 is in scope and compared. friction2 and friction3 define a node set with \*NSET, ..., FREQUENCY=100, a parameter of the card that ccx-rs rejects (ccx 2.24 warns that it does not recognize it); both stay unsupported decks, so \*CHANGE FRICTION, which friction2 has, is not compared with ccx for node-to-surface contact.
- **CONTACT block: a nodal value at a bound of its face**: For surface-to-surface contact ccx fits the contact values of a slave face and cuts each corner value to the range of the values of the face's contact elements, with strict comparisons: a fitted value that equals a bound exactly is left zero (extrapolatecontact.f). Where the contact pressure is uniform over a face, the fitted value differs from the bound by round-off alone, so whether a corner gets the pressure or zero hangs on the last bit of a 4 x 4 solve. ccx-rs solves in the order of operations of LAPACK's reference dgesv and agrees with ccx 2.24 on every compared deck that writes the block (the hand-written contact decks, among them patch tests with a uniform pressure). A deck on which the two solvers end on different sides of a bound would differ there by the whole value and would need its own decision; none is known.
- **Hertz contact: radius and peak pressure from the nodal stress**: The hertz benchmark presses a sphere on a flat of the same material (two meshes that do not match, surface-to-surface penalty contact, slope 1e9) and compares the contact radius and the peak pressure with Hertz's closed form. Both are read from the nodal normal stress of the .frd on the surface of the sphere: p^2 falls linearly in r^2 from p0^2 at the centre to zero at the contact radius, so both follow from the least-squares line through p^2 over r^2 of the nodes with p above half the largest value. A node spacing cannot resolve the edge of the contact area, and no contact output is used. The quadratic elements are within 3 % on the finest mesh (C3D20 within 1 %); the linear ones carry waivers where the nodal stress on the contact surface is too rough. ccx-rs and ccx 2.24 take the same iterations on every deck. On C3D6 at n = 16 the step ends with tension in the contact area and both append the zero-size increment. The limit is 5 % and the rates are only reported: the half-space of the closed form is cut off at 10 contact radii and the penalty leaves a penetration of 0.07 % of the approach.
- **Coupled cantilever: the end shear through a reference node**: The coupled_cantilever benchmark is the cantilever benchmark with its end shear P as one force on a reference node, the node of a DCOUP3D element: a \*DISTRIBUTING COUPLING lists the nodes of the end face with the consistent nodal loads of the parabolic shear, divided by P, as weights (negative on the corner nodes of the quadratic faces). Its MPCs pass the force on to the nodes in proportion to the weights, so the model has the nodal loads and the solution of the cantilever benchmark. The tip deflection is the displacement of the reference node, the weighted mean of the end face, read from the .dat file; with nu = 0 the exact deflection is the same at every node of the end face, so that mean is the Timoshenko value. ccx-rs and ccx 2.24 agree within the gate on every deck of the eight element types. The root stress equals that of the cantilever benchmark, the deflection differs from its mean over the tip line by less than 2e-5 of the exact value, and the benchmark carries the waivers of the cantilever (linear tetrahedra and wedges, the nodal stress of C3D8R).
- **Tied cylinders: a tie between meshes that do not match**: The tied_cylinders benchmark joins the two cylinders of the concentric_cylinders benchmarks by a \*TIE instead of contact: the outer cylinder (5n elements around the quarter) has the slave surface, the inner one (4n) the master surface, and the pair is one Lamé cylinder. Compared are the hoop stress at the bore, the radial stress at the interface (nodal stress of the inner cylinder) and the radial displacement of the outer surface. The flat faces of the linear elements lie up to b (pi/16n)^2 / 2 inside the circle the slave nodes are on, more than ccx's default tolerance at the coarse levels, so the decks give POSITION TOLERANCE= as a twentieth of the radial element size. ccx-rs and ccx 2.24 agree within the gate on every deck of the eight element types. The MPCs hold the slave nodes on the master faces, but a master node between two slave nodes can leave the slave face, so the meshes do not conform at the interface and the rates are only reported; the limit is 1 % on the finest mesh. The displacement is within 0.01 % and the bore stress within 0.7 % for every element type. The radial stress at the interface is within 0.8 % for the quadratic elements, without settling on C3D20 (+0.9, -0.4, -0.8 % at n = 4, 8, 16); the linear elements carry waivers there (a first-order nodal value: rate 1.0, 1.2 to 2.1 % at n = 64).
- **Coupled end face: a moment on DOF 6 of the reference node of a kinematic coupling**: The coupling_end_moment benchmark bends the beam of the cantilever benchmark, with nu = 0.3, by a moment on DOF 6 of the reference node of a \*COUPLING with \*KINEMATIC that ties DOF 1 of its end face only: the face stays plane and is free to change its shape, which a rigid body does not allow. The root is held along the beam, and the two ends of its neutral axis across it, so both ends fit pure bending with its anticlastic curvature. Compared are the rotation of the end face (from the displacement of its top fibre), the deflection of the end of the neutral axis and the stress of the top fibre at the root. The rotation of the reference node about the beam axis moves no node of the face; ccx 2.24 keeps it as an unknown without stiffness and stops with a singular matrix on the finest C3D20 mesh unless it is fixed, so the decks fix it. ccx-rs and ccx 2.24 agree within the gate on every deck of the eight element types. The displacement is quadratic, so the quadratic elements reproduce it to print precision on every mesh; C3D8 and C3D8R converge at rate 2 to 0.21 and 0.24 % at n = 16. The linear tetrahedra and wedges lock in bending (1.6 and 1.5 % at n = 16, rate 1.9), the nodal stress of C3D8R lies half an element inside the beam, and the nodal stress of C3D8 at the root has no rate (0.8 % at n = 16): these carry waivers.
- **Loaded end face: a moment on DOF 6 of the reference node of a distributing coupling**: The distributing_end_moment benchmark is the coupling_end_moment benchmark with a \*COUPLING with \*DISTRIBUTING on the end face: nothing is constrained, and the moment on the reference node becomes forces along the beam on the nodes of the face, in proportion to their distance from the neutral axis times their share of the area of the face. These forces have the moment and no resultant force, but they are not the consistent nodal loads of the bending stress and the face is not kept plane, so the stress near the end is not that of pure bending; the difference dies out within about the depth of the beam (Saint-Venant). Compared are therefore the rotation of the cross section x = 3 (from the displacement of its top fibre), two depths away from the end, the deflection of the neutral axis there and the stress of the top fibre at the root. ccx-rs and ccx 2.24 agree within the gate on every deck of the eight element types. The quadratic elements are within 0.5 % with one element through the depth and at print precision on the finest mesh; C3D8 and C3D8R converge at rate 2 to 0.21 and 0.24 % at n = 16. The linear tetrahedra and wedges lock in bending (1.6 and 1.5 % at n = 16, rate 1.9), the nodal stress of C3D8R lies half an element inside the beam, and the nodal stress of C3D8 at the root has no rate (0.8 % at n = 16): these carry waivers, as in coupling_end_moment. Read at the end face itself, the rotation converges at rate 2 only, also for the quadratic elements: that is the load of the coupling, in ccx 2.24 as in ccx-rs.
- **Rigid end face: a moment on the rotation node of a rigid body**: The rigid_end_moment benchmark clamps the beam of the cantilever benchmark at its root and makes the nodes of its end face a \*RIGID BODY; a moment on the rotation node bends it. With nu = 0 a cross section keeps its shape in pure bending, so the rigid face fits the exact state. Compared are the rotation on the rotation node, the deflection of the reference node (both nodes belong to no element and are read from the .dat) and the stress of the top fibre at the root. ccx-rs and ccx 2.24 agree within the gate on every deck of the eight element types. The displacement is quadratic, so the quadratic elements reproduce it to print precision on every mesh; C3D8 and C3D8R converge at rate 2 to 0.2 and 0.25 % at n = 16. The linear tetrahedra and wedges lock in bending (1.35 % at n = 16, rate 1.94) and the nodal stress of C3D8R lies half an element inside the beam: these carry waivers.
- **Mean rotation of a cross section: \*MPC MEANROT as a measurement**: The mean_rotation_bending benchmark takes the beam of rigid_end_moment, bent by the moment on its rigid end face, and holds the mean rotation of the cross section x = 2 on the axis node of a \*MPC MEANROT (the nodes on the neutral axis left out, where the rotation about the axis through the centre is not defined). The axis node is free and not loaded, so the MPC only measures: in pure bending every node of a section turns by M x / (E I). The quadratic elements reproduce it to print precision; C3D8 and C3D8R converge with rate 2; the linear tetrahedra and wedges lock as in the cantilever and carry the same waiver. ccx-rs and ccx 2.24 agree on every deck.
- **Rolled-up cantilever: a rigid end face turned by a quarter turn under NLGEOM**: The rigid_end_roll benchmark clamps the slender beam of the elastica benchmark (L/H = 20, nu = 0) at its root, makes the nodes of its end face a \*RIGID BODY and turns the rotation node by pi/2 in ten increments under NLGEOM, with the reference node free. The reference is the inextensible elastica in pure bending, an arc of radius L / theta: compared are the two displacements of the reference node and the reaction moment E I theta / L on the rotation node, all read from the .dat. The face stays rigid at that rotation only because its MPCs are linearised anew in every iteration. The solid beam differs from the elastica by 0.3 % in the moment and 0.1 % in the displacements, so the criterion is the finest mesh within 1 % and the rate is only reported; linear elements lock at this slenderness and do not run. ccx-rs and ccx 2.24 take the same increments and iterations on the decks compared.
- **Mean rotation of the middle section of the rolled-up cantilever: \*MPC MEANROT under NLGEOM**: The mean_rotation_roll benchmark takes the beam of rigid_end_roll, rolled into a quarter circle by its rigid end face, and holds the mean rotation of the cross section at half length on the axis node of a \*MPC MEANROT (the nodes on the neutral axis left out). The axis node is free and not loaded, so the MPC only measures. On the arc of the elastica that section has turned by pi/4, a finite angle: the nonlinear MPC counts each node with the angle between where it was and where it is, where the MPC of a step that does not iterate would read sin(pi/4). The quadratic elements give pi/4 to six digits on every mesh tried, since the section turns as a whole whatever the curvature of the beam; the criterion is the finest mesh within 1 % as for rigid_end_roll, and linear elements do not run. ccx-rs and ccx 2.24 take the same increments and iterations on the decks compared.
- **Concentric cylinders: contact pressure, its resultant and the penalty**: The concentric_cylinders benchmarks press an inner cylinder (1 <= r <= 1.5) into an outer one (1.5 <= r <= 2) by a pressure on the bore: frictionless surface-to-surface penalty contact on a curved interface, 4n elements around the quarter on the inner side against 5n on the outer side, once with the inner and once with the outer cylinder as the slave. The pair is one Lamé cylinder, so the contact pressure is -sr(1.5), and the hoop stress at the bore and the radial displacement of the outer surface are those of the whole cylinder. Penalty: the surfaces overlap by the contact pressure over the slope K of the pressure-overclosure, which lowers the contact pressure, and with it the displacement of the outer surface, by 1 / (1 + K C); C = (1 - nu^2) b / E ((b^2 + a^2)/(b^2 - a^2) + (c^2 + b^2)/(c^2 - b^2)) = 4.01e-5 is the radial compliance of the two surfaces at the interface r = b. Measured on C3D20 at n = 8: -2.5e-5 at K = 1e9 (the slope of the benchmark), -0.249 % at 1e7, -2.43 % at 1e6, as the formula says. The quadratic elements reach that error at the coarsest level in the displacement and in the resultant, so the rates are only reported; the limit is 1 % on the finest mesh. The contact pressure is compared twice. As the mean of the contact stress (CSTR) over the slave integration points it is within 0.03 % for the quadratic elements at n = 16. The linear elements carry waivers there: their faces are flat, a polygon of 4n sides lies in one of 5n, the two touch near the corners only, and the contact stress has rows for the points in contact alone, which carry a multiple of the mean pressure (about 3.3 times at n = 64). As the resultant, read from the reaction forces that hold the outer cylinder on its symmetry planes, it is within 0.01 % for every element type. The statistics of the contact force (CF) are not asked for: under this load the moment about their centre of gravity is round-off in both solvers and cannot pass the gate. ccx-rs and ccx 2.24 take the same iterations on every deck.
- **NAFEMS R0031/1: beam-theory targets, a 3D model, the shear point moved**: The nafems_r0031_1 benchmark bends a laminated strip of seven 0 and 90 degree plies in three points, with one orthotropic material (\*ELASTIC, TYPE=ENGINEERING CONSTANTS) in two \*ORIENTATIONs, meshed with solids: n elements through each 0.1 mm ply. The published targets (sxx = 683.9 MPa and uz = -1.06 mm at E under the load, szx = -4.1 MPa on the interface of plies 1 and 2) reproduce from compound-beam theory (683.89 MPa, -4.103 MPa, 1.063 mm with a shear term), so they are values of a 1D laminate and not of the 3D problem that is solved; that origin is inferred from the check and not quoted from a source. The problem data and the targets are from the Abaqus 2016 Benchmarks Guide (section 4.9.1) and the SOLVIA Verification Manual (example A89); the NAFEMS report R0031 was not available. The limit is therefore 5 % on the finest mesh and the rates are only reported: the quadratic elements settle 2.4 to 2.7 % above the target in sxx and within 0.2 % in uz. The shear stress is read at mid shear span, (17.5, 5, 0.1), instead of at the published point D = (25, 5, 0.1): D lies under the load line, where szx is zero by symmetry in 3D and the nodal value is an artefact of the mesh, while beam theory gives the same -4.1 anywhere between support and load. The .frd value of a node on the interface is the mean over both plies, which is right for szx because it is continuous there. The linear tetrahedra and wedges carry waivers for the shear stress.
- **Cantilever bent into a circle: the rotation is prescribed, the moment measured**: The cantilever_circle benchmark bends a slender cantilever (L/H = 100, nu = 0) under NLGEOM into a quarter, a half and a full circle and compares the bending moment with E I kappa of the Bernoulli-Euler beam, and the deflection of mid span with that of the circular arc. The moment is not applied. A \*CLOAD couple does not stay a pure moment under rotation, and with the moment as a follower pressure that varies over the end face (one value per element face) ccx 2.24 stops with too many cutbacks at about 75 degrees, as ccx-rs does at the same attempt. Instead every node of the end face is moved to its place on the plane section at the end of the arc, in 24 steps of 15 degrees because a prescribed displacement ramps along a straight line, and the moment is the sum of y RF_x over the clamped root. The convergence criteria of ccx leave that moment scattered by up to 1.5 %: the axial stiffness of the beam is (L/H)^2 times its bending stiffness. Each measured state is therefore followed by a step that holds the end face, in which the iterations go on; after it the values are the same to three digits whatever the number of steps. What remains is the distance of the solid from beam theory at a strain of 3.1 % on the full circle: the moment is 0.20 % low there on C3D20R at every level, and a quarter of that at half the depth. The limit is 1 % on the finest mesh and the rates are only reported. Linear elements lock at this slenderness and do not run; C3D10 starts at n = 2 because its iterations fail at n = 1. ccx-rs and ccx 2.24 take the same attempts and iterations on every deck (88 attempts for 27 steps on the coarsest C3D20R mesh). The rigid-body rotation of a block of each element type (tests/analytical_benchmarks.rs) is not a benchmark of this report: its exact stresses are zero, so it has no relative error.
- **Contact output in the comparison**: The readers of the reference output accept what ccx 2.24 writes for contact. In the .dat file: the relative contact displacements, contact stresses and contact spring energies of \*CONTACT PRINT (written for all contact elements, with a slave node or a slave element and face per row), the total contact spring energy (its header names no set), the total internal energy of \*EL PRINT (its row has no id), and the statistics that CF writes per contact pair, each of whose four parts is compared as a block of one row. In the .frd file: the CONTACT block. The reference output of the 19 contact decks that spec #134 brings into scope is stored ahead of scope (tests/suite/targets.txt).
- **Contact output: what ccx 2.24 writes, kept as it is**: ccx-rs writes the contact output with ccx's particulars, which the gate requires. In the .dat file CDIS, CSTR and CELS print one row per contact element of the increment, named by the element and the face of its slave face (so the rows of a slave face share their ids) or, with node-to-surface contact, by its slave node; the tangential values are those of surfaces with \*FRICTION and zero otherwise. Only CELS has a total: with TOTALS=ONLY, CDIS and CSTR print nothing. The energy printed for the n-th contact element is that of the n-th slave integration point of the increment (printout.f reads by element number what resultsmech.f stores by integration point number): it is the element's own only while every integration point before it has a contact element, as in the suite deck contactenergy; otherwise it is the energy that point has, or had when it last had a contact element in the increment (an attempt that was cut back included), or zero, and the total sums those values. With node-to-surface contact it is that of the n-th slave node of the pairs, which ccx never resets: the energy the node had when it last had a contact element, in whatever iteration, increment or step. CF prints, after everything else of the increment, the total force on the slave surface and its moment about the origin, the centre of gravity and the mean normal of the contact area, the moment about that centre, and the area with the normal and the shear force. In the .frd file the CONTACT block of surface-to-surface contact has a value for every node (extrapolatecontact.f): per slave face the values of its contact elements are fitted by a function that is linear (triangle) or bilinear (quadrilateral) in the face, read off at the corners and cut to the range of the element values; a midside node gets the mean of its two corners, and a node the mean over the slave elements with a contact element that contain it. A slave face with one contact element gives zero and one with two the values of the first, and a slave element counts with zero at its nodes off the slave face. With node-to-surface contact the block has one record per contact element instead, under the number of its slave node and in ccx's order (the last contact element first); a node without a contact element is not listed.
- **Bar pulled through a rigid link: \*MPC BEAM and PLANE**: The linked_bar benchmark pulls a bar of square section (L = 4, section 1 x 1, E = 210000, nu = 0.3) by the force 24000 on an anchor node outside the mesh, which a \*MPC BEAM links to the centre of the end face, 2 along and 0.5 across from it; a \*MPC PLANE keeps the end face plane, so the force is spread evenly. The anchor is moved across by another 0.5 in four increments while the link keeps its length, and the \*STEP card has no NLGEOM: the cards switch it on. The bar is in uniaxial stress with the stretch l of the St. Venant-Kirchhoff law under a dead load, E (l^2 - 1) / 2 l = F / A (l = 1.099): compared are the displacement of the bar end, (l - 1) L, that of the anchor, which adds the change of the link's reach along the bar, and the Cauchy stress F / (A (1 - nu (l^2 - 1))) on the contracted section, all read from the .dat. The homogeneous stretch is in every element type, so every mesh gives the closed form to the convergence of the iterations and the criterion is 1e-4 without a rate. The centre of the face is one of the three nodes of the plane: as a node kept in the plane it would be the dependent DOF of one MPC and a term of the other, which ccx 2.24 solves and ccx-rs rejects. ccx-rs and ccx 2.24 take the same increments and iterations on the decks compared.
- **Bar whose middle half is kept from stretching: \*MPC DIST**: The limited_bar benchmark pulls a bar of square section (L = 4, section 1 x 1, E = 210000, nu = 0) by the traction 30000 on its end face in ten fixed increments. Every node of the section x = 3 has a \*MPC DIST to the node opposite in the section x = 1, with the distance 2.1 on a node of its own: the middle half may stretch by 0.1, less than half of what the pull would stretch it by. The \*STEP card has no NLGEOM: the cards switch it on. The MPCs are free until the middle half has reached its distance, each is linked at the start of the increment after, and from then on they take what of the pull the middle half does not. Without lateral contraction each part is in uniaxial stress: the middle half with the stretch 1.05 and the Cauchy stress E (l^2 - 1) l / 2 of the St. Venant-Kirchhoff law, the two quarters outside with the stretch of that law under the traction. Compared are the displacement of the end face, the stretch of the quarters plus 0.1, and the mean stress of the middle half, both read from the .dat. The stretch is homogeneous in each part in every element type, so every mesh gives the closed form to the convergence of the iterations and the criterion is 1e-4 without a rate. Only the element types with linear shape functions have a series: the force of an MPC is the internal force at its node, the share of the node in the stress of the section, and on a quadratic face the corner nodes of hexahedra and wedges have a share of the other sign and those of tetrahedra none, so that ccx frees their MPCs again in the increment after it linked them; ccx 2.24 and ccx-rs then both miss the closed form by about 1 % on C3D20, C3D20R and C3D15, with the same increments and iterations. For the same reason no load acts on a node with an MPC, and one MPC on one node of a face kept plane is not possible: the plane would have the dependent DOF of the DIST as a term, which ccx-rs rejects. ccx-rs and ccx 2.24 take the same increments and iterations on all eight cases, and each MPC switches once.
- **\*MPC DIST: what was compared with ccx 2.24**: The suite deck dist passes the gate with the attempts and iterations of ccx (tests/ccx_test_suite.rs): two steps of ten fixed increments that pull a beam and let it go, with the MPC linked at the start of increment 7 of step 1 and freed at the start of increment 6 of step 2; the increments take 2 iterations while the MPC is free and 3 while it is linked or has just been freed. Four hand-written decks reach the rest (tests/ccx_reference.rs, the .sta in tests/status_file.rs), all on one C3D20 cube with the MPC across it from a free corner to a fixed one, with the displacements of every node, the node with the distance included, the reaction forces of the three nodes of the MPC and the stresses printed. mpc_dist_links pulls the top with increments that grow and has a second step with the MPC linked. mpc_dist_frees starts with the nodes farther apart than the distance, so the MPC is linked in the first increment and pulls the corner in; three steps of fixed increments free it, link it and free it again. mpc_dist_linked_step_start ends a step with the MPC violated by more at its last linearisation than at the converged displacements: ccx takes the difference at the start of the next step as a prescribed displacement that changes (nonlingeo.c, xbounact against xbounini) and makes the first iteration of the step a linear one, 10 iterations where 3 would do; ccx-rs now takes what a nonlinear MPC was violated by at the last linearisation of the step before as the start of that comparison, for every kind of nonlinear MPC. mpc_dist_cut_back links the MPC in an increment that diverges and is cut back: the reattempt keeps the MPC linked and, unlike the first attempt, continues the increment before, and the DOF of the node with the distance that only a free MPC uses goes on at its last rate from then on, as in ccx (prediction.c continues every DOF, part of the equations or not), which ccx-rs reproduces in the printed displacements. Further decks were run on both solvers and not stored (other pairs of nodes, pairs with both nodes free, steps with cutbacks, runs that ccx ends with an error): same .sta and the same .dat to the gate on all of them, among them one with 5 switches and 9 cutbacks before both stop at the same attempt. Different: a bar pulled by forces on the nine nodes of its end face, each with a DIST, whose MPCs are linked and freed 72 times in 10 increments. Both solvers agree to 7 digits of the residual of every iteration through 6 increments; from increment 7 on the difference grows, to 1e-2 in increment 9, and ccx 2.24 diverges in increment 10 where ccx-rs converges. This is round-off, not a difference of the method: the deck is symmetric about the planes y = 0 and z = 0, no MPC is linked or freed differently (all nine at the start of every increment from the third on, in both), and the displacements of the two solvers differ by the part of those of ccx 2.24 that is not symmetric, which only round-off can start and which the iterations of both solvers amplify: 8e-15 after the first increment and 1.2e-3 after the ninth in ccx 2.24, 2e-15 and 2e-8 in ccx-rs, with the symmetric parts equal to the printed digits. With a force of 1e-3 across the bar on one node of the end face, which breaks the symmetry by more than round-off does, both solvers stop in increment 7 after 6 iterations with the same residuals to 7 digits, and with 1e-6 both stop in increment 8 after 9. Not compared, and errors in ccx-rs: a DIST whose dependent direction changes in a step, a node c without the \*BOUNDARY, and DIST together with contact. Not compared and not an error: a \*BOUNDARY on DOF 1 of c with another value than zero.
- **\*MPC BEAM, STRAIGHT and PLANE: what was compared with ccx 2.24**: The suite decks beamstraight, beamplane and beammpc pass the gate with the attempts and iterations of ccx (tests/ccx_test_suite.rs): 5 iterations each for beamstraight and beammpc, whose \*STEP has no NLGEOM, and for beamplane a first attempt that diverges after 4 iterations and four increments of a quarter with 5 each; beamplane also prints ENER at every increment. Their nodes lie on the line and in the plane in the input and no MPC changes its dependent DOF, so four hand-written decks reach the rest (tests/ccx_reference.rs, the .sta in tests/status_file.rs). mpc_straight_off_line starts with a node off its line: ccx ramps the violation of the first linearisation of a step over the step (nonlinmpc.f, xboun and reltime), four increments here, and the second step starts from what the first left. mpc_beam_swings drags a corner node by a moved node without elements over two steps. mpc_plane_turns turns the plane of three moved nodes until it holds the dependent direction of its two MPCs, which then take another one in an iteration of the last increment of step 1; ccx makes its equations anew and puts the displacements on them (remastruct.c), and step 2 goes on from the changed MPCs. mpc_straight_turns_fails turns a line by a right angle: ccx stops in changedepterm.f because the other MPC of the node has the new dependent DOF, ccx-rs at the same linearisation with its own message. A BEAM whose nodes come to be farthest apart in another direction was run on ccx 2.24 in a draft deck: it changes the dependent DOF, cuts back in every attempt after that and ends with 'too many cutbacks', which ccx-rs does not reproduce; it stops with an error at the change. Not compared: a STRAIGHT change in the one case where changedepterm.f lets it pass (ccx then writes the coefficients to the wrong terms), and these MPCs together with contact.
- **Nonlinear MPCs: which rule which deck forces**: The rigid body MPCs of \*RIGID BODY and \*COUPLING with \*KINEMATIC in a nonlinear step follow ccx's order of work (nonlingeo.c, nonlinmpc.f, resultsini.c), and every part of it is held by a deck that takes the attempts and iterations of ccx 2.24. The suite decks beamrb and beamrb2 turn and move a rigid end face through its two nodes (4 and 2 iterations); hinge swings a beam by 1.57 rad about the reference node of a coupling: its first attempt diverges after 9 iterations and four increments of a quarter follow with 11 iterations each (tests/ccx_test_suite.rs). Three hand-written decks reach what these leave out (tests/ccx_reference.rs). rigid_body_nlgeom and kinematic_coupling_nlgeom load the rotation by a moment, so that the rotation is an unknown: ccx solves an iteration from internal forces that are still reduced with the MPC coefficients of the iteration before, and with the coefficients of the iteration itself ccx-rs took another number of iterations. rigid_body_nlgeom_after_linear puts an NLGEOM step after a step that does not iterate: the step starts with the constraints violated by what the linear MPCs left out, which ccx counts as a prescribed displacement that changes, so its first iteration is the linear one. ccx puts the displacements on the constraints before an iteration only when a dependent DOF has changed, which a rigid body MPC never does; ccx-rs has that path, and no deck reaches it yet.
- **Contact iterations: which rule which deck forces**: ccx's rules for the iterations of surface-to-surface contact that no suite deck exercises are each compared with ccx 2.24 on a hand-written deck that reaches them, with the same attempts and iterations (tests/ccx_reference.rs). An increment that reaches 60 iterations is reattempted at the same size with the contact stiffness divided by 100 until its iterations converge, and only a second reattempt is smaller (contact_reattempt, contact_reattempt_nlgeom). An increment diverges only with a residual force beyond 1e9 (contact_divergence, contact_divergence_fails) or with contact elements that come and go with the same residuals (contact_repetitive_pattern, whose second attempt diverges at a residual force of 7e5). A step that ends with more than 5 % of the largest contact pressure in tension gets a zero-size increment (contact_tension_at_step_end, contact_zero_size_increment_fails), but not when a pair is tied. With friction a reattempt keeps the contact element of every point that had one at the end of the last increment, whatever its clearance, and divides the stick slope by 100 with the contact stiffness (contact_friction_reattempt: without either, the attempts of its second step differ from ccx's); the stick slope of a tied pair is divided too (contact_tied_reattempt_fails). One rule is ported but not verified against ccx: with friction, an increment in which no point of a pair penetrates starts with the contact elements the pair had at the end of the last increment (gencontelem_f2f.f). No deck was found that reaches it and passes the gate: contact_friction_reattempt gives the same result without it, and only unit tests check it (src/contact/surface_to_surface.rs). The hand-written decks of node-to-surface contact (contact_n2s_\*) take ccx's attempts and iterations too; contact_n2s_slow_convergence forces the rule that an increment of more than il iterations makes the next one db times its size.
- **contact_repetitive_pattern: compared on arm64 only**: The rule that lets an increment diverge when contact elements come and go with the same residuals fires only in an attempt that never settles. The iteration at which that attempt is abandoned therefore depends on round-off: on arm64, where the ccx 2.24 reference was made, ccx-rs abandons it after the 57 iterations of ccx, on x86-64 after 55. The converged increments agree on both. The test of contact_repetitive_pattern (tests/ccx_reference.rs) is therefore compiled on aarch64 only; the gate and the status file comparison are unchanged there. The rule keeps its unit tests (src/nonlinear/control.rs) on every platform.
- **contact_n2s_cutbacks_fails: compared on arm64 only**: When an increment is abandoned for good, ccx writes its last iterate and the residual forces of that iterate to the .frd, whatever the deck asks for, and ccx-rs does the same. In contact_n2s_cutbacks_fails every attempt of the last increment diverges, so those residual forces depend on round-off: on arm64, where the ccx 2.24 reference was made, they pass the gate, on x86-64 one value of the FORC block differs by 2e-5 of itself. The test of the deck (tests/ccx_reference.rs) is therefore compiled on aarch64 only; the gate is unchanged there. The other decks that end in a failure write the same blocks and pass on both platforms.
- **metalforming: in scope without being a target deck**: The 19 contact decks of spec #134 were target decks. metalforming (a sheet between a punch and a die: node-to-surface contact with friction, \*PLASTIC and \*AMPLITUDE) was not among them: it came into scope as a side effect when friction of node-to-surface contact was supported, as the 20th contact deck of the suite. It passes the gate with the attempts and iterations of ccx 2.24 and counts towards coverage like any in-scope deck.
- **Nonlinear steps: same increments, same gate**: A nonlinear step is compared increment by increment. ccx-rs must write the same increments as ccx 2.24 (same count and numbering, times within the gate), and every output block of every increment must pass the plain 1e-6 gate; there is no looser rule tied to ccx's convergence tolerance and no comparison of end-of-step results only. That requires both solvers to take the same number of iterations in every increment, which holds for every in-scope NLGEOM suite deck: their largest gate ratio is 0.0028 (beamp2rotate, measured 2026-12-07). A deck that writes other increments is first treated as a ccx-rs bug and listed as an expected failure; it becomes an excluded deck only once the investigation shows both runs are correct. A deck that keeps the increments but cannot meet 1e-6 gets its own tolerance decision. To tell the causes apart, every reference output includes ccx 2.24's status file (.sta), and a deck with a nonlinear step that fails the gate reports the attempts and iterations of both solvers side by side, with the first row that differs marked (tests/common/sta.rs, bench/outputs.py); if all rows match, the difference is round-off and not iterations. The status file itself is not gated.
- **truss2: not stored, its path is decided by round-off**: truss2 is a straight hanging chain of T3D3 trusses under gravity in NLGEOM steps. It starts as a mechanism: its stiffness is singular to round-off, so the first solve is noise and the path of the first increment depends on the last bits of the linear solver. ccx-rs takes the increments of ccx 2.24 on macOS (aarch64) but does not converge in step 1 with the AVX2 paths of the solver on x86_64 Linux, from bitwise identical matrices. ccx 2.24 is no more reproducible: over 40 changes of the gravity by 1e-14 it misses its own increment pattern 5 times (ccx-rs 9 times). No behaviour of ccx was found that ccx-rs lacks here. The maintainer decided on 2026-12-12 not to store the deck (tests/suite/not_stored.txt), although ccx-rs supports everything it uses.
- **ERROR block in the .frd**: ccx 2.24 writes the stress error estimate as an ERROR block whenever \*EL FILE requests S, with 0 for element types without a heuristic (C3D8R, C3D4, C3D6); ccx-rs implements the same estimator, block and block numbering. Under exactly uniform hydrostatic stress the block is cube-root round-off noise in both solvers, so such decks request E instead of S for the comparison.

| benchmark | decks | max gate ratio | max error difference ccx-rs vs ccx | all within gate | run time ccx-rs (s) | run time ccx 2.24 (s) |
|---|---|---|---|---|---|---|
| cantilever | 31 | 0.294 | 0 | yes | 17 | 38.8 |
| cantilever_beam | 16 | 0.0536 | 0 | yes | 0.153 | 0.266 |
| cantilever_circle | 11 | 0.682 | 8.9e-08 | yes | 169 | 449 |
| cantilever_sections | 31 | 0.294 | 0 | yes | 16.9 | 39.8 |
| concentric_cylinders | 32 | 0.917 | 8e-07 | yes | 63 | 82.4 |
| concentric_cylinders_outer_slave | 32 | 0.935 | 5.2e-07 | yes | 60.5 | 80.6 |
| cooks_membrane | 45 | 0.366 | 0 | yes | 5.46 | 5.17 |
| cooks_membrane_plane_stress | 30 | 0.207 | 0 | yes | 4.18 | 2.25 |
| coupled_cantilever | 31 | 0.851 | 4.1e-07 | yes | 18.1 | 40.2 |
| coupling_end_moment | 31 | 0.0139 | 0 | yes | 16 | 36.6 |
| creep_cylinder | 32 | 0.00865 | 8.5e-10 | yes | 79.2 | 152 |
| creep_relaxation | 15 | 8.91e-05 | 0 | yes | 11.1 | 42 |
| cyclic_bar_combined | 15 | 0.0217 | 0 | yes | 0.332 | 1.52 |
| cyclic_bar_kinematic | 15 | 0.0149 | 0 | yes | 0.354 | 1.5 |
| distributing_end_moment | 31 | 0.644 | 0 | yes | 15.7 | 36.9 |
| elastica_cantilever | 11 | 3.59e-07 | 0 | yes | 9.76 | 26 |
| gravity_bar | 31 | 0.339 | 0 | yes | 12 | 28.7 |
| hertz | 24 | 0.119 | 0 | yes | 71 | 183 |
| hyperelastic_neo_hooke | 15 | 0.000731 | 0 | yes | 0.291 | 0.684 |
| hyperelastic_ogden | 15 | 0.00125 | 0 | yes | 0.507 | 0.879 |
| hyperfoam | 15 | 0.000918 | 0 | yes | 0.334 | 0.767 |
| inflated_cylinder | 28 | 8.73e-09 | 0 | yes | 1.57 | 2.94 |
| kirsch | 44 | 0.0323 | 0 | yes | 15.6 | 19.3 |
| lame | 44 | 0.000594 | 0 | yes | 12.3 | 21.7 |
| lame_axisymmetric | 36 | 6.01e-05 | 0 | yes | 0.501 | 0.897 |
| lame_sphere | 32 | 0.564 | 0 | yes | 136 | 143 |
| limited_bar | 8 | 0.885 | 2.8e-07 | yes | 0.364 | 1 |
| linked_bar | 16 | 5.32e-08 | 0 | yes | 1.54 | 3.56 |
| mean_rotation_bending | 31 | 0.587 | 0 | yes | 15.9 | 38.4 |
| mean_rotation_roll | 11 | 3.2e-06 | 0 | yes | 95.6 | 299 |
| mh_curved_beam | 9 | 0.577 | 1.3e-07 | yes | 0.0905 | 0.488 |
| mh_cylinder_nu49 | 9 | 7.47e-07 | 0 | yes | 0.124 | 0.202 |
| mh_cylinder_nu499 | 9 | 9.16e-06 | 0 | yes | 0.116 | 0.186 |
| mh_cylinder_nu4999 | 9 | 0.00568 | 0 | yes | 0.129 | 0.19 |
| mh_straight_beam_parallelogram | 8 | 0.0674 | 0 | yes | 0.0857 | 0.369 |
| mh_straight_beam_rectangular | 8 | 0.582 | 0 | yes | 0.0882 | 0.422 |
| mh_straight_beam_trapezoidal | 8 | 0.179 | 0 | yes | 0.0893 | 0.411 |
| mh_twisted_beam | 9 | 0.599 | 0 | yes | 0.138 | 0.346 |
| mohr_coulomb_compression | 15 | 4.99e-06 | 0 | yes | 0.242 | 1.04 |
| nafems_le1 | 36 | 0.127 | 0 | yes | 0.957 | 1.7 |
| nafems_le10 | 31 | 0.831 | 0 | yes | 39.7 | 61.6 |
| nafems_le1_plane_stress | 27 | 0.764 | 0 | yes | 0.511 | 0.981 |
| nafems_r0031_1 | 24 | 0.907 | 0 | yes | 822 | 137 |
| pinched_cylinder | 24 | 0.629 | 0 | yes | 15.7 | 34.4 |
| plastic_sphere | 24 | 0.467 | 0 | yes | 35 | 61.2 |
| rigid_end_moment | 31 | 0.587 | 0 | yes | 15.4 | 36.2 |
| rigid_end_roll | 11 | 5.84e-06 | 0 | yes | 75.9 | 174 |
| rotating_bar | 31 | 0.00125 | 0 | yes | 12.2 | 28.9 |
| rotating_disk | 44 | 3.57e-05 | 0 | yes | 12.9 | 19.9 |
| scordelis_lo_roof | 30 | 0.871 | 3.3e-07 | yes | 17.7 | 26.9 |
| tied_cylinders | 32 | 0.56 | 2.2e-09 | yes | 14.2 | 23.4 |
| torsion | 44 | 2.66e-05 | 1.6e-16 | yes | 5.53 | 9.43 |

Run time: wall time of all decks of the benchmark, one thread per run, measured while the other decks of the harness ran in parallel (a rough figure; the timing sweep is in [Performance](REPORT-performance.md)).

Largest benchmark gate ratio: 0.935 (concentric_cylinders_outer_slave C3D8 level 16, 14,892 DOF).

![ccx-rs vs ccx gate ratio per mesh level](plots/accuracy_delta.png)

CalculiX test suite: 187 of 187 stored in-scope decks within the gate against ccx 2.24 references; max gate ratio 0.74 (load1).

<details><summary>Per-deck gate ratios</summary>

| deck | status | gate ratio | ccx-rs seconds |
|---|---|---|---|
| achtel2 | pass | 0 | 0.090 |
| achtel29 | pass | 0 | 0.012 |
| achtel9 | pass | 0 | 0.009 |
| achtelc | pass | 0 | 0.010 |
| achtelcas | pass | 0 | 0.012 |
| achteld | pass | 0 | 0.031 |
| achtelg | pass | 0 | 0.024 |
| achtelp | pass | 0 | 0.009 |
| anipla | pass | 1.03e-08 | 0.033 |
| anipla2 | pass | 0.00049 | 0.010 |
| anipla3 | pass | 0.326 | 0.008 |
| anipla4 | pass | 0.00109 | 0.007 |
| anipla_nl_st | pass | 4.2e-06 | 0.009 |
| aniso | pass | 0 | 0.011 |
| ax6 | pass | 0.00325 | 0.010 |
| axial | pass | 2.36e-07 | 0.006 |
| axiplane | pass | 0.206 | 0.007 |
| b31 | pass | 1.35e-06 | 0.011 |
| b31nodthi | pass | 0 | 0.015 |
| beam10p | pass | 1.03e-06 | 0.009 |
| beam20p | pass | 2.44e-05 | 0.017 |
| beam8p | pass | 0.000254 | 0.021 |
| beam8p_mpc | pass | 1.27e-06 | 0.015 |
| beamabq | pass | 3.4e-08 | 0.015 |
| beamabqnl | pass | 0.00219 | 0.023 |
| beamcom | pass | 2.37e-05 | 0.010 |
| beamcontact | pass | 0 | 0.061 |
| beamcr | pass | 1.37e-06 | 0.053 |
| beamcr3 | pass | 0.00335 | 0.029 |
| beamd | pass | 2.06e-06 | 0.012 |
| beamd2 | pass | 9.41e-07 | 0.012 |
| beamd3 | pass | 2.06e-06 | 0.012 |
| beamdelay | pass | 5.21e-09 | 0.019 |
| beamequset | pass | 7.09e-07 | 0.011 |
| beamhf | pass | 5e-07 | 0.023 |
| beamidset | pass | 0.000114 | 0.012 |
| beamlin | pass | 1.85e-06 | 0.006 |
| beammix | pass | 5.84e-06 | 0.008 |
| beammpc | pass | 5.31e-09 | 0.024 |
| beammr | pass | 1.25e-07 | 0.041 |
| beammrlin | pass | 4.05e-06 | 0.014 |
| beammrlinx_diff | pass | 1.16e-08 | 0.010 |
| beamnh | pass | 4.99e-05 | 0.024 |
| beamnld | pass | 3.71e-08 | 0.016 |
| beamnlmpc | pass | 1.47e-08 | 0.015 |
| beamnlp | pass | 4.32e-09 | 0.018 |
| beamnoan | pass | 0 | 0.006 |
| beamog | pass | 1.09e-06 | 0.023 |
| beamp | pass | 2.08e-06 | 0.013 |
| beamp1rotate | pass | 1.5e-07 | 0.018 |
| beamp2 | pass | 2.28e-06 | 0.055 |
| beamp2rotate | pass | 0.00281 | 0.480 |
| beamp2stage | pass | 0.000114 | 0.014 |
| beamp_ciarlet | pass | 1.14e-07 | 0.019 |
| beampd | pass | 1e-07 | 0.052 |
| beampdepmpc | pass | 2.47e-06 | 0.018 |
| beamperror | pass | 0 | 0.017 |
| beampfix | pass | 0.00057 | 0.017 |
| beampik | pass | 6.59e-07 | 0.037 |
| beampis | pass | 0.133 | 0.013 |
| beampiso | pass | 1.02e-05 | 0.036 |
| beampkin | pass | 0.000101 | 0.040 |
| beampl | pass | 1.65e-08 | 0.044 |
| beamplane | pass | 0.000252 | 0.119 |
| beampo1 | pass | 0.000294 | 0.014 |
| beampo2 | pass | 2.96e-06 | 0.033 |
| beampo3 | pass | 2.96e-06 | 0.016 |
| beampo4 | pass | 2.83e-06 | 0.019 |
| beampo5 | pass | 1.39e-05 | 0.023 |
| beampo6 | pass | 1.94e-06 | 0.019 |
| beamprb | pass | 1.43e-07 | 0.013 |
| beamprot | pass | 3.19e-07 | 0.016 |
| beampset | pass | 0.000114 | 0.013 |
| beamptied1 | pass | 0.000294 | 0.022 |
| beamptied1noadjust | pass | 0 | 0.019 |
| beamptied2 | pass | 0.000294 | 0.018 |
| beamptrans | pass | 0 | 0.069 |
| beamrb | pass | 1.62e-06 | 0.029 |
| beamrb2 | pass | 8.56e-09 | 0.023 |
| beamstraight | pass | 0 | 0.031 |
| beamtor | pass | 0.0549 | 0.010 |
| beamu | pass | 3.4e-08 | 0.019 |
| beamwrite | pass | 9.41e-06 | 0.026 |
| beamwrite2 | pass | 9.41e-06 | 0.026 |
| boxprofile2 | pass | 1.26e-05 | 0.009 |
| c3d15 | pass | 3.87e-08 | 0.010 |
| c3d6 | pass | 9.52e-09 | 0.007 |
| changefric | pass | 5e-05 | 0.082 |
| changesurfbeh | pass | 3.71e-09 | 0.009 |
| concretebeam | pass | 6.58e-07 | 0.051 |
| contact1 | pass | 1.07e-10 | 0.007 |
| contact3 | pass | 5.03e-08 | 0.007 |
| contact4 | pass | 2.1e-07 | 0.012 |
| contact5 | pass | 9.59e-09 | 0.010 |
| contact6 | pass | 3.29e-10 | 0.007 |
| contactenergy | pass | 4.97e-06 | 0.007 |
| coupling1 | pass | 0.0336 | 0.012 |
| coupling10 | pass | 1.27e-06 | 0.012 |
| coupling11 | pass | 2.04e-07 | 0.011 |
| coupling12 | pass | 7.7e-06 | 0.009 |
| coupling1_set | pass | 0.0336 | 0.011 |
| coupling2 | pass | 9e-06 | 0.011 |
| coupling3 | pass | 5.97e-07 | 0.011 |
| coupling6 | pass | 2.63e-07 | 0.011 |
| coupling7 | pass | 1.26e-09 | 0.011 |
| coupling8 | pass | 0.108 | 0.011 |
| coupling9 | pass | 1.21e-06 | 0.012 |
| cubef2f1 | pass | 0 | 1.854 |
| cubef2f2 | pass | 0.00295 | 1.614 |
| cubef2f3 | pass | 8.01e-10 | 0.258 |
| cubes | pass | 2.25e-06 | 0.011 |
| cubespring | pass | 0 | 0.013 |
| cyl | pass | 4.36e-05 | 0.042 |
| disconnect | pass | 1.31e-07 | 0.008 |
| disk2 | pass | 5.22e-08 | 0.011 |
| dist | pass | 0.000407 | 0.195 |
| distcoup | pass | 2.17e-06 | 0.012 |
| distcoup2 | pass | 2.42e-06 | 0.012 |
| dloadlinI | pass | 7.17e-05 | 0.023 |
| fricloop | pass | 1.9e-05 | 0.030 |
| friction1 | pass | 2.04e-06 | 0.025 |
| hinge | pass | 1.47e-11 | 0.164 |
| hueeber1 | pass | 4.19e-08 | 4.452 |
| hueeber4 | pass | 0 | 2.144 |
| largerot1 | pass | 2.73e-05 | 0.021 |
| largerot2 | pass | 0.00255 | 0.052 |
| largerot3 | pass | 0.00052 | 0.024 |
| largerot4 | pass | 0.00191 | 0.072 |
| largerot5 | pass | 0.00134 | 0.132 |
| leifer2 | pass | 0.000999 | 0.599 |
| load1 | pass | 0.74 | 0.025 |
| membrane1 | pass | 0.000152 | 0.010 |
| membrane2 | pass | 0.00201 | 0.017 |
| membrane3 | pass | 0.0168 | 0.028 |
| metalforming | pass | 0.432 | 0.224 |
| mohr1 | pass | 8.36e-09 | 0.010 |
| mohr2 | pass | 1.83e-10 | 0.010 |
| mpcforce | pass | 3.27e-08 | 0.019 |
| oneel | pass | 1.66e-09 | 0.014 |
| oneeltruss | pass | 7.12e-08 | 0.012 |
| patch_c3d8i | pass | 0 | 0.021 |
| planestrain | pass | 4.76e-07 | 0.021 |
| planestrain2 | pass | 4.99e-06 | 0.014 |
| planestress | pass | 1.12e-06 | 0.028 |
| planestress2 | pass | 0 | 0.019 |
| planestress3 | pass | 0 | 0.026 |
| planestress4 | pass | 8.77e-08 | 0.014 |
| pret2 | pass | 6.38e-09 | 0.023 |
| pret3 | pass | 1.33e-07 | 0.029 |
| pret3_set | pass | 1.33e-07 | 0.015 |
| pret5 | pass | 5.65e-10 | 0.014 |
| pret6 | pass | 1.47e-08 | 0.012 |
| pret7 | pass | 9.53e-08 | 0.015 |
| punch1 | pass | 0 | 0.075 |
| punch2 | pass | 0 | 0.068 |
| rot1 | pass | 0.000261 | 0.027 |
| rot2 | pass | 0.02 | 0.013 |
| rot3 | pass | 0.000597 | 0.035 |
| rot4 | pass | 0.331 | 0.016 |
| sc123 | pass | 6.95e-05 | 0.105 |
| sc123creep | pass | 2.46e-05 | 0.103 |
| section | pass | 1.4e-05 | 0.044 |
| section4 | pass | 0.00541 | 0.063 |
| segment1 | pass | 2.6e-08 | 0.030 |
| segment2 | pass | 1.01e-09 | 0.032 |
| segmentf | pass | 2.8e-09 | 0.025 |
| segmentm | pass | 4.17e-09 | 0.013 |
| segmentunsmooth | pass | 2.55e-06 | 0.191 |
| shell2 | pass | 0.000594 | 0.015 |
| shell3 | pass | 0.000417 | 0.016 |
| shell5 | pass | 0.000543 | 0.014 |
| shell6 | pass | 0.0155 | 0.011 |
| shell6rot2 | pass | 0.0264 | 0.026 |
| shell7 | pass | 0.139 | 0.029 |
| shell7rot | pass | 0.186 | 0.017 |
| shell7rot2 | pass | 1.71e-23 | 0.012 |
| shellbeam | pass | 0.0593 | 0.021 |
| shellnor | pass | 7.08e-09 | 0.014 |
| simplebeam | pass | 0.357 | 0.012 |
| simplebeampipe1 | pass | 0.000354 | 0.022 |
| simplebeampipe2 | pass | 0.0027 | 0.017 |
| simplebeampipe4 | pass | 0.000294 | 0.016 |
| simplebeampipe5 | pass | 0.000216 | 0.018 |
| solidshell1 | pass | 2.88e-08 | 0.018 |
| solidshell2 | pass | 0.000109 | 0.041 |
| swing | pass | 0.000103 | 0.039 |
| truss | pass | 2.25e-07 | 0.009 |

</details>
