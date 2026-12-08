"""Analytical benchmarks: each turns (element type, refinement level) into a deck and reads the
compared quantities back from the solver output.

A benchmark only provides geometry/loads (`deck`), the extracted quantities (`extract`) and
their exact values (`exact`); refinement, running both solvers, error/rate evaluation and CSV
output live in accuracy.py. To add one (#17 Lamé, #18 NAFEMS): subclass `Benchmark`, set
`name`, `quantities` (name -> 'displacement' | 'stress', which selects the expected rate) and
register it in `BENCHMARKS`.

Both benchmarks here prescribe the exact elasticity solution on the supported face instead of
clamping it, so the FE problem converges to the closed-form solution itself and the error has
no boundary-layer component that the formula does not describe.
"""

import math
from dataclasses import dataclass

import mesh as meshing
import outputs
from loads import line_weights, traction_forces

LINEAR_LEVELS = [2, 4, 8, 16]
QUADRATIC_LEVELS = [1, 2, 4, 8]
# One C3D20R through the thickness has a zero-energy (hourglass) mode under 2x2x2 integration.
C3D20R_LEVELS = [2, 4, 8]


@dataclass
class Case:
    benchmark: str
    kind: str
    level: int
    h: float  # characteristic element size
    dof: int
    deck: str
    probes: dict  # what extract() needs (node ids)

    @property
    def name(self):
        return f"{self.benchmark}_{self.kind.lower()}_n{self.level}"


class Benchmark:
    name = ""
    quantities = {}
    finest_limit = 0.01  # max |relative error| on the finest mesh
    rate_criterion = True  # accuracy.py requires the expected asymptotic rate

    def levels(self, kind):
        if kind == "C3D20R":
            return C3D20R_LEVELS
        return QUADRATIC_LEVELS if kind in meshing.QUADRATIC else LINEAR_LEVELS

    def case(self, kind, level):
        raise NotImplementedError

    def extract(self, case, dat, frd):
        raise NotImplementedError

    def exact(self):
        raise NotImplementedError


def _material(E, nu, density=None):
    lines = ["*MATERIAL,NAME=MAT", "*ELASTIC", f"{E:.12g},{nu:.12g}"]
    if density is not None:
        lines += ["*DENSITY", f"{density:.12g}"]
    return lines + ["*SOLID SECTION,ELSET=EALL,MATERIAL=MAT"]


def _nset(name, ids):
    return [f"*NSET,NSET={name}"] + meshing.id_lines(sorted(ids))


def _close(a, b):
    return abs(a - b) < 1e-9


class Cantilever(Benchmark):
    """Timoshenko cantilever under a parabolic end shear (resultant P along +y).

    Beam x in [0, L], y in [-H/2, H/2], z in [0, B], nu = 0. With nu = 0 the 3D Saint-Venant
    flexure solution is the plane-stress Timoshenko-Goodier one, independent of z:
      sxx = -P (L - x) y / I,  txy = P (c^2 - y^2) / (2 I),  c = H/2, I = B H^3 / 12,
      u = -P (L x - x^2/2) y / (E I) + P (c^2 y - y^3/3) / (2 I G) - y P / (kappa G A),
      v = P (L x^2/2 - x^3/6) / (E I) + x P / (kappa G A),  w = 0,  kappa = 5/6.
    The root face (x = 0) gets the exact u, v, w; the end face the consistent nodal loads of
    the parabolic shear. The root rotation is fixed in the Timoshenko sense (zero mean
    rotation of the cross section), so the tip deflection is exactly the Timoshenko formula
      v(L) = P L^3 / (3 E I) + P L / (kappa G A).
    Root stress: sxx extracted at the top fibre of the root (x = 0, y = +c) from the .frd
    nodal stress (ccx extrapolates integration-point stress to the nodes and averages),
    exact -P L c / I. This is the value an analyst reads; it converges one order slower than
    the displacement.
    """

    name = "cantilever"
    quantities = {"tip_deflection": "displacement", "root_stress": "stress"}
    L, H, B = 5.0, 1.0, 1.0
    E, P = 210000.0, 100.0
    KAPPA = 5.0 / 6.0

    @property
    def inertia(self):
        return self.B * self.H**3 / 12

    @property
    def G(self):
        return self.E / 2

    def root_ux(self, y):
        c, P, inertia, G = self.H / 2, self.P, self.inertia, self.G
        return P * (c * c * y - y**3 / 3) / (2 * inertia * G) - y * P / (
            self.KAPPA * G * self.H * self.B
        )

    def exact(self):
        tip = self.P * self.L**3 / (3 * self.E * self.inertia) + self.P * self.L / (
            self.KAPPA * self.G * self.H * self.B
        )
        return {
            "tip_deflection": tip,
            "root_stress": -self.P * self.L * (self.H / 2) / self.inertia,
        }

    def case(self, kind, level):
        L, H, B = self.L, self.H, self.B
        m = meshing.block(kind, (5 * level, level, level), (L, H, B), origin=(0.0, -H / 2, 0.0))
        root = m.nodes_where(lambda x, y, z: _close(x, 0))
        tip_line = m.nodes_where(lambda x, y, z: _close(x, L) and _close(y, 0))
        top_root = m.nodes_where(lambda x, y, z: _close(x, 0) and _close(y, H / 2))
        c = H / 2
        loads = traction_forces(
            m,
            m.faces_where(lambda x, y, z: _close(x, L)),
            lambda x, y, z: (0.0, self.P * (c * c - y * y) / (2 * self.inertia), 0.0),
        )
        lines = [
            f"** Timoshenko cantilever, {kind}, level {level}: exact root displacement, "
            f"parabolic end shear P={self.P:g}"
        ]
        lines += m.inp_lines()
        lines += _nset("ROOT", root) + _nset("TIPLINE", tip_line)
        lines += self.model_extras(m)
        loads = {n: f[1] for n, f in sorted(loads.items()) if f[1] != 0.0}
        lines += self.end_shear_model(m, loads)
        lines += _material(self.E, 0.0)
        lines += ["*STEP", "*STATIC", "*BOUNDARY"]
        for n in sorted(root):
            lines.append(f"{n},1,1,{self.root_ux(m.nodes[n][1]):.12g}")
            lines += [f"{n},2,2,0.", f"{n},3,3,0."]
        lines.append("*CLOAD")
        lines += self.end_shear_loads(m, loads)
        lines += [
            "*NODE PRINT,NSET=TIPLINE",
            "U",
            "*NODE PRINT,NSET=ROOT,TOTALS=ONLY",
            "RF",
            "*NODE FILE",
            "U",
            "*EL FILE",
            "S",
        ]
        lines += self.step_extras() + ["*END STEP", ""]
        return Case(
            self.name, kind, level, H / level, m.dof, "\n".join(lines), {"top_root": top_root}
        )

    def model_extras(self, m):
        return []

    def end_shear_model(self, m, loads):
        """The model cards that carry the end shear, given as its consistent nodal `loads`
        (node -> force along y)."""
        return []

    def end_shear_loads(self, m, loads):
        """The *CLOAD lines of the end shear."""
        return [f"{n},2,{f:.12g}" for n, f in loads.items()]

    def step_extras(self):
        return []

    def extract(self, case, dat, frd):
        tip = outputs.dat_block(dat, "displacements (vx,vy,vz) for set TIPLINE")
        return {
            "tip_deflection": sum(r[1] for r in tip.rows) / len(tip.rows),
            "root_stress": self.root_stress(case, frd),
        }

    def root_stress(self, case, frd):
        stress = outputs.frd_field(frd, "STRESS")
        top = case.probes["top_root"]
        return sum(stress[n][0] for n in top) / len(top)


class CantileverSections(Cantilever):
    """The Timoshenko cantilever with a *SECTION PRINT on the cross section x = X_CUT (the
    faces of the elements on the root side, outward normal +x). Beam theory: the part beyond
    the cut carries the end shear, so the section shear force is P and the bending moment
    P (L - X_CUT). ccx integrates the traction of the extrapolated, averaged nodal stresses
    over the faces (printoutface.f), so both converge with the nodal stress. X_CUT = 2 is a
    node plane of every level (5n cells over L = 5).
    """

    name = "cantilever_sections"
    quantities = {"cut_shear_force": "stress", "cut_bending_moment": "stress"}
    X_CUT = 2.0

    def exact(self):
        return {"cut_shear_force": self.P, "cut_bending_moment": self.P * (self.L - self.X_CUT)}

    def model_extras(self, m):
        def root_side(face):
            element = m.elements[face.element - 1]
            return sum(m.nodes[n][0] for n in element) / len(element) < self.X_CUT

        faces = [f for f in m.faces_where(lambda x, y, z: _close(x, self.X_CUT)) if root_side(f)]
        return ["*SURFACE,NAME=CUT"] + [f"{f.element},S{f.number}" for f in faces]

    def step_extras(self):
        return ["*SECTION PRINT,SURFACE=CUT,NAME=SP1", "SOF,SOM"]

    def extract(self, case, dat, frd):
        title = (
            "statistics for surface set CUT: area, normal force (+ = tension), shear force "
            "(size), torque and bending moment (size)"
        )
        _, _, shear, _, bending = outputs.dat_block(dat, title).rows[0]
        return {"cut_shear_force": shear, "cut_bending_moment": bending}


class CoupledCantilever(Cantilever):
    """The Timoshenko cantilever loaded through a reference node (*DISTRIBUTING COUPLING).

    Same beam, mesh and supports as `Cantilever`. The end shear P is one force on a reference
    node beside the beam, the node of a DCOUP3D element. The coupling lists the nodes of the
    end face with the consistent nodal loads of the parabolic shear, divided by P, as their
    weights w_i (they sum to 1; the corner nodes of the quadratic faces have negative ones).
    Its three MPCs, sum w_i u_i = u_ref per direction, pass the force on to the nodes as
    P w_i, which are the nodal loads of `Cantilever`: the two models have the same solution.

    The tip deflection is the displacement of the reference node, read from the .dat file: the
    weighted mean of the end face. With nu = 0 the exact v does not depend on y, so its mean
    with any weights that sum to 1 is the Timoshenko deflection v(L). The root stress is that
    of `Cantilever`.
    """

    name = "coupled_cantilever"

    def end_shear_model(self, m, loads):
        reference = max(m.nodes) + 1
        lines = [
            "*NODE,NSET=REF",
            f"{reference},{self.L + self.H:.12g},0,{self.B / 2:.12g}",
            "*ELEMENT,TYPE=DCOUP3D,ELSET=EREF",
            f"{len(m.elements) + 1},{reference}",
            "*DISTRIBUTING COUPLING,ELSET=EREF",
        ]
        return lines + [f"{n},{f / self.P:.12g}" for n, f in loads.items()]

    def end_shear_loads(self, m, loads):
        return [f"{max(m.nodes) + 1},2,{self.P:.12g}"]

    def step_extras(self):
        return ["*NODE PRINT,NSET=REF", "U"]

    def extract(self, case, dat, frd):
        (reference,) = outputs.dat_block(dat, "displacements (vx,vy,vz) for set REF").rows
        return {
            "tip_deflection": reference[1],
            "root_stress": self.root_stress(case, frd),
        }


class RigidEndMoment(Benchmark):
    """Cantilever bent by a moment on the rotation node of its rigid end face.

    The beam of the cantilever benchmark, x in [0, L], y in [-H/2, H/2], z in [0, B], nu = 0,
    clamped at x = 0. The nodes of the end face x = L are a *RIGID BODY whose reference node
    lies at the centre of the face; the moment M about z acts on the rotation node. With
    nu = 0 a cross section stays plane and keeps its shape in pure bending, so the rigid face
    and the clamped root both fit the exact state
      sxx = -M y / I,  u = -M x y / (E I),  v = M x^2 / (2 E I),  w = 0,  I = B H^3 / 12.
    Quantities: the rotation about z on the rotation node, M L / (E I); the deflection of the
    reference node, M L^2 / (2 E I); the mean .frd nodal sxx on the top fibre of the root,
    -M H / (2 I). The two nodes belong to no element and are read from the .dat. The
    displacement is quadratic, so the quadratic elements reproduce it to print precision on
    every mesh.
    """

    name = "rigid_end_moment"
    quantities = {
        "end_rotation": "displacement",
        "end_deflection": "displacement",
        "fibre_stress": "stress",
    }
    L, H, B = 5.0, 1.0, 1.0
    E, M = 210000.0, 100.0

    def exact(self):
        curvature = self.M / (self.E * self.B * self.H**3 / 12)
        return {
            "end_rotation": curvature * self.L,
            "end_deflection": curvature * self.L**2 / 2,
            "fibre_stress": -self.E * curvature * self.H / 2,
        }

    def case(self, kind, level):
        L, H, B = self.L, self.H, self.B
        m = meshing.block(kind, (5 * level, level, level), (L, H, B), origin=(0.0, -H / 2, 0.0))
        root = m.nodes_where(lambda x, y, z: _close(x, 0))
        end = m.nodes_where(lambda x, y, z: _close(x, L))
        top_root = m.nodes_where(lambda x, y, z: _close(x, 0) and _close(y, H / 2))
        reference = max(m.nodes) + 1
        rotation = reference + 1
        lines = [
            f"** Cantilever with a rigid end face, {kind}, level {level}: moment M={self.M:g} "
            "about z on the rotation node"
        ]
        lines += m.inp_lines()
        lines += ["*NODE,NSET=HANDLES"]
        lines += [f"{node},{L:.12g},0,{B / 2:.12g}" for node in (reference, rotation)]
        lines += _nset("ROOT", root) + _nset("END", end)
        lines += _material(self.E, 0.0)
        lines += [
            "*BOUNDARY",
            "ROOT,1,3",
            f"*RIGID BODY,NSET=END,REF NODE={reference},ROT NODE={rotation}",
        ]
        lines += self.section_cards(m, rotation + 1)
        lines += [
            "*STEP",
            "*STATIC",
            "*CLOAD",
            f"{rotation},3,{self.M:.12g}",
            "*NODE PRINT,NSET=HANDLES",
            "U",
        ]
        lines += self.step_extras()
        lines += [
            "*NODE FILE",
            "U",
            "*EL FILE",
            "S",
            "*END STEP",
            "",
        ]
        return Case(
            self.name, kind, level, H / level, m.dof, "\n".join(lines), {"top_root": top_root}
        )

    def section_cards(self, m, free_node):
        """Cards before the step for a model that adds to this one; `free_node` is the first
        unused node number."""
        return []

    def step_extras(self):
        return []

    def extract(self, case, dat, frd):
        (reference, rotation) = outputs.dat_block(
            dat, "displacements (vx,vy,vz) for set HANDLES"
        ).rows
        stress = outputs.frd_field(frd, "STRESS")
        top = case.probes["top_root"]
        return {
            "end_rotation": rotation[2],
            "end_deflection": reference[1],
            "fibre_stress": sum(stress[n][0] for n in top) / len(top),
        }


class CouplingEndMoment(Benchmark):
    """Beam bent by a moment on DOF 6 of the reference node of a kinematic coupling.

    The beam of the cantilever benchmark, x in [0, L], y in [-H/2, H/2], z in [0, B], with
    nu = 0.3. Its end face x = L follows the reference node at the centre of the face in DOF 1
    only (*COUPLING with *KINEMATIC, one line `1`): the face stays plane and is free to change
    its shape. The moment M about z acts on DOF 6 of the reference node; its DOF 4, the
    rotation about the beam axis, moves no node of the face and is fixed (ccx 2.24 keeps it
    as an unknown without stiffness). The root x = 0 is held along x, and the two ends of its
    neutral axis in y and z. Both ends then fit pure bending with its anticlastic curvature,
    with zs = z - B/2:
      sxx = -M y / I,  u = -k x y,  v = k x^2 / 2 + nu k (y^2 - zs^2) / 2,  w = nu k y zs,
      k = M / (E I),  I = B H^3 / 12.
    Quantities: the rotation of the end face, from the mean .frd u of its top fibre,
    k L = -u / (H/2); the deflection of the end of the neutral axis, k L^2 / 2; the mean .frd
    nodal sxx on the top fibre of the root, -M H / (2 I). The displacement is quadratic, so
    the quadratic elements reproduce it to print precision on every mesh.
    """

    name = "coupling_end_moment"
    quantities = {
        "end_rotation": "displacement",
        "end_deflection": "displacement",
        "fibre_stress": "stress",
    }
    L, H, B = 5.0, 1.0, 1.0
    E, NU, M = 210000.0, 0.3, 100.0

    def exact(self):
        curvature = self.M / (self.E * self.B * self.H**3 / 12)
        return {
            "end_rotation": curvature * self.L,
            "end_deflection": curvature * self.L**2 / 2,
            "fibre_stress": -self.E * curvature * self.H / 2,
        }

    def case(self, kind, level):
        L, H, B = self.L, self.H, self.B
        m = meshing.block(kind, (5 * level, level, level), (L, H, B), origin=(0.0, -H / 2, 0.0))
        root = m.nodes_where(lambda x, y, z: _close(x, 0))
        axis = [m.node_at((0.0, 0.0, z)) for z in (0.0, B)]
        end = m.faces_where(lambda x, y, z: _close(x, L))
        top_root = m.nodes_where(lambda x, y, z: _close(x, 0) and _close(y, H / 2))
        reference = max(m.nodes) + 1
        lines = [
            f"** Beam with a {self.coupling} coupling on its end face, {kind}, level {level}: "
            f"moment M={self.M:g} about z on DOF 6 of the reference node"
        ]
        lines += m.inp_lines()
        lines += ["*NODE", f"{reference},{L:.12g},0,{B / 2:.12g}"]
        lines += _nset("ROOT", root) + _nset("AXIS", axis)
        lines += ["*SURFACE,NAME=END"] + [f"{f.element},S{f.number}" for f in end]
        lines += _material(self.E, self.NU)
        lines += [
            "*BOUNDARY",
            "ROOT,1,1",
            "AXIS,2,3",
        ]
        lines += self.coupling_cards(reference)
        lines += [
            "*STEP",
            "*STATIC",
            "*CLOAD",
            f"{reference},6,{self.M:.12g}",
            "*NODE FILE",
            "U",
            "*EL FILE",
            "S",
            "*END STEP",
            "",
        ]
        probes = {"top_root": top_root, **self.section_probes(m)}
        return Case(self.name, kind, level, H / level, m.dof, "\n".join(lines), probes)

    coupling = "kinematic"

    def coupling_cards(self, reference):
        """The rest of the *BOUNDARY card and the coupling of the end face."""
        return [
            f"{reference},4,4",
            f"*COUPLING,REF NODE={reference},SURFACE=END,CONSTRAINT NAME=PLANE",
            "*KINEMATIC",
            "1",
        ]

    def section_probes(self, m):
        """The nodes of the cross section whose rotation and deflection are compared."""
        top_end = m.nodes_where(lambda x, y, z: _close(x, self.L) and _close(y, self.H / 2))
        return {"top_end": top_end, "axis_end": m.node_at((self.L, 0.0, 0.0))}

    def extract(self, case, dat, frd):
        displacement = outputs.frd_field(frd, "DISP")
        stress = outputs.frd_field(frd, "STRESS")
        top_root, top_end = case.probes["top_root"], case.probes["top_end"]
        along = sum(displacement[n][0] for n in top_end) / len(top_end)
        return {
            "end_rotation": -along / (self.H / 2),
            "end_deflection": displacement[case.probes["axis_end"]][1],
            "fibre_stress": sum(stress[n][0] for n in top_root) / len(top_root),
        }


class DistributingEndMoment(CouplingEndMoment):
    """Beam bent by a moment on DOF 6 of the reference node of a distributing coupling.

    The beam, the supports and the moment M of `CouplingEndMoment`, but the end face x = L is
    the surface of a *COUPLING with *DISTRIBUTING (one line `6,6`): nothing is constrained, and
    the moment on the reference node at the centre of the face becomes the forces
      f_i = -M y_i w_i / sum_j(w_j y_j^2)  along x
    on its nodes, with w_i the share of node i of the area of the face. Their sum is zero
    and their moment is M, but they are not the consistent nodal loads of the bending stress
    -M y / I (y_i w_i A is not the integral of N_i y over the face), and the end face is not
    kept plane: near it the stress is not that of pure bending. By Saint-Venant the
    difference, a load without resultant, dies out within about the depth H, so the
    quantities are taken away from the end: the rotation of the cross section x = S from the
    mean .frd u of its top fibre, k S = -u / (H/2); the deflection of the neutral axis there,
    k S^2 / 2; the mean .frd nodal sxx on the top fibre of the root, -M H / (2 I).
    """

    name = "distributing_end_moment"
    quantities = {
        "section_rotation": "displacement",
        "section_deflection": "displacement",
        "fibre_stress": "stress",
    }
    coupling = "distributing"
    S = 3.0

    def exact(self):
        curvature = self.M / (self.E * self.B * self.H**3 / 12)
        return {
            "section_rotation": curvature * self.S,
            "section_deflection": curvature * self.S**2 / 2,
            "fibre_stress": -self.E * curvature * self.H / 2,
        }

    def coupling_cards(self, reference):
        return [
            f"*COUPLING,REF NODE={reference},SURFACE=END,CONSTRAINT NAME=SPREAD",
            "*DISTRIBUTING",
            "6,6",
        ]

    def section_probes(self, m):
        top = m.nodes_where(lambda x, y, z: _close(x, self.S) and _close(y, self.H / 2))
        return {"top_section": top, "axis_section": m.node_at((self.S, 0.0, 0.0))}

    def extract(self, case, dat, frd):
        displacement = outputs.frd_field(frd, "DISP")
        stress = outputs.frd_field(frd, "STRESS")
        top_root, top_section = case.probes["top_root"], case.probes["top_section"]
        along = sum(displacement[n][0] for n in top_section) / len(top_section)
        return {
            "section_rotation": -along / (self.H / 2),
            "section_deflection": displacement[case.probes["axis_section"]][1],
            "fibre_stress": sum(stress[n][0] for n in top_root) / len(top_root),
        }


def _mean_rotation_lines(nodes, axis_node):
    """The data lines of a *MPC MEANROT of `nodes` with the axis node `axis_node`."""
    fields = [str(n) for node in nodes for n in (node, node, node)] + [str(axis_node)]
    lines = ["MEANROT," + ",".join(fields[:9]) + ","]
    lines += [",".join(fields[i : i + 12]) + "," for i in range(9, len(fields), 12)]
    lines[-1] = lines[-1].rstrip(",")
    return lines


class MeanRotationBending(RigidEndMoment):
    """The mean rotation of a cross section of a bent cantilever (*MPC MEANROT).

    The beam, the rigid end face and the moment M of `RigidEndMoment`. A *MPC MEANROT about z
    holds the mean rotation of the nodes of the cross section x = S, those on the axis y = 0
    left out, on DOF 1 of its axis node. That node is free and not loaded, so the MPC changes
    nothing in the beam and only measures. In pure bending u = -M x y / (E I): the node at
    (S, y) turns by -u / y = M S / (E I) about z whatever its y, and so does their mean.
    Quantity: the mean rotation on the axis node, read from the .dat. The displacement is
    quadratic, so the quadratic elements reproduce it to print precision on every mesh.
    """

    name = "mean_rotation_bending"
    quantities = {"section_rotation": "displacement"}
    S = 2.0

    def exact(self):
        return {"section_rotation": self.M / (self.E * self.B * self.H**3 / 12) * self.S}

    def section_cards(self, m, free_node):
        section = sorted(m.nodes_where(lambda x, y, z: _close(x, self.S) and not _close(y, 0)))
        return ["*NODE,NSET=AXIS", f"{free_node},0,0,1", "*MPC"] + _mean_rotation_lines(
            section, free_node
        )

    def step_extras(self):
        return ["*NODE PRINT,NSET=AXIS", "U"]

    def extract(self, case, dat, frd):
        (axis,) = outputs.dat_block(dat, "displacements (vx,vy,vz) for set AXIS").rows
        return {"section_rotation": axis[0]}


class ElasticaCantilever(Benchmark):
    """Large deflection (NLGEOM) of a cantilever under a tip load of fixed direction.

    Beam x in [0, L], y and z in [-H/2, H/2] (square section), nu = 0, root face x = 0
    clamped, the end face loaded by a uniform shear of resultant P along +y with
    P L^2 / (E I) = 2, applied in one increment. Reference: the inextensible elastica of
    Bisshopp and Drucker (Q. Appl. Math. 3, 1945), as tabulated by Mattiasson (Int. J. Numer.
    Meth. Eng. 17, 1981): tip deflection v/L = 0.49346 and tip shortening -u/L = 0.16064.
    Values = mean over the tip line (x = L, y = 0) of the .dat displacements. The beam is
    slender (L/H = 20), so shear and extension change the 3D answer by about 0.2%; the
    criterion is the finest mesh within 1%, the rate is only reported. Linear elements lock
    in bending at this slenderness, so only quadratic elements run.
    """

    name = "elastica_cantilever"
    quantities = {"tip_deflection": "displacement", "tip_shortening": "displacement"}
    L, H = 10.0, 0.5
    E = 210000.0
    LOAD_PARAMETER = 2.0
    finest_limit = 0.01
    rate_criterion = False

    def levels(self, kind):
        if kind == "C3D20R":
            return [2, 4]
        return [1, 2, 4] if kind in meshing.QUADRATIC else []

    @property
    def load(self):
        inertia = self.H**4 / 12
        return self.LOAD_PARAMETER * self.E * inertia / self.L**2

    def exact(self):
        return {"tip_deflection": 0.49346 * self.L, "tip_shortening": -0.16064 * self.L}

    def case(self, kind, level):
        L, H = self.L, self.H
        m = meshing.block(kind, (20 * level, level, level), (L, H, H), origin=(0.0, -H / 2, -H / 2))
        root = m.nodes_where(lambda x, y, z: _close(x, 0))
        tip_line = m.nodes_where(lambda x, y, z: _close(x, L) and _close(y, 0))
        traction = self.load / (H * H)
        loads = traction_forces(
            m, m.faces_where(lambda x, y, z: _close(x, L)), lambda x, y, z: (0.0, traction, 0.0)
        )
        lines = [
            f"** Elastica cantilever, {kind}, level {level}: clamped root, tip load "
            f"P L^2/(E I) = {self.LOAD_PARAMETER:g} of fixed direction"
        ]
        lines += m.inp_lines()
        lines += _nset("ROOT", root) + _nset("TIPLINE", tip_line)
        lines += _material(self.E, 0.0)
        lines += ["*BOUNDARY", "ROOT,1,3", "*STEP,NLGEOM", "*STATIC", "1.,1.", "*CLOAD"]
        lines += [f"{n},2,{f[1]:.12g}" for n, f in sorted(loads.items()) if f[1] != 0.0]
        lines += ["*NODE PRINT,NSET=TIPLINE", "U", "*END STEP", ""]
        return Case(self.name, kind, level, H / level, m.dof, "\n".join(lines), {})

    def extract(self, case, dat, frd):
        tip = outputs.dat_block(dat, "displacements (vx,vy,vz) for set TIPLINE")
        return {
            "tip_deflection": sum(r[1] for r in tip.rows) / len(tip.rows),
            "tip_shortening": sum(r[0] for r in tip.rows) / len(tip.rows),
        }


class RigidEndRoll(Benchmark):
    """A cantilever rolled into a quarter circle by its rigid end face under NLGEOM.

    The beam of the elastica benchmark, x in [0, L], y and z in [-H/2, H/2], nu = 0, root
    face x = 0 clamped. The nodes of the end face x = L are a *RIGID BODY whose reference
    node lies at the centre of the face and is free; the rotation node is turned by
    theta = pi/2 about z in ten increments. The rigid face moves as a rigid body at any
    rotation only if its MPCs are linearised anew in every iteration. Reference: the
    inextensible elastica in pure bending, an arc of radius L / theta, so the reference node
    moves by v = L (1 - cos theta) / theta and u = L (sin theta / theta - 1), and the moment
    on the rotation node is E I theta / L. Values: the displacement of the reference node
    and the reaction on the rotation node from the .dat. The beam is slender (L/H = 20,
    H theta / L = 0.08): the 3D answer differs from the elastica by about 0.3%; the
    criterion is the finest mesh within 1%, the rate is only reported. Linear elements lock
    in bending at this slenderness, so only quadratic elements run.
    """

    name = "rigid_end_roll"
    quantities = {
        "end_deflection": "displacement",
        "end_shortening": "displacement",
        "end_moment": "stress",
    }
    L, H = 10.0, 0.5
    E = 210000.0
    THETA = math.pi / 2
    finest_limit = 0.01
    rate_criterion = False

    def levels(self, kind):
        if kind == "C3D20R":
            return [2, 4]
        return [1, 2, 4] if kind in meshing.QUADRATIC else []

    def exact(self):
        L, theta = self.L, self.THETA
        return {
            "end_deflection": L * (1 - math.cos(theta)) / theta,
            "end_shortening": L * (math.sin(theta) / theta - 1),
            "end_moment": self.E * self.H**4 / 12 * theta / L,
        }

    def case(self, kind, level):
        L, H = self.L, self.H
        m = meshing.block(kind, (20 * level, level, level), (L, H, H), origin=(0.0, -H / 2, -H / 2))
        root = m.nodes_where(lambda x, y, z: _close(x, 0))
        end = m.nodes_where(lambda x, y, z: _close(x, L))
        reference = max(m.nodes) + 1
        rotation = reference + 1
        lines = [
            f"** Cantilever rolled up by its rigid end face, {kind}, level {level}: rotation "
            "pi/2 about z on the rotation node, NLGEOM"
        ]
        lines += m.inp_lines()
        lines += ["*NODE,NSET=HANDLES"]
        lines += [f"{node},{L:.12g},0,0" for node in (reference, rotation)]
        lines += _nset("ROOT", root) + _nset("END", end)
        lines += _material(self.E, 0.0)
        lines += [
            "*BOUNDARY",
            "ROOT,1,3",
            f"{rotation},1,2",
            f"*RIGID BODY,NSET=END,REF NODE={reference},ROT NODE={rotation}",
        ]
        lines += self.section_cards(m, rotation + 1)
        lines += [
            "*STEP,NLGEOM,INC=100",
            "*STATIC",
            "0.1,1.",
            "*BOUNDARY",
            f"{rotation},3,3,{self.THETA:.12g}",
            "*NODE PRINT,NSET=HANDLES,FREQUENCY=100",
            "U,RF",
        ]
        lines += self.step_extras()
        lines += ["*END STEP", ""]
        return Case(self.name, kind, level, H / level, m.dof, "\n".join(lines), {})

    def section_cards(self, m, free_node):
        """Cards before the step for a model that adds to this one; `free_node` is the first
        unused node number."""
        return []

    def step_extras(self):
        return []

    def extract(self, case, dat, frd):
        (reference, _) = outputs.dat_block(dat, "displacements (vx,vy,vz) for set HANDLES").rows
        (_, rotation) = outputs.dat_block(dat, "forces (fx,fy,fz) for set HANDLES").rows
        return {
            "end_deflection": reference[1],
            "end_shortening": reference[0],
            "end_moment": rotation[2],
        }


class MeanRotationRoll(RigidEndRoll):
    """The mean rotation of the middle section of the rolled-up cantilever (*MPC MEANROT, NLGEOM).

    The beam, the rigid end face and the quarter turn of `RigidEndRoll`. A *MPC MEANROT about
    z holds the mean rotation of the nodes of the cross section x = L/2, those on the axis
    y = 0 left out, on DOF 1 of its axis node. That node is free and not loaded, so the MPC
    changes nothing in the beam and only measures. On the arc of the inextensible elastica the
    section at x has turned by theta x / L, here pi/4, an angle at which the MPC of a step
    that does not iterate, which counts the displacement across the arm of a node, would
    read sin(pi/4). Quantity: the mean rotation on the axis node, read from the .dat. As in
    `RigidEndRoll` the criterion is the finest mesh within 1%, and only quadratic elements
    run.
    """

    name = "mean_rotation_roll"
    quantities = {"section_rotation": "displacement"}

    def exact(self):
        return {"section_rotation": self.THETA / 2}

    def section_cards(self, m, free_node):
        middle = self.L / 2
        section = sorted(m.nodes_where(lambda x, y, z: _close(x, middle) and not _close(y, 0)))
        return ["*NODE,NSET=AXIS", f"{free_node},0,0,1", "*MPC"] + _mean_rotation_lines(
            section, free_node
        )

    def step_extras(self):
        return ["*NODE PRINT,NSET=AXIS,FREQUENCY=100", "U"]

    def extract(self, case, dat, frd):
        (axis,) = outputs.dat_block(dat, "displacements (vx,vy,vz) for set AXIS").rows
        return {"section_rotation": axis[0]}


class LinkedBar(Benchmark):
    """A bar pulled through a rigid link whose far end is moved sideways, by *MPC BEAM and PLANE.

    A bar of square section, x in [0, L], y and z in [-A/2, A/2], with u = 0 on its face
    x = 0 and its axis held against moving across. A *MPC PLANE keeps the end face x = L
    plane (the plane of its centre and two of its corners); a *MPC BEAM links the centre to
    an anchor node outside the mesh at (L + a, 0, b). The anchor is pulled along the bar by the force F and moved across it by w
    in four increments; the *STEP card has no NLGEOM, the *MPC cards switch it on. The link
    keeps its length R = sqrt(a^2 + b^2), so it carries F along the bar whatever its slope,
    and the plane end face spreads it evenly: the bar is in uniaxial stress, with the stretch
    l of the St. Venant-Kirchhoff law under a dead load, E (l^2 - 1) / 2 l A^2 = F. The bar
    end moves by (l - 1) L, the anchor by that plus sqrt(R^2 - (b + w)^2) - a, and the Cauchy
    stress is F / (A^2 (1 - nu (l^2 - 1))), the force on the contracted section. Values: the
    displacements of the bar end and of the anchor and the mean of sxx over the integration
    points, all from the .dat. The homogeneous stretch is in every element type, so every
    mesh is exact to the convergence of the iterations: the criterion is 1e-4 on every mesh,
    with no rate.
    """

    name = "linked_bar"
    quantities = {
        "bar_stretch": "displacement",
        "anchor_displacement": "displacement",
        "bar_stress": "stress",
    }
    L, A = 4.0, 1.0
    E, NU = 210000.0, 0.3
    F = 24000.0
    LINK = (2.0, 0.5)
    W = 0.5
    finest_limit = 1e-4
    rate_criterion = False

    def levels(self, kind):
        return [1, 2]

    def exact(self):
        stretch = 1.0
        for _ in range(50):
            force = self.E * (stretch**2 - 1) / 2 * stretch * self.A**2
            slope = self.E * (3 * stretch**2 - 1) / 2 * self.A**2
            stretch -= (force - self.F) / slope
        (a, b) = self.LINK
        along = math.sqrt(a * a + b * b - (b + self.W) ** 2)
        bar_stretch = (stretch - 1) * self.L
        section = self.A**2 * (1 - self.NU * (stretch**2 - 1))
        return {
            "bar_stretch": bar_stretch,
            "anchor_displacement": bar_stretch + along - a,
            "bar_stress": self.F / section,
        }

    def case(self, kind, level):
        L, A = self.L, self.A
        (a, b) = self.LINK
        divisions = (4 * level, 2 * level, 2 * level)
        m = meshing.block(kind, divisions, (L, A, A), origin=(0.0, -A / 2, -A / 2))
        end = m.nodes_where(lambda x, y, z: _close(x, L))
        half = A / 2
        # The centre is a node of the plane itself: as a node kept in the plane it would be
        # the dependent DOF of one MPC and a term of the other.
        plane = [m.node_at(point) for point in ((L, 0, 0), (L, half, -half), (L, half, half))]
        others = sorted(node for node in end if node not in plane)
        centre, root, beside = (m.node_at(point) for point in ((L, 0, 0), (0, 0, 0), (0, half, 0)))
        anchor = max(m.nodes) + 1
        lines = [
            f"** Bar pulled through a rigid link, {kind}, level {level}: *MPC PLANE on the end "
            "face, *MPC BEAM to the anchor, which is moved across"
        ]
        lines += m.inp_lines()
        lines += ["*NODE", f"{anchor},{L + a:.12g},0,{b:.12g}"]
        lines += _nset("FIXX", m.nodes_where(lambda x, y, z: _close(x, 0)))
        lines += _nset("HANDLES", [centre, anchor])
        lines += _material(self.E, self.NU)
        lines += [
            "*BOUNDARY",
            "FIXX,1,1",
            f"{root},2,3",
            f"{beside},3,3",
            f"{centre},2,3",
            f"{anchor},2,2",
        ]
        lines += ["*MPC", "PLANE," + ",".join(map(str, plane)) + ","]
        lines += meshing.id_lines(others)
        lines += [
            "*MPC",
            f"BEAM,{anchor},{centre}",
            "*STEP,INC=100",
            "*STATIC",
            "0.25,1.",
            "*BOUNDARY",
            f"{anchor},3,3,{self.W:.12g}",
            "*CLOAD",
            f"{anchor},1,{self.F:.12g}",
            "*NODE PRINT,NSET=HANDLES,FREQUENCY=100",
            "U",
            "*EL PRINT,ELSET=EALL,FREQUENCY=100",
            "S",
            "*END STEP",
            "",
        ]
        return Case(self.name, kind, level, A / (2 * level), m.dof, "\n".join(lines), {})

    def extract(self, case, dat, frd):
        (end, anchor) = outputs.dat_block(dat, "displacements (vx,vy,vz) for set HANDLES").rows
        stresses = outputs.dat_block(dat, "stresses (elem, integ.pnt.,sxx").rows
        return {
            "bar_stretch": end[0],
            "anchor_displacement": anchor[0],
            "bar_stress": sum(row[0] for row in stresses) / len(stresses),
        }


class LimitedBar(Benchmark):
    """A bar whose middle half is kept from stretching beyond a distance by *MPC DIST.

    A bar of square section, x in [0, L], y and z in [-A/2, A/2], nu = 0, with u = 0 on its
    face x = 0 and its axis held against moving across, pulled by the traction P on its end
    face in ten fixed increments. Every node of the section x = 3L/4 has a *MPC DIST to the
    node of the section x = L/4 it lies opposite, with the distance L/2 + G on a node of
    its own outside the mesh: the middle half may stretch by G, which P would stretch it
    well beyond. The *STEP card has no NLGEOM, the *MPC cards switch it on. The MPCs are
    free until the middle half has reached its distance and linked from the increment after;
    then they take what of the pull the middle half does not. Without lateral contraction
    the three parts are each in uniaxial stress: the middle half with the stretch
    1 + 2G/L and the Cauchy stress E (l^2 - 1) l / 2 of the St. Venant-Kirchhoff law, the
    two quarters outside with the stretch l of that law under P, E (l^2 - 1) l / 2 = P. The
    end face moves by (l - 1) L/2 + G. Values: the mean displacement of the end face along
    the bar and the mean of sxx over the integration points of the middle half, both from
    the .dat. The stretch is homogeneous in each part and in every element type, so every
    mesh is exact to the convergence of the iterations: the criterion is 1e-4 on every mesh,
    with no rate.

    Only the element types with linear shape functions have a series. The force of an MPC is
    the internal force at its node, the share of the node in the stress of the section; on
    a quadratic face the corner nodes of the hexahedra have a share of the other sign and
    those of the tetrahedra none, and ccx frees a linked MPC that does not pull.
    """

    name = "limited_bar"
    quantities = {"end_displacement": "displacement", "limited_stress": "stress"}
    L, A = 4.0, 1.0
    E, NU = 210000.0, 0.0
    G = 0.1
    P = 30000.0
    finest_limit = 1e-4
    rate_criterion = False

    def levels(self, kind):
        return [] if kind in meshing.QUADRATIC else [1, 2]

    def exact(self):
        stretch = 1.0
        for _ in range(50):
            stress = self.E * (stretch**2 - 1) / 2 * stretch
            slope = self.E * (3 * stretch**2 - 1) / 2
            stretch -= (stress - self.P) / slope
        limited = 1 + 2 * self.G / self.L
        return {
            "end_displacement": (stretch - 1) * self.L / 2 + self.G,
            "limited_stress": self.E * (limited**2 - 1) / 2 * limited,
        }

    def case(self, kind, level):
        L, A = self.L, self.A
        divisions = (4 * level, 2 * level, 2 * level)
        m = meshing.block(kind, divisions, (L, A, A), origin=(0.0, -A / 2, -A / 2))
        end = m.nodes_where(lambda x, y, z: _close(x, L))
        held = sorted(m.nodes_where(lambda x, y, z: _close(x, 3 * L / 4)))
        root, beside = (m.node_at(point) for point in ((0, 0, 0), (0, A / 2, 0)))
        faces = m.faces_where(lambda x, y, z: _close(x, L))
        middle = [
            e
            for e, element in enumerate(m.elements, 1)
            if all(L / 4 - 1e-9 < m.nodes[n][0] < 3 * L / 4 + 1e-9 for n in element)
        ]
        first_limit = max(m.nodes) + 1
        limits = range(first_limit, first_limit + len(held))
        lines = [
            f"** Bar whose middle half is kept from stretching, {kind}, level {level}: a *MPC "
            "DIST from every node of the section x = 3 to the node opposite at x = 1"
        ]
        lines += m.inp_lines()
        lines += ["*NODE,NSET=LIMITS"]
        lines += [f"{limit},{L / 2 + self.G:.12g},0,0" for limit in limits]
        lines += _nset("FIXX", m.nodes_where(lambda x, y, z: _close(x, 0)))
        lines += _nset("END", end)
        lines += ["*ELSET,ELSET=MIDDLE"] + meshing.id_lines(middle)
        lines += _material(self.E, self.NU)
        lines += ["*BOUNDARY", "FIXX,1,1", f"{root},2,3", f"{beside},3,3"]
        for node, limit in zip(held, limits, strict=True):
            _, y, z = m.nodes[node]
            opposite = m.node_at((L / 4, y, z))
            lines += ["*MPC", f"DIST,{node},{node},{node},{opposite},{opposite},{opposite},{limit}"]
        lines += [
            "*STEP,INC=100",
            "*STATIC,DIRECT",
            "0.1,1.",
            "*BOUNDARY",
            "LIMITS,1,1,0.",
            "*DLOAD",
            *(f"{f.element},P{f.number},{-self.P:.12g}" for f in faces),
            "*NODE PRINT,NSET=END,FREQUENCY=100",
            "U",
            "*EL PRINT,ELSET=MIDDLE,FREQUENCY=100",
            "S",
            "*END STEP",
            "",
        ]
        return Case(self.name, kind, level, A / (2 * level), m.dof, "\n".join(lines), {})

    def extract(self, case, dat, frd):
        moved = outputs.dat_block(dat, "displacements (vx,vy,vz) for set END").rows
        stresses = outputs.dat_block(dat, "stresses (elem, integ.pnt.,sxx").rows
        return {
            "end_displacement": sum(row[0] for row in moved) / len(moved),
            "limited_stress": sum(row[0] for row in stresses) / len(stresses),
        }


class GravityBar(Benchmark):
    """Prismatic bar under self-weight, hanging from its x = L face, gravity along -x.

    Bar x in [0, L], y, z in [-A/2, A/2]. Exact solution (uniaxial stress, any nu):
      sxx = rho g x,  u = rho g (x^2 - L^2 + nu (y^2 + z^2)) / (2E),
      v = -nu rho g x y / E,  w = -nu rho g x z / E.
    The x = L face gets the exact u, v, w (so the lateral contraction is not restrained);
    the rest is free. Quantities: axial displacement of the free-end corner (0, -A/2, -A/2)
    (a face centre is not a node of every mesh), exact -rho g (L^2 - nu A^2 / 2) / 2E, and
    the mean .frd nodal sxx over the supported face, exact rho g L (uniform over the
    section; a single corner node of a tet mesh sees 1 to 6 elements, which makes its
    value erratic). Quadratic
    elements contain the exact (quadratic) displacement field, so they reproduce it to
    print precision on every mesh.
    """

    name = "gravity_bar"
    quantities = {"tip_displacement": "displacement", "support_stress": "stress"}
    L, A = 4.0, 1.0
    E, NU, RHO, G = 210000.0, 0.3, 7.85e-3, 9810.0

    def exact(self):
        rg = self.RHO * self.G
        tip = -rg * (self.L**2 - self.NU * self.A**2 / 2) / (2 * self.E)
        return {"tip_displacement": tip, "support_stress": rg * self.L}

    def case(self, kind, level):
        L, A = self.L, self.A
        m = meshing.block(kind, (4 * level, level, level), (L, A, A), origin=(0.0, -A / 2, -A / 2))
        support = m.nodes_where(lambda x, y, z: _close(x, L))
        tip = m.node_at((0.0, -A / 2, -A / 2))

        rg, E, nu = self.RHO * self.G, self.E, self.NU
        lines = [f"** Bar under self-weight, {kind}, level {level}: exact displacement on x=L"]
        lines += m.inp_lines()
        lines += _nset("SUPPORT", support) + _nset("TIP", [tip])
        lines += _material(E, nu, self.RHO)
        lines += ["*STEP", "*STATIC", "*BOUNDARY"]
        for n in sorted(support):
            _, y, z = m.nodes[n]
            lines.append(f"{n},1,1,{rg * nu * (y * y + z * z) / (2 * E):.12g}")
            lines.append(f"{n},2,2,{-nu * rg * L * y / E:.12g}")
            lines.append(f"{n},3,3,{-nu * rg * L * z / E:.12g}")
        lines += [
            "*DLOAD",
            f"EALL,GRAV,{self.G:.12g},-1.,0.,0.",
            "*NODE PRINT,NSET=TIP",
            "U",
            "*NODE PRINT,NSET=SUPPORT,TOTALS=ONLY",
            "RF",
            "*NODE FILE",
            "U",
            "*EL FILE",
            "S",
            "*END STEP",
            "",
        ]
        return Case(
            self.name, kind, level, A / level, m.dof, "\n".join(lines), {"support": support}
        )

    def extract(self, case, dat, frd):
        tip = outputs.dat_block(dat, "displacements (vx,vy,vz) for set TIP")
        stress = outputs.frd_field(frd, "STRESS")
        support = case.probes["support"]
        return {
            "tip_displacement": tip.rows[0][0],
            "support_stress": sum(stress[n][0] for n in support) / len(support),
        }


def _single_layer_levels(kind):
    """Levels of a section meshed with one layer of elements along z, which keeps a long
    series cheap (n=128 linear: 200k DOF on the quarter annulus)."""
    return [4, 8, 16, 32, 64, 128] if kind not in meshing.QUADRATIC else [2, 4, 8, 16, 32]


def _quarter_annulus(kind, level, a, b, graded=False):
    """(mesh, thickness) of the quarter a <= r <= b, 0 <= theta <= 90 deg of an annulus, one
    layer of thickness (b - a)/level along z: block(r, theta, z) mapped by
    (r cos theta, r sin theta, z), level cells along the radius and 2 level along the arc.
    The radial cells are equal, or with `graded` grow in proportion to the radius
    (r = a (b/a)^t, t uniform), which keeps their aspect ratio from the bore to the outside."""
    thickness = (b - a) / level

    def polar(rtz):
        r, t, z = rtz
        if graded:
            r = a * (b / a) ** ((r - a) / (b - a))
        return (r * math.cos(t), r * math.sin(t), z)

    mesh = meshing.block(
        kind,
        (level, 2 * level, 1),
        (b - a, math.pi / 2, thickness),
        origin=(a, 0.0, 0.0),
        mapping=polar,
    )
    return mesh, thickness


class Lame(Benchmark):
    """Thick-walled cylinder under internal pressure p (Lamé), plane strain.

    Quarter of the annulus a <= r <= b, 0 <= theta <= 90 deg, one layer of thickness T along
    z: block(r, theta, z) mapped by (r cos theta, r sin theta, z), so quadratic elements get
    curved edges and linear ones a faceted bore. Symmetry: u_y = 0 on y = 0, u_x = 0 on x = 0;
    plane strain: u_z = 0 on both z faces (the 3D solution then is the plane-strain one,
    independent of z). Internal pressure via *DLOAD Pn on the bore faces; outer surface free.
      sr = A - B/r^2,  st = A + B/r^2,  A = p a^2/(b^2 - a^2),  B = A b^2,
      u_r = (1 + nu)/E ((1 - 2 nu) A r + B/r).
    Quantities at the bore (r = a), where the stress is largest: u_r (mean of the .dat nodal
    displacement over the bore nodes) and sr, st from the .frd nodal stress, rotated into
    (r, theta) at each bore node and averaged. The wall is meshed with n cells radially and
    2n along the arc (cells of aspect about 1:1.2 at mid-wall), the layer is one radial cell
    thick.
    """

    name = "lame"
    quantities = {
        "bore_radial_displacement": "displacement",
        "bore_radial_stress": "stress",
        "bore_hoop_stress": "stress",
    }
    A_IN, B_OUT = 1.0, 2.0
    E, NU, P = 210000.0, 0.3, 100.0

    def levels(self, kind):
        # The bore stress gradient (2B/a^3 = 2.7 p per unit radius) needs the finer levels to
        # reach the asymptotic range.
        return _single_layer_levels(kind)

    def _coefficients(self):
        a, b = self.A_IN, self.B_OUT
        A = self.P * a * a / (b * b - a * a)
        return A, A * b * b

    def exact(self):
        A, B = self._coefficients()
        a = self.A_IN
        ur = (1 + self.NU) / self.E * ((1 - 2 * self.NU) * A * a + B / a)
        return {
            "bore_radial_displacement": ur,
            "bore_radial_stress": A - B / (a * a),
            "bore_hoop_stress": A + B / (a * a),
        }

    def case(self, kind, level):
        a, b = self.A_IN, self.B_OUT
        m, thickness = _quarter_annulus(kind, level, a, b)
        bore = m.nodes_where(lambda x, y, z: _close(math.hypot(x, y), a))
        faces = m.faces_where(lambda x, y, z: _close(math.hypot(x, y), a))
        lines = [
            f"** Lame cylinder (plane strain quarter), {kind}, level {level}: "
            f"internal pressure {self.P:g}"
        ]
        lines += m.inp_lines()
        lines += _nset("YSYM", m.nodes_where(lambda x, y, z: _close(y, 0)))
        lines += _nset("XSYM", m.nodes_where(lambda x, y, z: _close(x, 0)))
        lines += _nset(
            "ZFACES", m.nodes_where(lambda x, y, z: _close(z, 0) or _close(z, thickness))
        )
        lines += _nset("BORE", bore)
        lines += _material(self.E, self.NU)
        lines += ["*BOUNDARY", "YSYM,2,2", "XSYM,1,1", "ZFACES,3,3", "*STEP", "*STATIC", "*DLOAD"]
        lines += [f"{f.element},P{f.number},{self.P:.12g}" for f in faces]
        lines += ["*NODE PRINT,NSET=BORE", "U", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
        return Case(
            self.name,
            kind,
            level,
            (b - a) / level,
            m.dof,
            "\n".join(lines),
            {"bore": bore, "angles": {n: math.atan2(m.nodes[n][1], m.nodes[n][0]) for n in bore}},
        )

    def extract(self, case, dat, frd):
        disp = outputs.dat_block(dat, "displacements (vx,vy,vz) for set BORE")
        stress = outputs.frd_field(frd, "STRESS")
        angles = case.probes["angles"]
        ur = sr = st = 0.0
        for (n,), row in zip(disp.ids, disp.rows, strict=True):
            ur += row[0] * math.cos(angles[n]) + row[1] * math.sin(angles[n])
        for n, t in angles.items():
            sxx, syy, _, sxy = stress[n][:4]
            c, s = math.cos(t), math.sin(t)
            sr += sxx * c * c + syy * s * s + 2 * sxy * c * s
            st += sxx * s * s + syy * c * c - 2 * sxy * c * s
        count = len(angles)
        return {
            "bore_radial_displacement": ur / len(disp.rows),
            "bore_radial_stress": sr / count,
            "bore_hoop_stress": st / count,
        }


class Kirsch(Benchmark):
    """Plate with a circular hole under uniaxial tension S along x (Kirsch), plane strain.

    The quarter a <= r <= b, 0 <= theta <= 90 deg of `Lame` with b = 4a, cut out of the
    infinite plate; the radial cells grow with the radius (ln 4 / n of it, 1.8 times the arc
    of a cell), since equal ones of 3a/n are too long at the hole, where the stress varies
    most. Symmetry: u_y = 0 on y = 0, u_x = 0 on x = 0; plane strain: u_z = 0 on
    both z faces, for which the Kirsch field is an exact 3D solution. The hole is free; the
    outer surface r = b carries the tractions of the Kirsch field as consistent nodal forces,
    so the solution of the cut-out is the field of the infinite plate. With q = a^2/r^2:
      sr  = S/2 (1 - q) + S/2 (1 - 4q + 3q^2) cos 2theta,
      st  = S/2 (1 + q) - S/2 (1 + 3q^2) cos 2theta,
      srt = -S/2 (1 + 2q - 3q^2) sin 2theta,
      u_r = S/(8G) (r (kappa - 1) + 2a^2/r + (2r + 2a^2 (kappa + 1)/r - 2a^4/r^3) cos 2theta),
      u_t = -S/(8G) (2r + 2a^2 (kappa - 1)/r + 2a^4/r^3) sin 2theta,  kappa = 3 - 4 nu.
    Quantities, each at one node on the hole: the hoop stress 3S at theta = 90 deg (.frd nodal
    sxx at (0, a, 0)) and -S at theta = 0 (syy at (a, 0, 0)), and the radial displacement
    S a (kappa + 1) 3/(8G) at theta = 0 (.dat u_x at (a, 0, 0)).
    """

    name = "kirsch"
    quantities = {
        "hoop_stress_at_90": "stress",
        "hoop_stress_at_0": "stress",
        "radial_displacement_at_0": "displacement",
    }
    A_IN, B_OUT = 1.0, 4.0
    E, NU, SIGMA = 210000.0, 0.3, 100.0

    def levels(self, kind):
        return _single_layer_levels(kind)

    def polar_stress(self, r, theta):
        """(sr, st, srt) of the Kirsch field."""
        half, q = self.SIGMA / 2, (self.A_IN / r) ** 2
        c, s = math.cos(2 * theta), math.sin(2 * theta)
        return (
            half * (1 - q) + half * (1 - 4 * q + 3 * q * q) * c,
            half * (1 + q) - half * (1 + 3 * q * q) * c,
            -half * (1 + 2 * q - 3 * q * q) * s,
        )

    def polar_displacement(self, r, theta):
        """(u_r, u_theta) of the Kirsch field in plane strain."""
        a, kappa = self.A_IN, 3 - 4 * self.NU
        scale = self.SIGMA * (1 + self.NU) / (4 * self.E)  # S / (8G)
        radial = 2 * r + 2 * a * a * (kappa + 1) / r - 2 * a**4 / r**3
        hoop = 2 * r + 2 * a * a * (kappa - 1) / r + 2 * a**4 / r**3
        return (
            scale * (r * (kappa - 1) + 2 * a * a / r + radial * math.cos(2 * theta)),
            -scale * hoop * math.sin(2 * theta),
        )

    def exact(self):
        a = self.A_IN
        return {
            "hoop_stress_at_90": self.polar_stress(a, math.pi / 2)[1],
            "hoop_stress_at_0": self.polar_stress(a, 0.0)[1],
            "radial_displacement_at_0": self.polar_displacement(a, 0.0)[0],
        }

    def case(self, kind, level):
        a, b = self.A_IN, self.B_OUT
        m, thickness = _quarter_annulus(kind, level, a, b, graded=True)

        def traction(x, y, z):
            theta = math.atan2(y, x)
            sr, _, srt = self.polar_stress(b, theta)
            c, s = math.cos(theta), math.sin(theta)
            return (sr * c - srt * s, sr * s + srt * c, 0.0)

        loads = traction_forces(
            m, m.faces_where(lambda x, y, z: _close(math.hypot(x, y), b)), traction
        )
        at_0, at_90 = m.node_at((a, 0.0, 0.0)), m.node_at((0.0, a, 0.0))
        lines = [
            f"** Plate with a hole (Kirsch, plane strain quarter), {kind}, level {level}: "
            f"tension {self.SIGMA:g} along x as the exact tractions on r = {b:g}"
        ]
        lines += m.inp_lines()
        lines += _nset("YSYM", m.nodes_where(lambda x, y, z: _close(y, 0)))
        lines += _nset("XSYM", m.nodes_where(lambda x, y, z: _close(x, 0)))
        lines += _nset(
            "ZFACES", m.nodes_where(lambda x, y, z: _close(z, 0) or _close(z, thickness))
        )
        lines += _nset("HOLE0", [at_0])
        lines += _material(self.E, self.NU)
        lines += ["*BOUNDARY", "YSYM,2,2", "XSYM,1,1", "ZFACES,3,3", "*STEP", "*STATIC", "*CLOAD"]
        for n, force in sorted(loads.items()):
            # a force along a held direction (on a symmetry plane) does nothing
            lines += [
                f"{n},{dof},{force[dof - 1]:.12g}"
                for dof in (1, 2)
                if not _close(m.nodes[n][dof - 1], 0)
            ]
        lines += [
            "*NODE PRINT,NSET=HOLE0",
            "U",
            "*NODE FILE",
            "U",
            "*EL FILE",
            "S",
            "*END STEP",
            "",
        ]
        return Case(
            self.name,
            kind,
            level,
            (b - a) / level,
            m.dof,
            "\n".join(lines),
            {"at_0": at_0, "at_90": at_90},
        )

    def extract(self, case, dat, frd):
        disp = outputs.dat_block(dat, "displacements (vx,vy,vz) for set HOLE0")
        stress = outputs.frd_field(frd, "STRESS")
        return {
            "hoop_stress_at_90": stress[case.probes["at_90"]][0],
            "hoop_stress_at_0": stress[case.probes["at_0"]][1],
            "radial_displacement_at_0": disp.rows[0][0],
        }


class Torsion(Benchmark):
    """Saint-Venant torsion of a square bar of side s, twisted by THETA per unit length.

    The full section x, y in [-s/2, s/2] with n x n cells and one layer of thickness s/n
    along z. Both end faces get the in-plane displacements of the Saint-Venant state,
    u = -THETA z y and v = THETA z x, and stay free along z, so the section warps freely and
    the state holds over the whole length; w = 0 at the centre of the face z = 0 removes the
    axial rigid-body motion. Quantities (Timoshenko and Goodier, Theory of Elasticity,
    art. 109, with a = b):
      torque T = k1 G THETA s^4,  k1 = (1 - 192/pi^5 sum tanh(n pi/2)/n^5) / 3 = 0.140577,
      from the .dat nodal reactions of the face z = s/n, sum of x RFy - y RFx;
      largest shear stress k2 G THETA s,  k2 = 1 - 8/pi^2 sum 1/(n^2 cosh(n pi/2)) = 0.675314,
      at the middle of a side: .frd nodal syz at (s/2, 0, 0).
    Both sums run over odd n. The torque is a work-conjugate of the prescribed twist, so it
    is classed as a displacement.
    """

    name = "torsion"
    quantities = {"torque": "displacement", "max_shear_stress": "stress"}
    S = 1.0
    E, NU = 210000.0, 0.3
    THETA = 1.0e-3
    # odd n of the two series, whose terms fall off as n^-5 and faster: 1e-10 beyond n = 200
    SERIES_TERMS = range(1, 200, 2)

    def levels(self, kind):
        return _single_layer_levels(kind)

    def exact(self):
        g = self.E / (2 * (1 + self.NU))
        k1 = (
            1 - 192 / math.pi**5 * sum(math.tanh(n * math.pi / 2) / n**5 for n in self.SERIES_TERMS)
        ) / 3
        k2 = 1 - 8 / math.pi**2 * sum(
            1 / (n * n * math.cosh(n * math.pi / 2)) for n in self.SERIES_TERMS
        )
        return {
            "torque": k1 * g * self.THETA * self.S**4,
            "max_shear_stress": k2 * g * self.THETA * self.S,
        }

    def case(self, kind, level):
        s = self.S
        thickness = s / level
        m = meshing.block(kind, (level, level, 1), (s, s, thickness), origin=(-s / 2, -s / 2, 0.0))
        bottom = m.nodes_where(lambda x, y, z: _close(z, 0))
        top = m.nodes_where(lambda x, y, z: _close(z, thickness))
        twist = self.THETA * thickness
        lines = [
            f"** Torsion of a square bar, {kind}, level {level}: Saint-Venant in-plane "
            f"displacements on both end faces, twist {self.THETA:g} per unit length"
        ]
        lines += m.inp_lines()
        lines += _nset("BOTTOM", bottom) + _nset("TOP", top)
        lines += _material(self.E, self.NU)
        lines += ["*STEP", "*STATIC", "*BOUNDARY", "BOTTOM,1,2,0."]
        lines.append(f"{m.node_at((0.0, 0.0, 0.0))},3,3,0.")
        for n in sorted(top):
            x, y, _ = m.nodes[n]
            lines += [f"{n},1,1,{-twist * y:.12g}", f"{n},2,2,{twist * x:.12g}"]
        lines += ["*NODE PRINT,NSET=TOP", "RF", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
        return Case(
            self.name,
            kind,
            level,
            s / level,
            m.dof,
            "\n".join(lines),
            {"top": {n: m.nodes[n][:2] for n in top}, "side": m.node_at((s / 2, 0.0, 0.0))},
        )

    def extract(self, case, dat, frd):
        forces = outputs.dat_block(dat, "forces (fx,fy,fz) for set TOP")
        stress = outputs.frd_field(frd, "STRESS")
        top = case.probes["top"]
        torque = 0.0
        for (n,), (fx, fy, _) in zip(forces.ids, forces.rows, strict=True):
            x, y = top[n]
            torque += x * fy - y * fx
        return {"torque": torque, "max_shear_stress": stress[case.probes["side"]][4]}


def sphere_sector(kind, level, a, b):
    """1/24 of the hollow sphere a <= r <= b with level^3 cells: block(r, xi, eta) with xi and
    eta in [0, 45 deg], mapped to r d/|d|, d = (tan xi, tan eta, 1). Its side faces lie on the
    planes x = 0, y = 0, x = z and y = z, all symmetry planes of the sphere."""

    def on_sphere(rxe):
        r, xi, eta = rxe
        d = (math.tan(xi), math.tan(eta), 1.0)
        return tuple(r * c / math.hypot(*d) for c in d)

    return meshing.block(
        kind,
        (level, level, level),
        (b - a, math.pi / 4, math.pi / 4),
        origin=(a, 0.0, 0.0),
        mapping=on_sphere,
    )


class LameSphere(Benchmark):
    """Thick-walled sphere under internal pressure p (Lamé).

    The sector of `sphere_sector`, n cells along the radius and along both angles. Symmetry:
    u_x = 0 on x = 0 and u_y = 0 on y = 0 (*BOUNDARY); u_x - u_z = 0 on x = z and
    u_y - u_z = 0 on y = z (*EQUATION), the normal displacement of an oblique plane. Internal
    pressure via *DLOAD Pn on the bore faces; outer surface free. With C = p a^3/(b^3 - a^3):
      sr = C (1 - b^3/r^3),  st = C (1 + b^3/(2 r^3)),
      u_r = C r ((1 - 2 nu) + (1 + nu) b^3/(2 r^3)) / E.
    Quantities at the bore (r = a), as in `Lame`: u_r (mean of the .dat nodal displacement
    along the radius over the bore nodes) and sr, st from the .frd nodal stress at each bore
    node, averaged: sr = n.S n along the radius n, st = (tr S - sr)/2, the mean of the two
    equal stresses across it.
    """

    name = "lame_sphere"
    quantities = {
        "bore_radial_displacement": "displacement",
        "bore_radial_stress": "stress",
        "bore_hoop_stress": "stress",
    }
    A_IN, B_OUT = 1.0, 2.0
    E, NU, P = 210000.0, 0.3, 100.0

    def levels(self, kind):
        # n^3 cells: n=32 linear is 110k DOF (hexahedra), n=16 quadratic up to 110k (C3D10).
        return [4, 8, 16, 32] if kind not in meshing.QUADRATIC else [2, 4, 8, 16]

    @property
    def _scale(self):
        return self.P * self.A_IN**3 / (self.B_OUT**3 - self.A_IN**3)

    def radial_displacement(self, r):
        ratio = self.B_OUT**3 / (2 * r**3)
        return self._scale * r * ((1 - 2 * self.NU) + (1 + self.NU) * ratio) / self.E

    def exact(self):
        ratio = (self.B_OUT / self.A_IN) ** 3
        return {
            "bore_radial_displacement": self.radial_displacement(self.A_IN),
            "bore_radial_stress": self._scale * (1 - ratio),
            "bore_hoop_stress": self._scale * (1 + ratio / 2),
        }

    def case(self, kind, level):
        a, b = self.A_IN, self.B_OUT
        m = sphere_sector(kind, level, a, b)
        bore = m.nodes_where(lambda x, y, z: _close(math.hypot(x, y, z), a))
        faces = m.faces_where(lambda x, y, z: _close(math.hypot(x, y, z), a))
        lines = [
            f"** Lame sphere (1/24 sector), {kind}, level {level}: internal pressure {self.P:g}"
        ]
        lines += m.inp_lines()
        lines += _nset("XSYM", m.nodes_where(lambda x, y, z: _close(x, 0)))
        lines += _nset("YSYM", m.nodes_where(lambda x, y, z: _close(y, 0)))
        lines += _nset("BORE", bore)
        lines += _material(self.E, self.NU)
        lines += ["*BOUNDARY", "XSYM,1,1", "YSYM,2,2", "*EQUATION"]
        for dof in (1, 2):
            for n in m.nodes_where(lambda *xyz, i=dof - 1: _close(xyz[i], xyz[2])):
                lines += ["2", f"{n},{dof},1.,{n},3,-1."]
        lines += ["*STEP", "*STATIC", "*DLOAD"]
        lines += [f"{f.element},P{f.number},{self.P:.12g}" for f in faces]
        lines += ["*NODE PRINT,NSET=BORE", "U", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
        normals = {n: tuple(c / a for c in m.nodes[n]) for n in bore}
        return Case(
            self.name, kind, level, (b - a) / level, m.dof, "\n".join(lines), {"normals": normals}
        )

    def extract(self, case, dat, frd):
        disp = outputs.dat_block(dat, "displacements (vx,vy,vz) for set BORE")
        stress = outputs.frd_field(frd, "STRESS")
        normals = case.probes["normals"]
        ur = sr = st = 0.0
        for (n,), row in zip(disp.ids, disp.rows, strict=True):
            ur += sum(u * c for u, c in zip(row, normals[n], strict=True))
        for n, (nx, ny, nz) in normals.items():
            sxx, syy, szz, sxy, syz, szx = stress[n]
            radial = (
                sxx * nx * nx
                + syy * ny * ny
                + szz * nz * nz
                + 2 * (sxy * nx * ny + syz * ny * nz + szx * nz * nx)
            )
            sr += radial
            st += (sxx + syy + szz - radial) / 2
        count = len(normals)
        return {
            "bore_radial_displacement": ur / len(disp.rows),
            "bore_radial_stress": sr / count,
            "bore_hoop_stress": st / count,
        }


class Hertz(Benchmark):
    """Frictionless Hertz contact of an elastic sphere on an elastic flat, pressed by a force F.

    Quarter model (x, y >= 0) of two blocks of side L and height H of the same material. The
    lower block (master) has the flat top z = 0, the upper one (slave) a spherical bottom of
    radius R >> L. Closed form (Johnson, Contact Mechanics, 4.2), with
    1/E* = 2 (1 - nu^2) / E:
      a^3 = 3 F R / (4 E*),  p(r) = p0 sqrt(1 - r^2/a^2),  p0 = 3 F / (2 pi a^2).
    Symmetry: u_x = 0 on x = 0, u_y = 0 on y = 0; the bottom of the master has u_z = 0. The
    top of the slave carries the uniform pressure F / (4 L^2); the slave is held along z by
    the contact alone, so it starts with an overlap of OVERLAP at the centre, which ccx
    takes up over the step. Surface-to-surface penalty contact with a linear
    pressure-overclosure of slope SLOPE: the penetration p0 / SLOPE is 0.07% of the approach
    a^2 / R. Both blocks are graded towards the contact zone (sinh), with different
    strengths, so the two meshes do not match; a = 0.1 L, so the half-space of the closed
    form is cut off at 10 contact radii.

    Quantities, from the nodal stress of the .frd on the slave surface (p = -szz): p^2 is
    linear in r^2, from p0^2 at the centre to zero at r = a, so the peak pressure and the
    contact radius follow from the least-squares line through p^2 over r^2 of the nodes
    with p above half the largest value. A node spacing cannot resolve the edge of the
    contact, where p falls with a vertical tangent, and a single nodal stress scatters where
    the meshes do not match. Criterion: the finest mesh within 5%; the rates are only
    reported.
    """

    name = "hertz"
    quantities = {"contact_radius": "displacement", "peak_pressure": "stress"}
    SIDE, HEIGHT, RADIUS = 1.0, 1.0, 10.0
    E, NU, FORCE = 210000.0, 0.3, 15.0
    SLOPE, OVERLAP = 1.0e9, 2.0e-4
    SLAVE_GRADING, MASTER_GRADING = 4.0, 3.5
    finest_limit = 0.05
    rate_criterion = False

    def levels(self, kind):
        # Fewer than three cells across the contact radius leave too few nodes for the line.
        return [4, 6, 8] if kind in meshing.QUADRATIC else [8, 12, 16]

    def exact(self):
        modulus = self.E / (2 * (1 - self.NU**2))
        a = (3 * self.FORCE * self.RADIUS / (4 * modulus)) ** (1 / 3)
        return {"contact_radius": a, "peak_pressure": 3 * self.FORCE / (2 * math.pi * a * a)}

    def _block(self, kind, level, grading, surface):
        """A unit block graded towards x = 0, y = 0 and its contact face, mapped so that the
        contact face is `surface(x, y)` and the opposite face flat."""
        L, H = self.SIDE, self.HEIGHT

        def graded(s):
            return math.sinh(grading * s) / math.sinh(grading)

        def mapping(stw):
            s, t, w = stw
            x, y = L * graded(s), L * graded(t)
            if surface is None:
                return (x, y, -H * graded(1 - w))
            bottom = surface(x, y)
            return (x, y, bottom + (H - bottom) * graded(w))

        return meshing.block(kind, (level, level, level), (1.0, 1.0, 1.0), mapping=mapping)

    def case(self, kind, level):
        L, H, R = self.SIDE, self.HEIGHT, self.RADIUS

        def sphere(x, y):
            return R - math.sqrt(R * R - x * x - y * y) - self.OVERLAP

        master = self._block(kind, level, self.MASTER_GRADING, None)
        slave = self._block(kind, level, self.SLAVE_GRADING, sphere)
        m, offset, element_offset = meshing.join(master, slave)

        def on_sphere(x, y, z):
            return _close(z, sphere(x, y))

        def shifted(nodes):
            return [n + offset for n in nodes]

        def surface(name, faces, element_offset=0):
            lines = [f"*SURFACE,NAME={name},TYPE=ELEMENT"]
            return lines + [f"{f.element + element_offset},S{f.number}" for f in faces]

        contact_nodes = slave.nodes_where(on_sphere)
        top_faces = slave.faces_where(lambda x, y, z: _close(z, H))
        x0 = master.nodes_where(lambda x, y, z: _close(x, 0))
        y0 = master.nodes_where(lambda x, y, z: _close(y, 0))
        lines = [
            f"** Hertz contact of a sphere on a flat (quarter model), {kind}, level {level}: "
            f"force {self.FORCE:g}, surface-to-surface penalty contact"
        ]
        lines += m.inp_lines()
        lines += _nset("X0", x0 + shifted(slave.nodes_where(lambda x, y, z: _close(x, 0))))
        lines += _nset("Y0", y0 + shifted(slave.nodes_where(lambda x, y, z: _close(y, 0))))
        lines += _nset("BOTTOM", master.nodes_where(lambda x, y, z: _close(z, -H)))
        lines += _material(self.E, self.NU)
        lines += surface("SLAVE", slave.faces_where(on_sphere), element_offset)
        lines += surface("MASTER", master.faces_where(lambda x, y, z: _close(z, 0)))
        lines += [
            "*SURFACE INTERACTION,NAME=SI",
            "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR",
            f"{self.SLOPE:.12g}",
            "*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE",
            "SLAVE,MASTER",
            "*BOUNDARY",
            "X0,1,1",
            "Y0,2,2",
            "BOTTOM,3,3",
            "*STEP",
            "*STATIC",
            "*DLOAD",
        ]
        pressure = self.FORCE / (4 * L * L)
        lines += [f"{f.element + element_offset},P{f.number},{pressure:.12g}" for f in top_faces]
        lines += ["*NODE PRINT,NSET=BOTTOM,TOTALS=ONLY", "RF"]
        lines += ["*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
        radius = {n + offset: math.hypot(*slave.nodes[n][:2]) for n in contact_nodes}
        return Case(
            self.name,
            kind,
            level,
            L * math.sinh(self.SLAVE_GRADING / level) / math.sinh(self.SLAVE_GRADING),
            m.dof,
            "\n".join(lines),
            {"radius": radius},
        )

    def extract(self, case, dat, frd):
        stress = outputs.frd_field(frd, "STRESS")
        radius = case.probes["radius"]
        pressure = {n: -stress[n][2] for n in radius}
        largest = max(pressure.values())
        points = [(radius[n] ** 2, p * p) for n, p in pressure.items() if p >= 0.5 * largest]
        count = len(points)
        mean_x = sum(x for x, _ in points) / count
        mean_y = sum(y for _, y in points) / count
        slope = sum((x - mean_x) * (y - mean_y) for x, y in points) / sum(
            (x - mean_x) ** 2 for x, _ in points
        )
        at_centre = mean_y - slope * mean_x
        return {
            "contact_radius": math.sqrt(-at_centre / slope),
            "peak_pressure": math.sqrt(at_centre),
        }


class ConcentricCylinders(Benchmark):
    """Two concentric cylinders in frictionless contact, the inner one under the pressure p on
    its bore, plane strain.

    Inner cylinder a <= r <= b, outer cylinder b <= r <= c, same material, no gap: quarter
    model with one layer along z, meshed and supported like `Lame` (symmetry on x = 0 and
    y = 0, u_z = 0 on both z faces). Each cylinder has n cells through its wall; around the
    quarter the inner one has 4n and the outer one 5n, so the two meshes do not match at
    r = b. Surface-to-surface penalty contact with a linear pressure-overclosure of slope
    SLOPE joins them; SLAVE names the cylinder with the slave surface. The pressure only
    presses the cylinders together, so the pair behaves as one cylinder a <= r <= c (Lamé):
      sr = A - B/r^2,  st = A + B/r^2,  A = p a^2/(c^2 - a^2),  B = A c^2,
      u_r = (1 + nu)/E ((1 - 2 nu) A r + B/r),
    so the contact pressure is q = -sr(b) = A (c^2/b^2 - 1), the hoop stress at the bore
    A (1 + c^2/a^2) and the radial displacement of the outer surface 2 (1 - nu^2) A c / E.

    The penalty lets the surfaces overlap by q / SLOPE. With the radial compliance of the two
    surfaces at r = b under a pressure there,
      C = (1 - nu^2) b / E ((b^2 + a^2)/(b^2 - a^2) + (c^2 + b^2)/(c^2 - b^2)) = 4.01e-5,
    the contact pressure, and with it the displacement of the outer surface, is low by
    1 / (1 + SLOPE C): 2.5e-5 at the slope 1e9 of this case, 0.25% at 1e7, 2.4% at 1e6
    (measured on C3D20 at n = 8: -2.5e-5, -0.249%, -2.43%).

    Quantities:
    - the contact pressure as the mean over the rows of the contact stress in the .dat file
      (CSTR: one row per slave integration point in contact);
    - the contact pressure from its resultant: a uniform pressure q on the quarter of the
      interface pushes the outer cylinder with the force q b t along x and along y (t: the
      thickness of the layer), whatever polygon stands for the arc, and its supports on
      x = 0 and y = 0 hold that force (RF totals in the .dat file). The statistics of the
      contact force (CF) are not asked for: the moment about their centre of gravity is
      round-off under this load, which no two solvers share;
    - the hoop stress at the bore from the .frd nodal stress and the radial displacement of
      the outer surface from the .dat file, both as means over the nodes there.

    The faces of the linear elements are flat: a polygon of 4n sides lies in one of 5n, and
    the two touch near the corners only (they gape by up to b (pi/8n)^2 / 8 in between, as
    much as the cylinders move at n = 8 under the P of `Lame`; P is therefore 20 times
    that). The resultant is right, but the points in contact carry a multiple of q, and the
    contact stress has no rows for the others: its mean is not the pressure of the closed
    form. The curved faces of the quadratic elements differ by 1e-5 at n = 4, which the
    stiff penalty turns into a scatter of the contact stress of +-35% there and +-2% at
    n = 8.

    Criterion: the finest mesh within 1%. The rates are only reported: the quadratic
    elements reach the error of the penalty at the coarsest level in the displacement and
    the resultant, and stay there.
    """

    name = "concentric_cylinders"
    quantities = {
        "contact_pressure": "stress",
        "resultant_contact_pressure": "stress",
        "bore_hoop_stress": "stress",
        "outer_radial_displacement": "displacement",
    }
    A_IN, B_MID, C_OUT = 1.0, 1.5, 2.0
    E, NU, P = 210000.0, 0.3, 2000.0
    SLOPE = 1.0e9
    SLAVE = "inner"
    JOINT = "surface-to-surface penalty contact"
    INNER_ARC, OUTER_ARC = 4, 5
    rate_criterion = False

    def levels(self, kind):
        # C3D8R needs n = 64 for the hoop stress at the bore (first order, as in `Lame`).
        return [4, 8, 16] if kind in meshing.QUADRATIC else [4, 8, 16, 32, 64]

    def exact(self):
        a, b, c = self.A_IN, self.B_MID, self.C_OUT
        A = self.P * a * a / (c * c - a * a)
        pressure = A * (c * c / (b * b) - 1)
        return {
            "contact_pressure": pressure,
            "resultant_contact_pressure": pressure,
            "bore_hoop_stress": A * (1 + c * c / (a * a)),
            "outer_radial_displacement": 2 * (1 - self.NU**2) * A * c / self.E,
        }

    def _ring(self, kind, level, inner, outer, arc, thickness):
        def polar(rtz):
            r, t, z = rtz
            return (r * math.cos(t), r * math.sin(t), z)

        return meshing.block(
            kind,
            (level, arc * level, 1),
            (outer - inner, math.pi / 2, thickness),
            origin=(inner, 0.0, 0.0),
            mapping=polar,
        )

    def case(self, kind, level):
        a, b, c = self.A_IN, self.B_MID, self.C_OUT
        thickness = (b - a) / level
        inner = self._ring(kind, level, a, b, self.INNER_ARC, thickness)
        outer = self._ring(kind, level, b, c, self.OUTER_ARC, thickness)
        m, offset, element_offset = meshing.join(inner, outer)

        def at(radius):
            return lambda x, y, z: _close(math.hypot(x, y), radius)

        def both(predicate):
            return inner.nodes_where(predicate) + [n + offset for n in outer.nodes_where(predicate)]

        def surface(name, faces, element_offset=0):
            lines = [f"*SURFACE,NAME={name},TYPE=ELEMENT"]
            return lines + [f"{f.element + element_offset},S{f.number}" for f in faces]

        inner_names, outer_names = (
            ("SLAVE", "MASTER") if self.SLAVE == "inner" else ("MASTER", "SLAVE")
        )
        bore = inner.nodes_where(at(a))
        rim = [n + offset for n in outer.nodes_where(at(c))]
        lines = [
            f"** Two concentric cylinders (plane strain quarter), {kind}, level {level}: "
            f"internal pressure {self.P:g}, {self.JOINT}, the {self.SLAVE} cylinder is the slave"
        ]
        lines += m.inp_lines()
        lines += _nset("YSYM", both(lambda x, y, z: _close(y, 0)))
        lines += _nset("XSYM", both(lambda x, y, z: _close(x, 0)))
        lines += _nset("ZFACES", both(lambda x, y, z: _close(z, 0) or _close(z, thickness)))
        lines += _nset("RIM", rim)
        lines += _nset(
            "OUTERX0", [n + offset for n in outer.nodes_where(lambda x, y, z: _close(x, 0))]
        )
        lines += _nset(
            "OUTERY0", [n + offset for n in outer.nodes_where(lambda x, y, z: _close(y, 0))]
        )
        lines += _material(self.E, self.NU)
        lines += surface(inner_names, inner.faces_where(at(b)))
        lines += surface(outer_names, outer.faces_where(at(b)), element_offset)
        lines += self._joint(level)
        lines += [
            "*BOUNDARY",
            "YSYM,2,2",
            "XSYM,1,1",
            "ZFACES,3,3",
            "*STEP",
            "*STATIC",
            "*DLOAD",
        ]
        lines += [f"{f.element},P{f.number},{self.P:.12g}" for f in inner.faces_where(at(a))]
        lines += ["*NODE PRINT,NSET=RIM", "U"]
        lines += self._joint_output()
        lines += ["*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]

        def angles(nodes):
            return {n: math.atan2(m.nodes[n][1], m.nodes[n][0]) for n in nodes}

        return Case(
            self.name,
            kind,
            level,
            (b - a) / level,
            m.dof,
            "\n".join(lines),
            {
                "bore": angles(bore),
                "rim": angles(rim),
                "interface": angles(inner.nodes_where(at(b))),
                "thickness": thickness,
            },
        )

    def _joint(self, level):
        """The cards that join the surfaces SLAVE and MASTER."""
        return [
            "*SURFACE INTERACTION,NAME=SI",
            "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR",
            f"{self.SLOPE:.12g}",
            "*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE",
            "SLAVE,MASTER",
        ]

    def _joint_output(self):
        """The output requests of the joint, next to the displacement of the rim."""
        return [
            "*NODE PRINT,NSET=OUTERX0,TOTALS=ONLY",
            "RF",
            "*NODE PRINT,NSET=OUTERY0,TOTALS=ONLY",
            "RF",
            "*CONTACT PRINT",
            "CSTR",
        ]

    def extract(self, case, dat, frd):
        contact = outputs.dat_block(dat, "contact stress (slave element+face,press,tang1,tang2)")
        disp = outputs.dat_block(dat, "displacements (vx,vy,vz) for set RIM")
        rim = case.probes["rim"]
        ur = sum(
            row[0] * math.cos(rim[n]) + row[1] * math.sin(rim[n])
            for (n,), row in zip(disp.ids, disp.rows, strict=True)
        )
        stress = outputs.frd_field(frd, "STRESS")
        held = [
            abs(outputs.dat_block(dat, f"total force (fx,fy,fz) for set {name}").rows[0][axis])
            for axis, name in enumerate(("OUTERX0", "OUTERY0"))
        ]
        projected = self.B_MID * case.probes["thickness"]
        return {
            "contact_pressure": sum(row[0] for row in contact.rows) / len(contact.rows),
            "resultant_contact_pressure": sum(held) / (2 * projected),
            "bore_hoop_stress": _mean_polar_stress(stress, case.probes["bore"])[1],
            "outer_radial_displacement": ur / len(disp.rows),
        }


class ConcentricCylindersOuterSlave(ConcentricCylinders):
    """`ConcentricCylinders` with the slave surface on the outer cylinder."""

    name = "concentric_cylinders_outer_slave"
    SLAVE = "outer"


class TiedCylinders(ConcentricCylinders):
    """The two cylinders of `ConcentricCylinders` joined by a tie (*TIE) instead of contact.

    Same quarter model, meshes and load. The outer cylinder, with 5n elements around the
    quarter against the 4n of the inner one, has the slave surface: each of its nodes on
    r = b is fixed to the face of the inner cylinder it is projected onto, by one MPC per
    direction. The pair is then one cylinder a <= r <= c (Lamé), as in `ConcentricCylinders`,
    without the overlap of a penalty.

    The slave nodes lie on the circle r = b, the flat faces of the linear elements on the
    chords of a polygon of 4n sides, up to b (pi/16n)^2 / 2 away from it (1.8e-3 at n = 4).
    ccx's default tolerance, 2.5% of a mean size of the master triangles (about 1e-3 at
    n = 4), would leave those nodes untied, so the deck gives POSITION TOLERANCE as a
    twentieth of the radial element size. The tie moves the slave nodes onto the master
    faces (ADJUST is on by default).

    Quantities: the hoop stress at the bore and the radial stress at the interface, from the
    .frd nodal stress of the inner cylinder, and the radial displacement of the outer
    surface from the .dat file, all as means over the nodes there.

    The MPCs fix the slave nodes to the master faces, but a master node between two slave
    nodes is free to leave the slave face: the two meshes are not conforming at r = b. The
    rates are therefore only reported; the criterion is the finest mesh within 1%.
    """

    name = "tied_cylinders"
    quantities = {
        "bore_hoop_stress": "stress",
        "interface_radial_stress": "stress",
        "outer_radial_displacement": "displacement",
    }
    SLAVE = "outer"
    JOINT = "tied (*TIE)"

    def exact(self):
        a, b, c = self.A_IN, self.B_MID, self.C_OUT
        A = self.P * a * a / (c * c - a * a)
        return {
            "bore_hoop_stress": A * (1 + c * c / (a * a)),
            "interface_radial_stress": A * (1 - c * c / (b * b)),
            "outer_radial_displacement": 2 * (1 - self.NU**2) * A * c / self.E,
        }

    def _joint(self, level):
        tolerance = (self.B_MID - self.A_IN) / (20 * level)
        return [f"*TIE,NAME=JOINT,POSITION TOLERANCE={tolerance:.12g}", "SLAVE,MASTER"]

    def _joint_output(self):
        return []

    def extract(self, case, dat, frd):
        disp = outputs.dat_block(dat, "displacements (vx,vy,vz) for set RIM")
        rim = case.probes["rim"]
        ur = sum(
            row[0] * math.cos(rim[n]) + row[1] * math.sin(rim[n])
            for (n,), row in zip(disp.ids, disp.rows, strict=True)
        )
        stress = outputs.frd_field(frd, "STRESS")
        return {
            "bore_hoop_stress": _mean_polar_stress(stress, case.probes["bore"])[1],
            "interface_radial_stress": _mean_polar_stress(stress, case.probes["interface"])[0],
            "outer_radial_displacement": ur / len(disp.rows),
        }


def inflated_cylinder(a, b, E, nu, p, steps=2000):
    """Plane-strain thick cylinder a <= R <= b of St. Venant-Kirchhoff material inflated by a
    follower pressure p on its bore; returns (u_r(a), Cauchy sr(a), Cauchy st(a)).

    Radial displacement u(R): stretches lr = 1 + u', lt = 1 + u/R, lz = 1; Green-Lagrange
    strains (l^2 - 1)/2; PK2 stresses Sr, St from Lame's constants; first Piola-Kirchhoff
    Pr = lr Sr, Pt = lt St with dPr/dR + (Pr - Pt)/R = 0. The pressure acts on the deformed
    bore, Pr(a) = -p lt(a); the outer surface is free, Pr(b) = 0. Shooting on u(a) with RK4
    in (u, Pr), lr from Pr by Newton; Cauchy sr = lr Sr / lt, st = lt St / lr.
    """
    lame = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    stiff = lame + 2 * mu

    def stresses(lr, lt):
        er, et = (lr * lr - 1) / 2, (lt * lt - 1) / 2
        return stiff * er + lame * et, lame * er + stiff * et

    def radial_stretch(pr, lt):
        lr = 1.0
        for _ in range(100):
            sr, _ = stresses(lr, lt)
            step = (lr * sr - pr) / (stiff * (3 * lr * lr - 1) / 2 + lame * (lt * lt - 1) / 2)
            lr -= step
            if abs(step) < 1e-15:
                break
        return lr

    def slope(r, y):
        u, pr = y
        lt = 1 + u / r
        lr = radial_stretch(pr, lt)
        return (lr - 1, -(pr - lt * stresses(lr, lt)[1]) / r)

    def outer_traction(u0):
        y = (u0, -p * (1 + u0 / a))
        h = (b - a) / steps
        for i in range(steps):
            r = a + i * h
            k1 = slope(r, y)
            k2 = slope(r + h / 2, [y[j] + h / 2 * k1[j] for j in range(2)])
            k3 = slope(r + h / 2, [y[j] + h / 2 * k2[j] for j in range(2)])
            k4 = slope(r + h, [y[j] + h * k3[j] for j in range(2)])
            y = [y[j] + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(2)]
        return y[1]

    linear = (1 + nu) / E * (p * a * a / (b * b - a * a)) * ((1 - 2 * nu) * a + b * b / a)
    x0, x1 = linear, 1.1 * linear
    f0, f1 = outer_traction(x0), outer_traction(x1)
    while abs(x1 - x0) > 1e-14 * abs(x1):
        x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
        f1 = outer_traction(x1)
    lt = 1 + x1 / a
    lr = radial_stretch(-p * lt, lt)
    sr, st = stresses(lr, lt)
    return x1, lr * sr / lt, lt * st / lr


class InflatedCylinder(Lame):
    """The Lame cylinder under NLGEOM, inflated by a large follower pressure.

    Mesh and supports as in `Lame`; E = 1000, nu = 0.3, p = 80 on the bore (*DLOAD Pn,
    which follows the deformed bore under NLGEOM). The bore grows by 16.5% (the linear
    answer is 15.3%). Reference: the one-dimensional large-deformation solution of
    `inflated_cylinder` (St. Venant-Kirchhoff, as ccx treats *ELASTIC under NLGEOM),
    integrated to about 1e-12. Quantity: the bore radial displacement (mean over the bore
    nodes, which keep their angle). The pressure lags one Newton iteration as in ccx, so a
    converged increment is in equilibrium only within ccx's residual tolerance: the error
    levels off at about -0.2% (with tolerances of 1e-9 it falls below 1e-4 at n = 8). The
    criterion is the finest mesh within 0.5%; the rate is only reported. The bore stresses
    are left out: their nodal extrapolation converges too slowly for this series to resolve.
    """

    name = "inflated_cylinder"
    quantities = {"bore_radial_displacement": "displacement"}
    E, NU, P = 1000.0, 0.3, 80.0
    finest_limit = 0.005
    rate_criterion = False

    def levels(self, kind):
        return [2, 4, 8] if kind in meshing.QUADRATIC else [4, 8, 16, 32]

    def exact(self):
        ur, _, _ = inflated_cylinder(self.A_IN, self.B_OUT, self.E, self.NU, self.P)
        return {"bore_radial_displacement": ur}

    def case(self, kind, level):
        case = super().case(kind, level)
        deck = case.deck.replace("** Lame cylinder", "** Inflated cylinder under NLGEOM", 1)
        case.deck = deck.replace("\n*STEP\n", "\n*STEP,NLGEOM\n", 1)
        case.benchmark = self.name
        return case

    def extract(self, case, dat, frd):
        ur = super().extract(case, dat, frd)["bore_radial_displacement"]
        return {"bore_radial_displacement": ur}


class RotatingBar(Benchmark):
    """Prismatic bar rotating about the z axis through its end x = 0 (*DLOAD CENTRIF).

    Bar x in [0, L], y, z in [-A/2, A/2], nu = 0, body force rho w^2 (x, y, 0). Exact
    solution (nu = 0 decouples the directions):
      sxx = rho w^2 (L^2 - x^2) / 2,  syy = rho w^2 (A^2/4 - y^2) / 2,  other stresses 0,
      u = rho w^2 (L^2 x - x^3/3) / (2E),  v = rho w^2 (A^2 y/4 - y^3/3) / (2E),  w = 0.
    The x = 0 face gets the exact u, v, w; the rest is free. Quantities: axial displacement of
    the free end (mean over the x = L nodes, all of which move by u(L) = rho w^2 L^3 / 3E)
    and the mean .frd nodal sxx over the x = 0 face, exact rho w^2 L^2 / 2. The displacement
    is cubic in x, so quadratic elements are not exact.
    """

    name = "rotating_bar"
    quantities = {"tip_displacement": "displacement", "root_stress": "stress"}
    L, A = 4.0, 1.0
    E, RHO, OMEGA2 = 210000.0, 7.85e-3, 1.0e4

    def exact(self):
        rw = self.RHO * self.OMEGA2
        return {
            "tip_displacement": rw * self.L**3 / (3 * self.E),
            "root_stress": rw * self.L**2 / 2,
        }

    def case(self, kind, level):
        L, A = self.L, self.A
        m = meshing.block(kind, (4 * level, level, level), (L, A, A), origin=(0.0, -A / 2, -A / 2))
        root = m.nodes_where(lambda x, y, z: _close(x, 0))
        tip = m.nodes_where(lambda x, y, z: _close(x, L))
        rw, E = self.RHO * self.OMEGA2, self.E
        lines = [f"** Bar rotating about its end, {kind}, level {level}: exact displacement on x=0"]
        lines += m.inp_lines()
        lines += _nset("ROOT", root) + _nset("TIP", tip)
        lines += _material(E, 0.0, self.RHO)
        lines += ["*STEP", "*STATIC", "*BOUNDARY"]
        for n in sorted(root):
            y = m.nodes[n][1]
            lines += [f"{n},1,1,0.", f"{n},2,2,{rw * (A * A * y / 4 - y**3 / 3) / (2 * E):.12g}"]
            lines.append(f"{n},3,3,0.")
        lines += [
            "*DLOAD",
            f"EALL,CENTRIF,{self.OMEGA2:.12g},0.,0.,0.,0.,0.,1.",
            "*NODE PRINT,NSET=TIP",
            "U",
            "*NODE PRINT,NSET=ROOT,TOTALS=ONLY",
            "RF",
            "*NODE FILE",
            "U",
            "*EL FILE",
            "S,NOE",  # the stress error estimate is roundoff noise here (C3D8: 1e-12)
            "*END STEP",
            "",
        ]
        return Case(self.name, kind, level, A / level, m.dof, "\n".join(lines), {"root": root})

    def extract(self, case, dat, frd):
        tip = outputs.dat_block(dat, "displacements (vx,vy,vz) for set TIP")
        stress = outputs.frd_field(frd, "STRESS")
        root = case.probes["root"]
        return {
            "tip_displacement": sum(r[0] for r in tip.rows) / len(tip.rows),
            "root_stress": sum(stress[n][0] for n in root) / len(root),
        }


class RotatingDisk(Benchmark):
    """Hollow disk rotating about its axis z (*DLOAD CENTRIF), plane strain (Timoshenko &
    Goodier, Theory of Elasticity, rotating disks and long cylinders).

    Quarter of the annulus a <= r <= b with one layer along z, meshed and supported like Lame
    (symmetry on x = 0 and y = 0, u_z = 0 on both z faces, so the 3D solution is the
    plane-strain one); both cylindrical surfaces free. With K = (3 - 2 nu) / (8 (1 - nu)) and
    c = (1 + 2 nu) / (3 - 2 nu):
      sr = K rho w^2 (a^2 + b^2 - a^2 b^2 / r^2 - r^2),
      st = K rho w^2 (a^2 + b^2 + a^2 b^2 / r^2 - c r^2),
      u_r = r (1 + nu) / E ((1 - nu) st - nu sr).
    Quantities: u_r and st at the bore (r = a, where st is largest and sr = 0), and sr at
    mid-wall (r = (a + b)/2, a node line at every level), all as means over the nodes there
    (u_r from the .dat, stresses from the .frd rotated into (r, theta)).
    """

    name = "rotating_disk"
    quantities = {
        "bore_radial_displacement": "displacement",
        "bore_hoop_stress": "stress",
        "midwall_radial_stress": "stress",
    }
    A_IN, B_OUT = 1.0, 2.0
    E, NU, RHO, OMEGA2 = 210000.0, 0.3, 7.85e-3, 1.0e4

    def levels(self, kind):
        return Lame().levels(kind)

    def stresses(self, r):
        a2, b2, nu = self.A_IN**2, self.B_OUT**2, self.NU
        k = (3 - 2 * nu) / (8 * (1 - nu)) * self.RHO * self.OMEGA2
        c = (1 + 2 * nu) / (3 - 2 * nu)
        return k * (a2 + b2 - a2 * b2 / r**2 - r**2), k * (a2 + b2 + a2 * b2 / r**2 - c * r**2)

    def exact(self):
        a, nu = self.A_IN, self.NU
        sr, st = self.stresses(a)
        return {
            "bore_radial_displacement": a * (1 + nu) / self.E * ((1 - nu) * st - nu * sr),
            "bore_hoop_stress": st,
            "midwall_radial_stress": self.stresses((a + self.B_OUT) / 2)[0],
        }

    def case(self, kind, level):
        a, b = self.A_IN, self.B_OUT
        thickness = (b - a) / level

        def polar(rtz):
            r, t, z = rtz
            return (r * math.cos(t), r * math.sin(t), z)

        m = meshing.block(
            kind,
            (level, 2 * level, 1),
            (b - a, math.pi / 2, thickness),
            origin=(a, 0.0, 0.0),
            mapping=polar,
        )
        bore = m.nodes_where(lambda x, y, z: _close(math.hypot(x, y), a))
        midwall = m.nodes_where(lambda x, y, z: _close(math.hypot(x, y), (a + b) / 2))
        lines = [
            f"** Rotating disk (plane strain quarter), {kind}, level {level}: "
            f"speed squared {self.OMEGA2:g}"
        ]
        lines += m.inp_lines()
        lines += _nset("YSYM", m.nodes_where(lambda x, y, z: _close(y, 0)))
        lines += _nset("XSYM", m.nodes_where(lambda x, y, z: _close(x, 0)))
        lines += _nset(
            "ZFACES", m.nodes_where(lambda x, y, z: _close(z, 0) or _close(z, thickness))
        )
        lines += _nset("BORE", bore)
        lines += _material(self.E, self.NU, self.RHO)
        lines += ["*BOUNDARY", "YSYM,2,2", "XSYM,1,1", "ZFACES,3,3", "*STEP", "*STATIC", "*DLOAD"]
        lines += [f"EALL,CENTRIF,{self.OMEGA2:.12g},0.,0.,0.,0.,0.,1."]
        lines += ["*NODE PRINT,NSET=BORE", "U", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]

        def angles(nodes):
            return {n: math.atan2(m.nodes[n][1], m.nodes[n][0]) for n in nodes}

        return Case(
            self.name,
            kind,
            level,
            (b - a) / level,
            m.dof,
            "\n".join(lines),
            {"bore": angles(bore), "midwall": angles(midwall)},
        )

    def extract(self, case, dat, frd):
        disp = outputs.dat_block(dat, "displacements (vx,vy,vz) for set BORE")
        stress = outputs.frd_field(frd, "STRESS")
        bore = case.probes["bore"]
        ur = sum(
            row[0] * math.cos(bore[n]) + row[1] * math.sin(bore[n])
            for (n,), row in zip(disp.ids, disp.rows, strict=True)
        )
        return {
            "bore_radial_displacement": ur / len(disp.rows),
            "bore_hoop_stress": _mean_polar_stress(stress, bore)[1],
            "midwall_radial_stress": _mean_polar_stress(stress, case.probes["midwall"])[0],
        }


def _mean_polar_stress(stress, angles):
    """Mean (sr, st) over the nodes in `angles` (node -> polar angle) from global sxx, syy,
    sxy."""
    sr = st = 0.0
    for n, t in angles.items():
        sxx, syy, _, sxy = stress[n][:4]
        c, s = math.cos(t), math.sin(t)
        sr += sxx * c * c + syy * s * s + 2 * sxy * c * s
        st += sxx * s * s + syy * c * c - 2 * sxy * c * s
    return sr / len(angles), st / len(angles)


def _squared(t, n):
    """Lattice coordinate t in [0, 1] (n cells, midside nodes at half steps) moved to t^2 at
    the cell corners; a midside node stays at the midpoint of its moved corners (mapping it as
    well would shift it toward the quarter point and spoil the quadratic elements)."""
    k = round(2 * n * t)
    if k % 2 == 0:
        return (k / (2 * n)) ** 2
    return (((k - 1) / (2 * n)) ** 2 + ((k + 1) / (2 * n)) ** 2) / 2


class _EllipticQuarter(Benchmark):
    """Shared geometry of NAFEMS LE1 and LE10: the quarter (x, y >= 0) of the region between
    the ellipses (x/2)^2 + y^2 = 1 (inner) and (x/3.25)^2 + (y/2.75)^2 = 1 (outer), extruded
    over z in [z0, z0 + t]; E = 210 GPa, nu = 0.3 (MPa and m).

    Source: NAFEMS, "The Standard NAFEMS Benchmarks", TNSB Rev. 3, 1990 (tests LE1, LE10),
    as restated in the Abaqus Benchmarks Manual (sections "LE1" and "LE10") and the
    Code_Aster validation cases SSLP / SSLV of the same names; the NAFEMS report itself
    was not available to check against.

    Mesh: a structured block in (s, theta, z) mapped to
      x = (2 + 1.25 s) cos(theta),  y = (1 + 1.75 s) sin(theta),  s in [0, 1], theta in [0, pi/2],
    so both ellipses are exact at the nodes (midside nodes included) and D = (2, 0) is the
    node s = theta = 0. The radial corner spacing is graded toward the inner ellipse, where the
    stress concentrates (s = t^2 with t uniform, first ring 1/n^2 of the width): with uniform
    s the D stress was still 2-8% off at the finest levels for most element types.
    Stress at D = the .frd nodal value (ccx extrapolates integration-point stress to the nodes
    and averages over the elements sharing the node).

    The targets are 3-digit values of the plane-stress (LE1) / fine 3D (LE10) solution, not a
    closed form, so the criterion is the finest mesh within 2%; the rate is only reported.
    """

    E, NU = 210000.0, 0.3
    T, Z0 = 1.0, 0.0
    TARGET = 0.0
    finest_limit = 0.02
    rate_criterion = False

    def divisions(self, level):
        raise NotImplementedError

    def h(self, level):
        raise NotImplementedError

    def mesh(self, kind, level):
        n_s = self.divisions(level)[0]

        def mapping(p):
            s, theta = _squared(p[0], n_s), p[1] * math.pi / 2
            return ((2 + 1.25 * s) * math.cos(theta), (1 + 1.75 * s) * math.sin(theta), p[2])

        return meshing.block(
            kind, self.divisions(level), (1.0, 1.0, self.T), (0.0, 0.0, self.Z0), mapping
        )

    @staticmethod
    def on_outer(x, y, z):
        return abs((x / 3.25) ** 2 + (y / 2.75) ** 2 - 1) < 1e-9

    def exact(self):
        return {"syy_at_D": self.TARGET}

    def extract(self, case, dat, frd):
        stress = outputs.frd_field(frd, "STRESS")
        d = case.probes["D"]
        return {"syy_at_D": sum(stress[n][1] for n in d) / len(d)}

    def _deck(self, kind, level, m, title, constraints, dload, probes):
        lines = [f"** {title}, {kind}, level {level}"]
        lines += m.inp_lines()
        lines += _nset("D", probes)
        lines += _material(self.E, self.NU)
        lines += ["*STEP", "*STATIC", "*BOUNDARY"]
        lines += [f"{n},{first},{last},0." for n, first, last in constraints]
        lines += ["*DLOAD"] + dload
        lines += ["*NODE PRINT,NSET=D", "U", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
        return Case(self.name, kind, level, self.h(level), m.dof, "\n".join(lines), {"D": probes})


class NafemsLE1(_EllipticQuarter):
    """NAFEMS LE1, elliptic membrane: uniform outward normal pressure 10 MPa on the outer
    edge, ux = 0 on x = 0, uy = 0 on y = 0, plane stress, thickness 0.1. Target: syy at
    D = (2, 0) = 92.7 MPa.

    Plane stress as a thin 3D slab: the upper half z in [0, 0.05] of the 0.1 plate with
    uz = 0 on the mid-plane z = 0 (symmetry) and both faces free (sigma_zz = 0 on them), one
    element through the half thickness, so uz is (bi)linear in z and the slab behaves as a
    generalised plane-stress membrane. Value at D = mean over the nodes on the line through D.
    Refinement is in plane: level n = n elements radially, 2n around the quarter.
    """

    name = "nafems_le1"
    quantities = {"syy_at_D": "stress"}
    T = 0.05
    TARGET = 92.7
    PRESSURE = 10.0

    def levels(self, kind):
        return [1, 2, 4, 8] if kind in meshing.QUADRATIC else [2, 4, 8, 16, 32]

    def divisions(self, level):
        return (level, 2 * level, 1)

    def h(self, level):
        return 1.25 / level

    def case(self, kind, level):
        m = self.mesh(kind, level)
        constraints = [(n, 1, 1) for n in m.nodes_where(lambda x, y, z: _close(x, 0))]
        constraints += [(n, 2, 2) for n in m.nodes_where(lambda x, y, z: _close(y, 0))]
        constraints += [(n, 3, 3) for n in m.nodes_where(lambda x, y, z: _close(z, 0))]
        dload = [
            f"{f.element},P{f.number},{-self.PRESSURE:.12g}" for f in m.faces_where(self.on_outer)
        ]
        d = m.nodes_where(lambda x, y, z: _close(x, 2) and _close(y, 0))
        return self._deck(
            kind, level, m, "NAFEMS LE1 elliptic membrane", sorted(constraints), dload, d
        )


class NafemsLE10(_EllipticQuarter):
    """NAFEMS LE10, thick plate under pressure: thickness 0.6 (z in [-0.3, 0.3]), uniform
    normal pressure 1 MPa on the top face z = 0.3; ux = 0 on x = 0, uy = 0 on y = 0,
    ux = uy = 0 on the outer curved face, uz = 0 on the line of the outer face at z = 0.
    Target: syy at D = (2, 0, 0.3) = -5.38 MPa (the single .frd node at D).
    Level n = n elements through the thickness, 2n radially, 3n around the quarter (linear
    levels are even, so the outer face has a node line at z = 0; quadratic elements have
    midside nodes there).
    """

    name = "nafems_le10"
    quantities = {"syy_at_D": "stress"}
    T, Z0 = 0.6, -0.3
    TARGET = -5.38
    PRESSURE = 1.0

    def divisions(self, level):
        return (2 * level, 3 * level, level)

    def h(self, level):
        return 0.6 / level

    def case(self, kind, level):
        m = self.mesh(kind, level)
        outer = set(m.nodes_where(self.on_outer))
        constraints = [
            (n, 1, 1) for n in m.nodes_where(lambda x, y, z: _close(x, 0)) if n not in outer
        ]
        constraints += [
            (n, 2, 2) for n in m.nodes_where(lambda x, y, z: _close(y, 0)) if n not in outer
        ]
        constraints += [(n, 1, 2) for n in outer]
        constraints += [(n, 3, 3) for n in outer if _close(m.nodes[n][2], 0)]
        dload = [
            f"{f.element},P{f.number},{self.PRESSURE:.12g}"
            for f in m.faces_where(lambda x, y, z: _close(z, 0.3))
        ]
        d = [m.node_at((2.0, 0.0, 0.3))]
        return self._deck(kind, level, m, "NAFEMS LE10 thick plate", sorted(constraints), dload, d)


class NafemsR0031_1(Benchmark):
    """NAFEMS R0031/1, laminated strip under three-point bending, meshed with solids.

    Strip 50 x 10 x 1 mm (x, y, z; z = 0 at the bottom), simply supported on the lines x = 10
    and x = 40 of the bottom face, line load 10 N/mm in -z on the line x = 25 of the top face
    across the full width (100 N). Seven plies from the bottom, 0 / 90 / 0 / 90 / 0 / 90 / 0,
    each 0.1 mm thick except the middle 90 degree ply of 0.4 mm. One material (MPa):
    E1 = 100000, E2 = E3 = 5000, nu12 = 0.4, nu13 = nu23 = 0.3, G12 = 3000, G13 = G23 = 2000,
    with the fibre (axis 1) along x in a 0 degree ply and along y in a 90 degree ply.
    Targets: sxx = 683.9 MPa at E = (25, 5, 0), szx = -4.1 MPa at D = (25, 5, 0.1) on the
    interface of plies 1 and 2, uz = -1.06 mm at E.

    Source of the problem data and the targets: the Abaqus 2016 Benchmarks Guide, section
    4.9.1 "R0031(1): Laminated strip under three-point bending", and the SOLVIA Verification
    Manual v99.0, example A89. E3 and nu13 are stated in the Abaqus guide only. The origin of
    the test, NAFEMS report R0031 (Composite Benchmarks, Hardy), was not available to check
    against.

    The targets reproduce from compound-beam theory (683.89 MPa, -4.103 MPa and 1.063 mm
    with a shear term), so they are values of a 1D laminate and not of the 3D problem solved
    here. That origin is inferred from this check and is not quoted from a source. The
    criterion is therefore the finest mesh within 5%; the rate is only reported.

    The shear stress is read at mid shear span, (17.5, 5, 0.1), instead of at D: D lies under
    the load line, where szx is zero by symmetry in 3D and the nodal value is an artefact of
    the mesh. Beam theory gives the same -4.1 anywhere between support and load. The .frd
    value of a node on the interface is the mean over both plies, which is right for szx
    because it is continuous there. All stresses are .frd nodal values in the global axes.

    Model: the quarter 0 <= x <= 25, 0 <= y <= 5 with ux = 0 on x = 25 and uy = 0 on y = 5;
    the edge y = 0 is free and the unloaded overhang 0 <= x <= 10 is meshed. uz = 0 on the
    node line x = 10 of the bottom face; the load is a *CLOAD on the node line x = 25 of the
    top face with the consistent weights of the element edges (5 N/mm on the quarter, 25 N).
    Level n = 10n x n x 10n cells, so every layer is 0.1/n thick: n elements through a thin
    ply, 4n through the middle one.
    """

    name = "nafems_r0031_1"
    quantities = {"sxx_e": "stress", "szx_shear_span": "stress", "uz_e": "displacement"}
    finest_limit = 0.05
    rate_criterion = False
    LENGTH, WIDTH, THICKNESS = 25.0, 5.0, 1.0  # of the quarter model
    X_SUPPORT, X_SHEAR = 10.0, 17.5
    PLY = 0.1  # thickness of a thin ply; the middle ply spans slabs 3 to 6
    SLABS_0 = {0, 2, 7, 9}  # the 0.1 mm slabs, counted from the bottom, with the fibre along x
    LINE_LOAD = 5.0  # N/mm on the quarter model: half of 10 N/mm, on the symmetry plane

    def levels(self, kind):
        return [1, 2, 4] if kind in meshing.QUADRATIC else [2, 4, 8]

    def exact(self):
        return {"sxx_e": 683.9, "szx_shear_span": -4.1, "uz_e": -1.06}

    def case(self, kind, level):
        L, W, T = self.LENGTH, self.WIDTH, self.THICKNESS
        m = meshing.block(kind, (10 * level, level, 10 * level), (L, W, T))
        plies = {"PLY0": [], "PLY90": []}
        for number, element in enumerate(m.elements, 1):
            z = sum(m.nodes[n][2] for n in element) / len(element)
            plies["PLY0" if int(z / self.PLY) in self.SLABS_0 else "PLY90"].append(number)
        support = m.nodes_where(lambda x, y, z: _close(x, self.X_SUPPORT) and _close(z, 0))
        loaded = sorted(
            m.nodes_where(lambda x, y, z: _close(x, L) and _close(z, T)),
            key=lambda n: m.nodes[n][1],
        )
        weights = line_weights([m.nodes[n][1] for n in loaded], kind in meshing.QUADRATIC)
        e = m.node_at((L, W, 0.0))
        shear = m.node_at((self.X_SHEAR, W, self.PLY))

        lines = [f"** NAFEMS R0031/1 laminated strip, {kind}, level {level}"]
        lines += m.inp_lines()
        for name, elements in plies.items():
            lines += [f"*ELSET,ELSET={name}"] + meshing.id_lines(elements)
        lines += _nset("E", [e])
        lines += [
            "*MATERIAL,NAME=PLY",
            "*ELASTIC,TYPE=ENGINEERING CONSTANTS",
            "100000,5000,5000,0.4,0.3,0.3,3000,2000,",
            "2000",
            "*ORIENTATION,NAME=FIBRE_X",
            "1,0,0,0,1,0",
            "*ORIENTATION,NAME=FIBRE_Y",
            "0,1,0,-1,0,0",
            "*SOLID SECTION,ELSET=PLY0,MATERIAL=PLY,ORIENTATION=FIBRE_X",
            "*SOLID SECTION,ELSET=PLY90,MATERIAL=PLY,ORIENTATION=FIBRE_Y",
            "*STEP",
            "*STATIC",
            "*BOUNDARY",
        ]
        lines += [f"{n},1,1,0." for n in m.nodes_where(lambda x, y, z: _close(x, L))]
        lines += [f"{n},2,2,0." for n in m.nodes_where(lambda x, y, z: _close(y, W))]
        lines += [f"{n},3,3,0." for n in support]
        lines.append("*CLOAD")
        lines += [f"{n},3,{-self.LINE_LOAD * w:.12g}" for n, w in zip(loaded, weights, strict=True)]
        lines += ["*NODE PRINT,NSET=E", "U", "*NODE FILE", "U", "*EL FILE", "S", "*END STEP", ""]
        return Case(
            self.name,
            kind,
            level,
            self.PLY / level,
            m.dof,
            "\n".join(lines),
            {"E": e, "shear": shear},
        )

    def extract(self, case, dat, frd):
        stress = outputs.frd_field(frd, "STRESS")
        displacement = outputs.dat_block(dat, "displacements (vx,vy,vz) for set E")
        return {
            "sxx_e": stress[case.probes["E"]][0],
            "szx_shear_span": stress[case.probes["shear"]][5],
            "uz_e": displacement.rows[0][2],
        }


BENCHMARKS = {
    b.name: b
    for b in (
        Cantilever(),
        CantileverSections(),
        ConcentricCylinders(),
        ConcentricCylindersOuterSlave(),
        CoupledCantilever(),
        CouplingEndMoment(),
        DistributingEndMoment(),
        ElasticaCantilever(),
        GravityBar(),
        Hertz(),
        InflatedCylinder(),
        Kirsch(),
        Lame(),
        LameSphere(),
        MeanRotationBending(),
        LimitedBar(),
        LinkedBar(),
        MeanRotationRoll(),
        NafemsLE1(),
        NafemsLE10(),
        NafemsR0031_1(),
        RigidEndMoment(),
        RigidEndRoll(),
        RotatingBar(),
        RotatingDisk(),
        TiedCylinders(),
        Torsion(),
    )
}
