"""Structured meshes for the ccx-rs element types, written as CalculiX input.

`block(kind, divisions, size)` meshes the box [origin, origin + size] with nx*ny*nz cells:
one hexahedron per cell (C3D8, C3D8I, C3D8R, C3D20, C3D20R), six Kuhn tetrahedra per cell (C3D4,
C3D10) or two wedges per cell extruded along z (C3D6, C3D15). Plane and shell elements take
nz = 1 and no size in z: one quadrilateral or two triangles per cell. Nodes live on a doubled
lattice (corner (i,j,k) has key (2i,2j,2k), a midside node the mean of its edge's keys), so
neighbouring cells share nodes without a lookup. An optional `mapping(xyz) -> xyz` bends the
block into another shape (it must preserve orientation); midside nodes are mapped too, so
quadratic edges follow the mapped geometry.
"""

import itertools
from dataclasses import dataclass, field

HEX_CORNERS = [
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
]
HEX20_EDGES = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
]
TET10_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
WEDGE15_EDGES = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]

# Faces in ccx numbering (S1..Sn), 0-based local nodes: corners in cyclic order, then the
# midside nodes of edges (c1,c2), (c2,c3), ... Copied from ifaceq/ifacet/ifacew.
HEX_FACES = [
    [3, 2, 1, 0, 10, 9, 8, 11],
    [4, 5, 6, 7, 12, 13, 14, 15],
    [0, 1, 5, 4, 8, 17, 12, 16],
    [1, 2, 6, 5, 9, 18, 13, 17],
    [2, 3, 7, 6, 10, 19, 14, 18],
    [3, 0, 4, 7, 11, 16, 15, 19],
]
TET_FACES = [[0, 2, 1, 6, 5, 4], [0, 1, 3, 4, 8, 7], [1, 2, 3, 5, 9, 8], [0, 3, 2, 7, 9, 6]]
WEDGE_FACES = [
    [0, 2, 1, 8, 7, 6],
    [3, 4, 5, 9, 10, 11],
    [0, 1, 4, 3, 6, 13, 9, 12],
    [1, 2, 5, 4, 7, 14, 10, 13],
    [3, 5, 2, 0, 11, 14, 8, 12],
]
# Edges of the plane elements, numbered as ccx's *DLOAD P1..Pn: corners, then the midside node.
QUAD_EDGES = [[0, 1, 4], [1, 2, 5], [2, 3, 6], [3, 0, 7]]
TRIANGLE_EDGES = [[0, 1, 3], [1, 2, 4], [2, 0, 5]]
FACES = {
    "hex": HEX_FACES,
    "tet": TET_FACES,
    "wedge": WEDGE_FACES,
    "quad": QUAD_EDGES,
    "triangle": TRIANGLE_EDGES,
}

FAMILY = {
    "C3D8": "hex",
    "C3D8I": "hex",
    "C3D8R": "hex",
    "C3D20": "hex",
    "C3D20R": "hex",
    "C3D4": "tet",
    "C3D10": "tet",
    "C3D6": "wedge",
    "C3D15": "wedge",
    "CAX4": "quad",
    "CAX4R": "quad",
    "CAX8": "quad",
    "CAX8R": "quad",
    "CAX3": "triangle",
    "CAX6": "triangle",
    "CPS4": "quad",
    "CPS4R": "quad",
    "CPS8": "quad",
    "CPS8R": "quad",
    "CPS3": "triangle",
    "CPS6": "triangle",
    "S4": "quad",
    "S4R": "quad",
    "S8": "quad",
    "S8R": "quad",
    "S3": "triangle",
    "S6": "triangle",
}
SHELL_TYPES = ["S4", "S4R", "S8", "S8R", "S3", "S6"]
BEAM_TYPES = ["B31", "B31R", "B32", "B32R"]
QUADRATIC = {"C3D20", "C3D20R", "C3D10", "C3D15", "CPS8", "CPS8R", "CPS6", "CAX8", "CAX8R", "CAX6"}
QUADRATIC |= {"S8", "S8R", "S6", "B32", "B32R"}
ELEMENT_TYPES = ["C3D8", "C3D8R", "C3D20", "C3D20R", "C3D4", "C3D10", "C3D6", "C3D15"]
# C3D8I differs from C3D8 in bending and on distorted cells: it runs in the locking cases.
LOCKING_TYPES = ["C3D8", "C3D8I", *ELEMENT_TYPES[1:]]
AXISYMMETRIC_TYPES = ["CAX4", "CAX4R", "CAX8", "CAX8R", "CAX3", "CAX6"]
PLANE_STRESS_TYPES = ["CPS4", "CPS4R", "CPS8", "CPS8R", "CPS3", "CPS6"]


@dataclass
class Face:
    element: int
    number: int  # ccx face number (S1..Sn)
    nodes: list  # corners in cyclic order, then midsides (see HEX_FACES)


@dataclass
class Mesh:
    kind: str
    nodes: dict = field(default_factory=dict)  # id -> (x, y, z)
    elements: list = field(default_factory=list)  # node-id lists; element id = index + 1

    @property
    def dof(self):
        if self.kind in SHELL_TYPES:
            return 6 * len(self.nodes)
        return (2 if FAMILY[self.kind] in ("quad", "triangle") else 3) * len(self.nodes)

    def nodes_where(self, predicate):
        return [n for n, xyz in self.nodes.items() if predicate(*xyz)]

    def node_at(self, point, tol=1e-9):
        hits = [
            n
            for n, xyz in self.nodes.items()
            if all(abs(a - b) <= tol for a, b in zip(xyz, point, strict=True))
        ]
        if len(hits) != 1:
            raise ValueError(f"expected one node at {point}, found {len(hits)}")
        return hits[0]

    def faces_where(self, predicate):
        """Element faces (edges of plane elements) whose nodes all satisfy predicate(x, y, z)."""
        table = FACES[FAMILY[self.kind]]
        quadratic = self.kind in QUADRATIC
        faces = []
        for e, element in enumerate(self.elements, 1):
            for number, local in enumerate(table, 1):
                corners = (len(local) + 1) // 2
                nodes = [element[i] for i in (local if quadratic else local[:corners])]
                if all(predicate(*self.nodes[n]) for n in nodes):
                    faces.append(Face(e, number, nodes))
        return faces

    def shell_faces(self):
        """The middle surface of each shell element as a face, for loads over its area."""
        return [Face(e, 1, nodes) for e, nodes in enumerate(self.elements, 1)]

    def inp_lines(self, elset="EALL", nset="NALL"):
        lines = [f"*NODE,NSET={nset}"]
        lines += [f"{n},{x:.12g},{y:.12g},{z:.12g}" for n, (x, y, z) in sorted(self.nodes.items())]
        lines.append(f"*ELEMENT,TYPE={self.kind},ELSET={elset}")
        for e, nodes in enumerate(self.elements, 1):
            fields = [e] + nodes
            for start in range(0, len(fields), 16):
                tail = "," if start + 16 < len(fields) else ""
                lines.append(",".join(map(str, fields[start : start + 16])) + tail)
        return lines


def join(first, second):
    """Both meshes as one, the second numbered after the first: (mesh, node offset, element
    offset) of the second (two bodies in contact). No nodes are merged."""
    if first.kind != second.kind:
        raise ValueError(f"cannot join {first.kind} and {second.kind} meshes")
    node_offset, element_offset = len(first.nodes), len(first.elements)
    mesh = Mesh(first.kind, dict(first.nodes), list(first.elements))
    mesh.nodes.update({n + node_offset: xyz for n, xyz in second.nodes.items()})
    mesh.elements += [[n + node_offset for n in element] for element in second.elements]
    return mesh, node_offset, element_offset


def id_lines(ids, per_line=16):
    ids = list(ids)
    return [",".join(map(str, ids[s : s + per_line])) for s in range(0, len(ids), per_line)]


def block(kind, divisions, size, origin=(0.0, 0.0, 0.0), mapping=None):
    if kind not in FAMILY:
        raise ValueError(f"unknown element type {kind}")
    nx, ny, nz = divisions
    family = FAMILY[kind]
    quadratic = kind in QUADRATIC
    cells = []
    for k, j, i in itertools.product(range(nz), range(ny), range(nx)):
        for corners, edges in CELL_SPLITS[family]:
            keys = [(2 * (i + a), 2 * (j + b), 2 * (k + c)) for a, b, c in corners]
            if quadratic:
                keys += [
                    tuple((p + q) // 2 for p, q in zip(keys[s], keys[t], strict=True))
                    for s, t in edges
                ]
            cells.append(keys)

    used = sorted({key for cell in cells for key in cell}, key=lambda q: (q[2], q[1], q[0]))
    ids = {key: n for n, key in enumerate(used, 1)}
    spacing = [s / (2 * d) for s, d in zip(size, divisions, strict=True)]
    mesh = Mesh(kind)
    for key, n in ids.items():
        xyz = tuple(o + q * h for o, q, h in zip(origin, key, spacing, strict=True))
        mesh.nodes[n] = tuple(mapping(xyz)) if mapping else xyz
    mesh.elements = [[ids[key] for key in cell] for cell in cells]
    return mesh


def _signed_volume(p):
    a, b, c = ([p[m][d] - p[0][d] for d in range(3)] for m in (1, 2, 3))
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )


def _kuhn_tets():
    tets = []
    for order in itertools.permutations(range(3)):
        at = [0, 0, 0]
        corners = [tuple(at)]
        for axis in order:
            at[axis] += 1
            corners.append(tuple(at))
        if _signed_volume(corners) < 0:
            corners[1], corners[2] = corners[2], corners[1]
        tets.append((corners, TET10_EDGES))
    return tets


def _wedges():
    out = []
    for tri in (((0, 0), (1, 0), (1, 1)), ((0, 0), (1, 1), (0, 1))):
        corners = [(a, b, 0) for a, b in tri] + [(a, b, 1) for a, b in tri]
        out.append((corners, WEDGE15_EDGES))
    return out


def _triangles():
    return [(corners[:3], WEDGE15_EDGES[:3]) for corners, _ in _wedges()]


CELL_SPLITS = {
    "hex": [(HEX_CORNERS, HEX20_EDGES)],
    "tet": _kuhn_tets(),
    "wedge": _wedges(),
    "quad": [(HEX_CORNERS[:4], HEX20_EDGES[:4])],
    "triangle": _triangles(),
}
