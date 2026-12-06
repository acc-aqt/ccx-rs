"""The model picture of a benchmark deck: shaded mesh, BC nodes coloured by constrained DOFs and
load arrows, rendered off-screen with PyVista (no display needed).

The render plan parses the deck (*NODE, *ELEMENT, *NSET, *BOUNDARY, *CLOAD, *DLOAD, *DENSITY)
and lumps the loads to nodal forces, only for drawing them, never as solver input:
CLOAD as given; face pressure p as -p * area * outward normal shared equally among the face's
nodes; GRAV as rho * g * element volume shared equally among the element's nodes; CENTRIF as
rho * omega^2 * r at each node, pointing away from the axis. Only C3D8 is supported.
"""

from dataclasses import dataclass, field

import numpy as np

SUPPORTED_ELEMENTS = ("C3D8",)
HEX_NODES = 8
BC_LABELS = {
    frozenset({1}): "x",
    frozenset({2}): "y",
    frozenset({3}): "z",
    frozenset({1, 2, 3}): "xyz",
}
BC_COLOURS = {  # class -> (colour, legend text)
    "x": ("red", "fixed in x"),
    "y": ("green", "fixed in y"),
    "z": ("blue", "fixed in z"),
    "xyz": ("magenta", "fixed in x, y, z"),
    "other": ("#ff9900", "fixed in two directions"),
}
PRESSURE_FACES = {  # C3D8 face label -> local corner indices (CalculiX face numbering)
    "P1": (0, 1, 2, 3),
    "P2": (4, 5, 6, 7),
    "P3": (0, 1, 5, 4),
    "P4": (1, 2, 6, 5),
    "P5": (2, 3, 7, 6),
    "P6": (3, 0, 4, 7),
}


@dataclass
class Deck:
    nodes: dict = field(default_factory=dict)  # id -> np.array(x, y, z)
    elements: dict = field(default_factory=dict)  # id -> [node ids]
    element_type: str = ""
    nsets: dict = field(default_factory=dict)  # name -> [node ids]
    elsets: dict = field(default_factory=dict)  # name -> [element ids]
    boundary: dict = field(default_factory=dict)  # node -> set of constrained DOFs
    cloads: list = field(default_factory=list)  # (node or set, dof, value)
    dloads: list = field(default_factory=list)  # data lines split on commas
    density: float | None = None


@dataclass
class RenderPlan:
    points: dict  # node id -> np.array(x, y, z)
    loads: dict  # node id -> np.array(fx, fy, fz), lumped
    bc_classes: dict  # BC colour class (key of BC_COLOURS) -> [node ids]


def _cards(text):
    """(keyword line, [data lines]) in deck order."""
    cards = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("**"):
            continue
        if line.startswith("*"):
            cards.append((line, []))
        elif cards:
            cards[-1][1].append([f.strip() for f in line.split(",") if f.strip()])
    return cards


def _parameter(keyword_line, name):
    for part in keyword_line.split(",")[1:]:
        key, _, value = part.partition("=")
        if key.strip().upper() == name:
            return value.strip()
    return None


def parse_deck(text):
    deck = Deck()
    for keyword_line, data in _cards(text):
        keyword = keyword_line.split(",")[0].upper()
        if keyword == "*NODE":
            for row in data:
                deck.nodes[int(row[0])] = np.array([float(v) for v in row[1:4]])
        elif keyword == "*NSET":
            name = _parameter(keyword_line, "NSET").upper()
            deck.nsets.setdefault(name, []).extend(int(v) for row in data for v in row)
        elif keyword == "*BOUNDARY":
            for row in data:
                first = int(row[1])
                last = int(row[2]) if len(row) > 2 else first
                for n in _node_ids(deck, row[0]):
                    deck.boundary.setdefault(n, set()).update(range(first, last + 1))
        elif keyword == "*ELEMENT":
            _parse_elements(deck, keyword_line, data)
        elif keyword == "*DENSITY":
            deck.density = float(data[0][0])
        elif keyword == "*DLOAD":
            deck.dloads += data
        elif keyword == "*CLOAD":
            deck.cloads += [(row[0], int(row[1]), float(row[2])) for row in data]
    return deck


def _parse_elements(deck, keyword_line, data):
    element_type = _parameter(keyword_line, "TYPE").upper()
    if element_type not in SUPPORTED_ELEMENTS:
        raise ValueError(f"model picture: element type {element_type} is not supported (C3D8 only)")
    deck.element_type = element_type
    fields = [int(v) for row in data for v in row]
    ids = fields[:: 1 + HEX_NODES]
    for i, e in enumerate(ids):
        start = i * (1 + HEX_NODES) + 1
        deck.elements[e] = fields[start : start + HEX_NODES]
    elset = _parameter(keyword_line, "ELSET")
    if elset:
        deck.elsets.setdefault(elset.upper(), []).extend(ids)


def _element_ids(deck, target):
    return [int(target)] if target.isdigit() else deck.elsets[target.upper()]


def _hex_volume(corners):
    """Volume of a trilinear hex by 2x2x2 Gauss quadrature (exact for it)."""
    signs = np.array(
        [
            [-1, -1, -1],
            [1, -1, -1],
            [1, 1, -1],
            [-1, 1, -1],
            [-1, -1, 1],
            [1, -1, 1],
            [1, 1, 1],
            [-1, 1, 1],
        ],
        dtype=float,
    )
    g = 1 / np.sqrt(3)
    volume = 0.0
    for point in signs * g:
        terms = 1 + signs * point  # (8, 3): (1 + s_i xi), (1 + t_i eta), (1 + u_i zeta)
        derivatives = np.empty((8, 3))
        for k in range(3):
            others = [j for j in range(3) if j != k]
            derivatives[:, k] = signs[:, k] * terms[:, others[0]] * terms[:, others[1]] / 8
        volume += abs(np.linalg.det(derivatives.T @ corners))
    return volume


def _node_ids(deck, target):
    return [int(target)] if target.isdigit() else deck.nsets[target.upper()]


def lumped_loads(deck):
    loads = {}
    for target, dof, value in deck.cloads:
        for n in _node_ids(deck, target):
            force = np.zeros(3)
            force[dof - 1] = value
            _add(loads, n, force)
    for row in deck.dloads:
        kind = row[1].upper()
        if kind == "GRAV":
            _add_gravity(deck, loads, row)
        elif kind == "CENTRIF":
            _add_centrifugal(deck, loads, row)
        elif kind in PRESSURE_FACES:
            _add_pressure(deck, loads, int(row[0]), PRESSURE_FACES[kind], float(row[2]))
        else:
            raise ValueError(f"model picture: *DLOAD type {row[1]} is not supported")
    return loads


def _add(loads, node, force):
    loads[node] = loads.get(node, np.zeros(3)) + force


def _add_gravity(deck, loads, row):
    g = float(row[2])
    direction = np.array([float(v) for v in row[3:6]])
    acceleration = g * direction / np.linalg.norm(direction)
    for e in _element_ids(deck, row[0]):
        element = deck.elements[e]
        volume = _hex_volume(np.array([deck.nodes[n] for n in element]))
        share = deck.density * volume * acceleration / len(element)
        for n in element:
            _add(loads, n, share)


def _add_centrifugal(deck, loads, row):
    """rho * omega^2 * r at each node of the elements, away from the axis (a force density)."""
    omega2 = float(row[2])
    point = np.array([float(v) for v in row[3:6]])
    axis = np.array([float(v) for v in row[6:9]])
    axis = axis / np.linalg.norm(axis)
    nodes = {n for e in _element_ids(deck, row[0]) for n in deck.elements[e]}
    for n in sorted(nodes):
        offset = deck.nodes[n] - point
        radial = offset - np.dot(offset, axis) * axis
        _add(loads, n, deck.density * omega2 * radial)


def _add_pressure(deck, loads, element, face, pressure):
    """Pressure acts against the face's outward normal (positive pushes into the element)."""
    nodes = deck.elements[element]
    face_nodes = [nodes[i] for i in face]
    corners = np.array([deck.nodes[n] for n in face_nodes])
    area_normal = 0.5 * np.cross(corners[2] - corners[0], corners[3] - corners[1])
    centre = np.mean([deck.nodes[n] for n in nodes], axis=0)
    if np.dot(area_normal, corners.mean(axis=0) - centre) < 0:
        area_normal = -area_normal
    share = -pressure * area_normal / len(face_nodes)
    for n in face_nodes:
        _add(loads, n, share)


def bc_classes(deck):
    """{BC colour class: [node ids]}; constrained DOF combinations other than x, y, z or all
    three fall into "other"."""
    classes = {}
    for n, dofs in sorted(deck.boundary.items()):
        label = BC_LABELS.get(frozenset(dofs), "other")
        classes.setdefault(label, []).append(n)
    return classes


def render_plan(deck_text):
    deck = parse_deck(deck_text)
    return RenderPlan(deck.nodes, lumped_loads(deck), bc_classes(deck))
