"""The model picture of a benchmark deck: shaded mesh, BC nodes coloured by constrained DOFs and
load arrows, rendered off-screen with PyVista (no display needed).

The render plan parses the deck (*NODE, *ELEMENT, *NSET, *BOUNDARY, *EQUATION, *CLOAD, *DLOAD,
*DENSITY), marks the nodes of an *EQUATION as coupled without drawing its terms, and lumps the
loads to nodal forces, only for drawing them, never as solver input:
CLOAD as given; face pressure p as -p * area * outward normal shared equally among the face's
nodes; GRAV as rho * g * element volume shared equally among the element's nodes; CENTRIF as
rho * omega^2 * r at each node, pointing away from the axis. Only C3D8 is supported.
"""

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from mesh import HEX_FACES

SUPPORTED_ELEMENTS = ("C3D8",)
HEX_NODES = 8
PICTURE_SIZE = (1200, 800)  # px
SIDE_VIEW = (0.25, -0.45, 1.0)  # from where the "side" view looks at the model
ARROW_FRACTION = 0.15  # longest load arrow / model size
BC_LABELS = {
    frozenset({1}): "x",
    frozenset({2}): "y",
    frozenset({3}): "z",
    frozenset({1, 2}): "xy",
    frozenset({1, 3}): "xz",
    frozenset({2, 3}): "yz",
    frozenset({1, 2, 3}): "xyz",
}
BC_COLOURS = {  # class -> (colour, legend text)
    "x": ("red", "constrained in x"),
    "y": ("green", "constrained in y"),
    "z": ("blue", "constrained in z"),
    "xyz": ("magenta", "constrained in x, y, z"),
    "xy": ("#e6b800", "constrained in x, y"),
    "xz": ("#ff9900", "constrained in x, z"),
    "yz": ("#00b3b3", "constrained in y, z"),
}
EQUATION_COLOUR = ("#7b3fb5", "coupled by equation")
LOAD_COLOUR = "#222222"
STEP_COLOURS = ("#257de0", "#f47230", "#00b894")  # load arrows of the first three steps
# C3D8 face label -> local corners in cyclic order; _add_pressure orients the normal outward
PRESSURE_FACES = {f"P{i}": face[:4] for i, face in enumerate(HEX_FACES, 1)}


@dataclass
class Deck:
    nodes: dict = field(default_factory=dict)  # id -> np.array(x, y, z)
    elements: dict = field(default_factory=dict)  # id -> [node ids]
    element_type: str = ""
    nsets: dict = field(default_factory=dict)  # name -> [node ids]
    elsets: dict = field(default_factory=dict)  # name -> [element ids]
    boundary: dict = field(default_factory=dict)  # node -> set of constrained DOFs
    equation_nodes: list = field(default_factory=list)  # nodes of any *EQUATION term, sorted
    cloads: list = field(default_factory=list)  # (node or set, dof, value)
    # the *CLOAD cards with OP=NEW, each the whole load of its step: lists like cloads
    cload_steps: list = field(default_factory=list)
    dloads: list = field(default_factory=list)  # data lines split on commas
    density: float | None = None


@dataclass
class RenderPlan:
    points: dict  # node id -> np.array(x, y, z)
    loads: dict  # node id -> np.array(fx, fy, fz), lumped
    load_steps: list  # of a deck with a new *CLOAD in each of several steps: loads per step
    bc_classes: dict  # BC colour class (key of BC_COLOURS) -> [node ids]
    equation_nodes: list  # nodes coupled by an *EQUATION
    elements: dict  # element id -> [node ids] (C3D8)
    load_label: str  # legend text of the load arrows
    body_loads: bool  # GRAV or CENTRIF: arrows start at their nodes
    load_direction: np.ndarray | None  # unit direction shared by all loads, if any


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


def model_size(points):
    """Largest bounding-box extent of the points ({node id: np.array(x, y, z)})."""
    return float(np.ptp(np.array(list(points.values())), axis=0).max())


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
        elif keyword == "*EQUATION":
            deck.equation_nodes = sorted(set(deck.equation_nodes) | _equation_nodes(data))
        elif keyword == "*ELEMENT":
            _parse_elements(deck, keyword_line, data)
        elif keyword == "*DENSITY":
            deck.density = float(data[0][0])
        elif keyword == "*DLOAD":
            deck.dloads += data
        elif keyword == "*CLOAD":
            forces = [(row[0], int(row[1]), float(row[2])) for row in data]
            deck.cloads += forces
            if (_parameter(keyword_line, "OP") or "").upper() == "NEW":
                deck.cload_steps.append(forces)
    return deck


def _equation_nodes(data):
    """The nodes of the terms of an *EQUATION card: per equation a line with the number of
    terms, then that many (node, dof, coefficient) triples over one or more lines."""
    fields = [value for row in data for value in row]
    nodes = set()
    at = 0
    while at < len(fields):
        terms = int(fields[at])
        nodes.update(int(node) for node in fields[at + 1 : at + 1 + 3 * terms : 3])
        at += 1 + 3 * terms
    return nodes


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


def _lumped_cloads(deck, cloads):
    loads = {}
    for target, dof, value in cloads:
        for n in _node_ids(deck, target):
            force = np.zeros(3)
            force[dof - 1] = value
            _add(loads, n, force)
    return loads


def lumped_loads(deck):
    loads = _lumped_cloads(deck, deck.cloads)
    for row in deck.dloads:
        _dload_kind(row).add(deck, loads, row)
    return loads


def load_label(deck):
    """Legend text of the load arrows."""
    names = ["forces (CLOAD)"] if deck.cloads else []
    for row in deck.dloads:
        name = _dload_kind(row).name
        if name not in names:
            names.append(name)
    return ", ".join(names)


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


def _add_pressure(deck, loads, row):
    """Pressure acts against the face's outward normal (positive pushes into the element)."""
    nodes = deck.elements[int(row[0])]
    pressure = float(row[2])
    face_nodes = [nodes[i] for i in PRESSURE_FACES[row[1].upper()]]
    corners = np.array([deck.nodes[n] for n in face_nodes])
    area_normal = 0.5 * np.cross(corners[2] - corners[0], corners[3] - corners[1])
    centre = np.mean([deck.nodes[n] for n in nodes], axis=0)
    if np.dot(area_normal, corners.mean(axis=0) - centre) < 0:
        area_normal = -area_normal
    share = -pressure * area_normal / len(face_nodes)
    for n in face_nodes:
        _add(loads, n, share)


def bc_classes(deck):
    """{BC colour class: [node ids]}, one class per combination of constrained DOFs."""
    classes = {}
    for n, dofs in sorted(deck.boundary.items()):
        label = BC_LABELS.get(frozenset(dofs))
        if label is None:
            raise ValueError(
                f"model picture: node {n} is constrained in DOFs {sorted(dofs)}; "
                "only translations (DOFs 1-3) are supported"
            )
        classes.setdefault(label, []).append(n)
    return classes


AXIS_NAMES = {(1, 0, 0): "x", (0, 1, 0): "y", (0, 0, 1): "z"}


def _direction_words(vector):
    unit = np.round(np.asarray(vector) / np.linalg.norm(vector), 12)
    for axis, name in AXIS_NAMES.items():
        if np.allclose(unit, axis):
            return f"+{name}"
        if np.allclose(unit, -np.array(axis)):
            return f"-{name}"
    return "({:g}, {:g}, {:g})".format(*unit)


def _gravity_words(row):
    values = [float(v) for v in row[2:6]]
    return f"gravity {values[0]:g} along {_direction_words(values[1:4])}"


def _centrifugal_words(row):
    axis = _direction_words([float(v) for v in row[6:9]]).lstrip("+-")
    return f"rotation omega^2 = {float(row[2]):g} about the {axis} axis"


@dataclass(frozen=True)
class DloadKind:
    name: str  # legend text of its arrows
    add: Callable  # (deck, loads, data line) lumps the load into nodal forces
    words: Callable | None  # (data line) -> caption words; set only for body loads


DLOAD_KINDS = {  # *DLOAD type (all face pressures P1-P6 under "P") -> how it is drawn
    "GRAV": DloadKind("gravity", _add_gravity, _gravity_words),
    "CENTRIF": DloadKind("centrifugal", _add_centrifugal, _centrifugal_words),
    "P": DloadKind("pressure", _add_pressure, None),
}


def _dload_kind(row):
    kind = row[1].upper()
    key = "P" if kind in PRESSURE_FACES else kind
    if key not in DLOAD_KINDS:
        raise ValueError(f"model picture: *DLOAD type {row[1]} is not supported")
    return DLOAD_KINDS[key]


def caption(case):
    """One line describing a benchmark case's mesh and body loads, for the report."""
    deck = parse_deck(case.deck)
    words = [
        f"{deck.element_type}, level {case.level}, {len(deck.nodes)} nodes, "
        f"{len(deck.elements)} elements, {case.dof} DOF"
    ]
    words += [kind.words(row) for row in deck.dloads if (kind := _dload_kind(row)).words]
    return "; ".join(words)


def render_plan(deck_text):
    deck = parse_deck(deck_text)
    loads = lumped_loads(deck)
    several = len(deck.cload_steps) > 1
    return RenderPlan(
        points=deck.nodes,
        loads=loads,
        load_steps=[_lumped_cloads(deck, step) for step in deck.cload_steps] if several else [],
        bc_classes=bc_classes(deck),
        equation_nodes=deck.equation_nodes,
        elements=deck.elements,
        load_label=load_label(deck),
        body_loads=any(_dload_kind(row).words for row in deck.dloads),
        load_direction=None if several else _common_direction(loads.values()),
    )


def _common_direction(forces):
    """The unit direction shared by all non-zero forces, or None."""
    units = [f / np.linalg.norm(f) for f in forces if np.linalg.norm(f) > 0]
    if units and all(np.dot(u, units[0]) > 1 - 1e-9 for u in units):
        return units[0]
    return None


def render(plan, view, path, size=PICTURE_SIZE):
    """Writes the model picture PNG off-screen. view: "isometric", "xy" (looking along -z) or
    "side" (the plane (x, y) of a slender beam, turned a little so that loads along z show)."""
    import pyvista as pv

    ids = sorted(plan.points)
    index = {n: i for i, n in enumerate(ids)}
    points = np.array([plan.points[n] for n in ids])
    cells = np.array([[HEX_NODES] + [index[n] for n in nodes] for nodes in plan.elements.values()])
    grid = pv.UnstructuredGrid(
        cells.ravel(), np.full(len(cells), pv.CellType.HEXAHEDRON, dtype=np.uint8), points
    )
    plotter = pv.Plotter(off_screen=True, window_size=size)
    plotter.set_background("white")
    surface = grid.extract_surface(algorithm="dataset_surface")
    plotter.add_mesh(surface, color="#d9d9d9", show_edges=True, edge_color="#555555")
    for label, (colour, text) in BC_COLOURS.items():
        if label not in plan.bc_classes:
            continue
        plotter.add_points(
            points[[index[n] for n in plan.bc_classes[label]]],
            color=colour,
            point_size=12,
            render_points_as_spheres=True,
            label=text,
        )
    # a node that is also in a *BOUNDARY keeps the colour of its boundary class
    held = {n for nodes in plan.bc_classes.values() for n in nodes}
    coupled = [index[n] for n in plan.equation_nodes if n not in held]
    if coupled:
        plotter.add_points(
            points[coupled],
            color=EQUATION_COLOUR[0],
            point_size=12,
            render_points_as_spheres=True,
            label=EQUATION_COLOUR[1],
        )
    load_sets = [(plan.loads, LOAD_COLOUR, plan.load_label)]
    if plan.load_steps:
        load_sets = [
            (loads, colour, f"{plan.load_label}, step {step}")
            for step, (loads, colour) in enumerate(
                zip(plan.load_steps, STEP_COLOURS, strict=False), 1
            )
        ]
    drawn = 0
    for loads, colour, label in load_sets:
        tails, vectors = _arrows(plan, loads, grid, model_size(plan.points))
        if len(vectors):
            plotter.add_arrows(tails, vectors, color=colour, label=label)
            drawn += 1
    entries = len(plan.bc_classes) + (1 if coupled else 0) + drawn
    height = 0.05 * entries
    legend = plotter.add_legend(bcolor="white", face="circle", size=(0.25, height))
    legend.SetPosition(0.73, 0.98 - height)  # loc="upper right" puts the text off-screen
    plotter.add_axes(color="black")
    if view == "xy":
        plotter.view_xy()
        plotter.camera.zoom(1.1)
    elif view == "side":
        plotter.view_vector(SIDE_VIEW, viewup=(0, 1, 0))
        plotter.reset_camera()
        plotter.camera.zoom(1.45)
    elif plan.load_direction is None:
        plotter.view_isometric()
    else:  # isometric from above, with the uniform load pointing down the picture
        up = -plan.load_direction
        corner = np.ones(3)
        corner[np.abs(up) > 0.5] = np.sign(up[np.abs(up) > 0.5])
        plotter.view_vector(corner, viewup=up)
        plotter.reset_camera()
        plotter.camera.zoom(0.9)
    plotter.screenshot(str(path))
    plotter.close()


def _arrows(plan, loads, grid, size):
    """Arrow tails and vectors of `loads`, the longest 15% of the model size. Body load arrows start at
    their node; a surface load arrow that would point into the model ends at its node instead,
    so it stays visible."""
    nodes = [n for n, f in loads.items() if np.linalg.norm(f) > 0]
    if not nodes:
        return np.empty((0, 3)), np.empty((0, 3))
    forces = np.array([loads[n] for n in nodes])
    vectors = forces * (ARROW_FRACTION * size / np.linalg.norm(forces, axis=1).max())
    at_nodes = np.array([plan.points[n] for n in nodes])
    if plan.body_loads:
        return at_nodes, vectors
    probes = at_nodes + 0.01 * size * vectors / np.linalg.norm(vectors, axis=1)[:, None]
    inward = grid.find_containing_cell(probes) >= 0
    return np.where(inward[:, None], at_nodes - vectors, at_nodes), vectors
