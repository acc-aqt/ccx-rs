"""Generate the hand-written contact decks tests/decks/contact_*.inp (#143): two blocks, the
upper one resting on the lower one, joined by a surface-to-surface contact pair, or by a
node-to-surface pair in the decks contact_n2s_* (#149). Every deck asks for contact output
(#145), with the variable names and parameters spread over the decks.
The contact_tied decks (#146) tie the blocks and shear them; the contact_friction_* decks
(#150) and the contact_n2s_friction_* decks (#151) have friction; the contact_change_* decks
(#152) change the interaction in a step.

Usage: python3 scripts/gen_contact_decks.py tests/decks   (then scripts/regenerate_references.py)
"""

import itertools
import sys
from pathlib import Path

# Corner nodes of the faces and edges of each element shape, 1-based, in ccx's order.
FACES = {
    "hex": [(1, 2, 3, 4), (5, 6, 7, 8), (1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (4, 1, 5, 8)],
    "tet": [(1, 2, 3), (1, 2, 4), (2, 3, 4), (1, 3, 4)],
    "wedge": [(1, 2, 3), (4, 5, 6), (1, 2, 5, 4), (2, 3, 6, 5), (3, 1, 4, 6)],
}
EDGES = {
    "hex": [
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 1),
        (5, 6),
        (6, 7),
        (7, 8),
        (8, 5),
        (1, 5),
        (2, 6),
        (3, 7),
        (4, 8),
    ],
    "tet": [(1, 2), (2, 3), (3, 1), (1, 4), (2, 4), (3, 4)],
    "wedge": [(1, 2), (2, 3), (3, 1), (4, 5), (5, 6), (6, 4), (1, 4), (2, 5), (3, 6)],
}
KINDS = {
    "C3D8": ("hex", False),
    "C3D8R": ("hex", False),
    "C3D20": ("hex", True),
    "C3D20R": ("hex", True),
    "C3D4": ("tet", False),
    "C3D10": ("tet", True),
    "C3D6": ("wedge", False),
    "C3D15": ("wedge", True),
}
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
EVEN_PERMUTATIONS = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]

# The same plate on steeper and steeper pressure-overclosures, some with NLGEOM: the steeper,
# the harder the iterations find which part of the surface is in contact, and the more of
# ccx's rules for surface-to-surface contact that no suite deck exercises come into play
# (#148). In the stiff units every force is 1e9 times larger, beyond the residual force from
# which ccx lets an increment with contact diverge.
# Name, comment, and what differs from contact_partial_opening.
PLATE = "The plate of contact_partial_opening"
NLGEOM = {"step": "*STEP,NLGEOM"}
STIFF_UNITS = {**NLGEOM, "slope": "1.e15", "youngs": ("1.e12", "2.1e14")}
PLATE_DECKS = [
    (
        "contact_partial_opening",
        [
            "A thin C3D15 plate (slave, eight-node faces) on a soft C3D6 block (master,",
            "three-node faces), loaded near x = 0 only: the far end of the plate lifts off,",
            "so contact opens over part of the surface.",
        ],
        {},
    ),
    (
        "contact_tension_at_step_end",
        [
            f"{PLATE} on a ten times steeper pressure-overclosure:",
            "the step ends with contact elements in tension (pressure ratio -0.24), so ccx",
            "appends a zero-size increment.",
        ],
        {"slope": "1.e7"},
    ),
    (
        "contact_reattempt",
        [
            f"{PLATE} on a pressure-overclosure of 1e9: the increment",
            "and the zero-size increment ccx appends to it both reach 60 iterations and are",
            "reattempted at the same size with the contact stiffness divided by 100, which is",
            "restored once the iterations converge.",
        ],
        {"slope": "1.e9"},
    ),
    (
        "contact_reattempt_nlgeom",
        [
            f"{PLATE} on a pressure-overclosure of 5e9, with NLGEOM:",
            "the first increment reaches 60 iterations twice. Its first reattempt keeps the",
            "size, its second halves it; both soften the contact.",
        ],
        {**NLGEOM, "slope": "5.e9"},
    ),
    (
        "contact_zero_size_increment_fails",
        [
            f"{PLATE} on a pressure-overclosure of 1e9, with NLGEOM:",
            "the increment converges, the zero-size increment ccx appends to it reaches 60",
            "iterations twice, and its second reattempt would be smaller than the minimum",
            "increment: ccx stops after writing the first increment.",
        ],
        {**NLGEOM, "slope": "1.e9"},
    ),
    (
        "contact_divergence",
        [
            f"{PLATE} with NLGEOM, in units in which the forces are",
            "1e9 times larger: the increment diverges with a residual force beyond 1e9, so ccx",
            "reattempts it at the same size with the contact stiffness divided by 100. That",
            "diverges too, and the second reattempt is a quarter of the size.",
        ],
        {**STIFF_UNITS, "pressure": "2.e10"},
    ),
    (
        "contact_divergence_fails",
        [
            "contact_divergence under 25 times the pressure: nine increments converge, the",
            "tenth diverges in each of its six attempts and ccx stops.",
        ],
        {**STIFF_UNITS, "pressure": "5.e11"},
    ),
]


class Block:
    """A box meshed with one element type. Nodes sit on a lattice with two steps per cell, so
    the midside nodes of the quadratic types are lattice points too."""

    def __init__(self, kind, origin, size, cells, first_node, first_element, wedge_axis="z"):
        self.kind = kind
        self.shape, self.quadratic = KINDS[kind]
        self.origin, self.size, self.cells = origin, size, cells
        self.first_element = first_element
        self.first_node = first_node
        self.ids = {}
        self.elements = []
        nx, ny, nz = cells
        for k, j, i in itertools.product(range(nz), range(ny), range(nx)):
            for corners in self.cell_elements((2 * i, 2 * j, 2 * k), wedge_axis):
                keys = list(corners)
                if self.quadratic:
                    for a, b in EDGES[self.shape]:
                        pair = zip(corners[a - 1], corners[b - 1], strict=True)
                        keys.append(tuple((p + q) // 2 for p, q in pair))
                number = first_element + len(self.elements)
                self.elements.append((number, [self.node(key) for key in keys], corners))

    def cell_elements(self, base, wedge_axis):
        def at(offset):
            return tuple(b + 2 * o for b, o in zip(base, offset, strict=True))

        if self.shape == "hex":
            yield [at(offset) for offset in HEX_CORNERS]
        elif self.shape == "tet":
            # Six tetrahedra per cell, each along one path from corner 000 to corner 111.
            for order in itertools.permutations(range(3)):
                offset = [0, 0, 0]
                path = [tuple(offset)]
                for axis in order:
                    offset[axis] = 1
                    path.append(tuple(offset))
                if order not in EVEN_PERMUTATIONS:
                    path[1], path[2] = path[2], path[1]
                yield [at(offset) for offset in path]
        else:
            # Two wedges per cell: triangles in the local (a, b) plane, extruded along c.
            def world(a, b, c):
                return (a, b, c) if wedge_axis == "z" else (b, c, a)

            for triangle in ([(0, 0), (1, 0), (1, 1)], [(0, 0), (1, 1), (0, 1)]):
                yield [at(world(a, b, c)) for c in (0, 1) for a, b in triangle]

    def node(self, key):
        if key not in self.ids:
            self.ids[key] = self.first_node + len(self.ids)
        return self.ids[key]

    def coords(self, key):
        steps = zip(self.origin, self.size, key, self.cells, strict=True)
        return [o + s * k / (2 * c) for o, s, k, c in steps]

    def nodes_where(self, predicate):
        return sorted(n for key, n in self.ids.items() if predicate(key))

    def faces_where(self, predicate):
        return [
            (number, face)
            for number, _, corners in self.elements
            for face, nodes in enumerate(FACES[self.shape], 1)
            if all(predicate(corners[n - 1]) for n in nodes)
        ]

    def top(self, key):
        return key[2] == 2 * self.cells[2]


def bottom(key):
    return key[2] == 0


def rows(items, per_line):
    items = [str(item) for item in items]
    return [",".join(items[i : i + per_line]) for i in range(0, len(items), per_line)]


def mesh(blocks):
    out = ["*NODE,NSET=NALL"]
    for block in blocks:
        for key, number in sorted(block.ids.items(), key=lambda item: item[1]):
            x, y, z = block.coords(key)
            out.append(f"{number},{x:.10g},{y:.10g},{z:.10g}")
    for block in blocks:
        out.append(f"*ELEMENT,TYPE={block.kind},ELSET=E{block.first_element}")
        for number, nodes, _ in block.elements:
            lines = rows([number, *nodes], 10)
            out.extend(line + "," for line in lines[:-1])
            out.append(lines[-1])
    out.append("*ELSET,ELSET=EALL")
    out.append(",".join(f"E{block.first_element}" for block in blocks))
    return out


def node_set(name, nodes):
    return [f"*NSET,NSET={name}", *rows(nodes, 8)]


def surface(name, faces):
    return [f"*SURFACE,NAME={name}", *(f"{element},S{face}" for element, face in faces)]


def deck(
    comment,
    lower,
    upper,
    slave="upper",
    slope="1.e7",
    step="*STEP",
    static=("*STATIC",),
    press=None,
    loaded=lambda key: True,
    pressure=None,
    youngs=("210000.", "210000."),
    contact_print=("*CONTACT PRINT,TOTALS=YES", "CDIS,CSTR,CELS"),
    contact_file=("*CONTACT FILE", "CDIS,CSTR"),
    el_file="S,E",
    behavior=None,
    held=("LOWBOT,3,3", "X0,1,1", "Y0,2,2"),
    moved=(),
    later_steps=(),
    pair="SURFACE TO SURFACE",
    slave_nodes=False,
):
    """Two blocks in contact. The lower one stands on z = 0; both are held on their planes
    x = 0 and y = 0 unless `held` says otherwise. `press` moves the top of the upper block
    down by that much, `moved` are further lines of the *BOUNDARY card of the step;
    `pressure` loads the top faces whose corners satisfy `loaded`. `behavior` are the cards
    of the surface interaction, a linear pressure-overclosure with `slope` by default.
    `contact_print` and `contact_file` are the lines of the contact output cards, `el_file`
    the outputs of *EL FILE,
    `later_steps` the lines of the steps after the first. `pair` is the TYPE= of the contact
    pair; with `slave_nodes` the slave surface is the nodes of the slave faces
    (*SURFACE, TYPE=NODE)."""
    upper_bottom = upper.faces_where(bottom)
    lower_top = lower.faces_where(lower.top)
    slave_faces, master_faces = (
        (upper_bottom, lower_top) if slave == "upper" else (lower_top, upper_bottom)
    )
    out = [f"** {line}" for line in comment]
    out += mesh([lower, upper])
    out += node_set("LOWBOT", lower.nodes_where(bottom))
    out += node_set("UPTOP", upper.nodes_where(upper.top))
    out += node_set("X0", [n for b in (lower, upper) for n in b.nodes_where(lambda k: k[0] == 0)])
    out += node_set("Y0", [n for b in (lower, upper) for n in b.nodes_where(lambda k: k[1] == 0)])
    out += ["*BOUNDARY", *held]
    for name, block, modulus in (("LOW", lower, youngs[0]), ("UP", upper, youngs[1])):
        out += [f"*MATERIAL,NAME={name}", "*ELASTIC", f"{modulus},0.3"]
        out += [f"*SOLID SECTION,ELSET=E{block.first_element},MATERIAL={name}"]
    if slave_nodes:
        block, side = (upper, bottom) if slave == "upper" else (lower, lower.top)
        out += ["*SURFACE,NAME=SLAVE,TYPE=NODE", *rows(block.nodes_where(side), 1)]
    else:
        out += surface("SLAVE", slave_faces)
    out += surface("MASTER", master_faces)
    out += ["*SURFACE INTERACTION,NAME=SI"]
    out += behavior or ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", slope]
    out += [f"*CONTACT PAIR,INTERACTION=SI,TYPE={pair}", "SLAVE,MASTER"]
    out += [step, *static]
    if press is not None:
        out += ["*BOUNDARY", f"UPTOP,3,3,{-press}"]
    if moved:
        out += ["*BOUNDARY", *moved]
    if pressure is not None:
        top_faces = upper.faces_where(lambda key: upper.top(key) and loaded(key))
        out += ["*DLOAD", *(f"{element},P{face},{pressure}" for element, face in top_faces)]
    out += ["*NODE PRINT,NSET=NALL", "U,RF", "*EL PRINT,ELSET=EALL", "S", *contact_print]
    out += ["*NODE FILE", "U,RF", "*EL FILE", el_file, *contact_file, "*END STEP"]
    out += later_steps
    return "\n".join(out) + "\n"


def friction_deck(
    comment,
    lower,
    upper,
    steps,
    step="*STEP",
    poisson="0.",
    friction="0.2,1.e5",
    node_to_surface=False,
    behavior=("*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", "1.e7,3."),
    pressure="100.",
    amplitude=None,
    surface_behavior="LINEAR",
    step_cards=None,
):
    """A block pressed onto a base by `pressure` on its top and moved along x at its top
    (#150). The base (master) is held at its bottom, the block (slave) in y at its top.
    `steps` are (lines of the *STATIC card, displacement of the top along x at the end of the
    step); the pressure is put on in the first one. With `node_to_surface` (#151) the pair
    is one, with the pressure-overclosure `behavior`, and the deck asks for no CF.
    `amplitude` are the data lines of an *AMPLITUDE that the displacement of the top follows
    in every step but the first. `surface_behavior` is the pressure-overclosure of a
    surface-to-surface pair; `step_cards` are further cards per step number (from 0), put
    after its *STATIC card (#152)."""
    out = [f"** {line}" for line in comment]
    out += mesh([lower, upper])
    out += node_set("LOWBOT", lower.nodes_where(bottom))
    out += node_set("UPTOP", upper.nodes_where(upper.top))
    out += ["*BOUNDARY", "LOWBOT,1,3", "UPTOP,1,2"]
    out += ["*MATERIAL,NAME=EL", "*ELASTIC", f"210000.,{poisson}"]
    out += ["*SOLID SECTION,ELSET=EALL,MATERIAL=EL"]
    out += surface("SLAVE", upper.faces_where(bottom))
    out += surface("MASTER", lower.faces_where(lower.top))
    out += ["*SURFACE INTERACTION,NAME=SI"]
    if node_to_surface:
        out += behavior
    else:
        out += [f"*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE={surface_behavior}", "1.e7"]
    out += ["*FRICTION", friction]
    pair = "NODE TO SURFACE" if node_to_surface else "SURFACE TO SURFACE"
    out += [f"*CONTACT PAIR,INTERACTION=SI,TYPE={pair}", "SLAVE,MASTER"]
    if amplitude:
        out += ["*AMPLITUDE,NAME=FORTHBACK", *amplitude]
    for number, (static, shift) in enumerate(steps):
        out += [step, *static, *(step_cards or {}).get(number, ())]
        if number == 0:
            top_faces = upper.faces_where(upper.top)
            out += ["*DLOAD", *(f"{element},P{face},{pressure}" for element, face in top_faces)]
            out += ["*NODE PRINT,NSET=UPTOP,TOTALS=ONLY", "RF"]
            out += ["*NODE PRINT,NSET=NALL", "U"]
            out += ["*EL PRINT,ELSET=EALL", "S"]
            if node_to_surface:
                out += ["*CONTACT PRINT,TOTALS=YES", "CDIS,CSTR,CELS"]
            else:
                out += ["*CONTACT PRINT", "CDIS,CSTR"]
                out += ["*CONTACT PRINT,SLAVE=SLAVE,MASTER=MASTER", "CF"]
            out += ["*NODE FILE", "U,RF", "*EL FILE", "S", "*CONTACT FILE", "CDIS,CSTR"]
        if shift is not None:
            followed = ",AMPLITUDE=FORTHBACK" if amplitude and number > 0 else ""
            out += [f"*BOUNDARY{followed}", f"UPTOP,1,1,{shift}"]
        out += ["*END STEP"]
    return "\n".join(out) + "\n"


# A block that sticks along the stick slope and then slides at the Coulomb limit (#155). The
# base is a little wider than the block, so the block stays on it while it slides. The stick
# slope is soft against the shear stiffness of the blocks, so the force at the top before
# sliding is all but the stick slope times the area times the displacement of the top. The
# top moves by 0.001 in step 1 and by 0.0009 in each of the ten increments of step 2; the
# block slides from 0.05 x 100 / (1000 x 1) = 0.005 on, in the fifth of them.
COULOMB_COMMENT = [
    "pressed onto a base by the pressure 100 (normal force 100) and its top is moved",
    "along x under displacement control: by 0.001 in step 1, then to 0.01 in ten equal",
    "increments. With the stick slope 1000 on the area 1 the force at the top rises by",
    "all but 1000 per unit displacement (the blocks are 200 times stiffer in shear) and",
    "stays at 0.05 x 100 = 5 once the block slides, beyond a displacement of 0.005.",
    "Poisson's ratio is zero, so nothing moves along y.",
]
COULOMB_STEPS = [(("*STATIC",), "1.e-3"), (("*STATIC,DIRECT", "0.1,1."), "1.e-2")]
COULOMB_FRICTION = "0.05,1.e3"


def coulomb_blocks():
    return (
        Block("C3D8", (-0.01, 0, 0), (1.02, 1, 0.5), (2, 2, 1), 1, 1),
        Block("C3D8", (0, 0, 0.5), (1, 1, 0.25), (3, 3, 1), 101, 101),
    )


def decks():
    yield (
        "contact_coulomb_block",
        friction_deck(
            ["A C3D8 block of 3x3 elements in surface-to-surface contact is", *COULOMB_COMMENT],
            *coulomb_blocks(),
            COULOMB_STEPS,
            friction=COULOMB_FRICTION,
        ),
    )
    yield (
        "contact_friction_block",
        friction_deck(
            [
                "A C3D8 block of 3x3 elements is pressed onto a base of 2x2 elements by the",
                "pressure 100 and its top is moved along x: by less than it takes to slide",
                "(steps 1 and 2), then far enough to slide at 0.2 times the normal force",
                "(step 3). Poisson's ratio is zero, so nothing moves along y. The top moves",
                "from step 1 on, so the moment of the contact forces is never round-off.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            [
                (("*STATIC",), "5.e-5"),
                (("*STATIC",), "1.5e-4"),
                (("*STATIC", "0.2,1."), "1.5e-3"),
            ],
        ),
    )
    yield (
        "contact_friction_nlgeom",
        friction_deck(
            [
                "A C3D10 block is pressed onto a C3D20 base by the pressure 100 and its top is",
                "moved along x until it slides, with NLGEOM and Poisson's ratio 0.3: the",
                "block also widens along y, so the slip turns from point to point.",
            ],
            Block("C3D20", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D10", (0, 0, 0.5), (1, 1, 0.5), (2, 2, 1), 201, 101),
            [(("*STATIC", "0.5,1."), None), (("*STATIC", "0.25,1."), "1.e-3")],
            step="*STEP,NLGEOM",
            poisson="0.3",
        ),
    )
    yield (
        "contact_change_friction",
        friction_deck(
            [
                "The block of contact_friction_block slides at 0.2 times the normal force",
                "(step 1); *CHANGE FRICTION raises the friction coefficient to 0.4 and the",
                "block is moved on until it slides again (step 2); a second *CHANGE FRICTION",
                "lowers it to 0.1 with a softer stick slope and the block is moved on (step",
                "3). *CONTROLS, PARAMETERS=LINE SEARCH narrows the line search factor to",
                "between 0.5 and 0.8 in step 1 and widens it to between 0.1 and 1.5 from",
                "step 2 on.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            [
                (("*STATIC", "0.25,1."), "1.5e-3"),
                (("*STATIC", "0.25,1."), "4.e-3"),
                (("*STATIC", "0.25,1."), "5.e-3"),
            ],
            step_cards={
                0: ("*CONTROLS,PARAMETERS=LINE SEARCH", ",0.5,0.8"),
                1: (
                    "*CONTROLS,PARAMETERS=LINE SEARCH",
                    "4,0.1,1.5,1.,1.",
                    "*CHANGE FRICTION,INTERACTION=SI",
                    "*FRICTION",
                    "0.4,1.e5",
                ),
                2: ("*CHANGE FRICTION,INTERACTION=SI", "*FRICTION", "0.3,1.e5", "0.1,5.e4"),
            },
        ),
    )
    yield (
        "contact_change_surface_behavior",
        friction_deck(
            [
                "The block of contact_friction_block is tied to the base and its top moved",
                "along x (step 1). *CHANGE SURFACE BEHAVIOR makes the pressure-overclosure",
                "linear, with the friction coefficient 0.2 of the interaction: the block",
                "slides back to where friction can hold it (step 2) and is moved on (step",
                "3). A second *CHANGE SURFACE BEHAVIOR ties the surfaces again where they",
                "are and the block is moved back to where it started (step 4).",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            [
                (("*STATIC", "0.5,1."), "1.5e-3"),
                (("*STATIC", "0.25,1."), None),
                (("*STATIC", "0.25,1."), "3.e-3"),
                (("*STATIC", "0.5,1."), "0."),
            ],
            surface_behavior="TIED",
            step_cards={
                1: (
                    "*CHANGE SURFACE BEHAVIOR,INTERACTION=SI",
                    "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR",
                    "1.e7",
                ),
                3: (
                    "*CHANGE SURFACE BEHAVIOR,INTERACTION=SI",
                    "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED",
                    "2.e7",
                ),
            },
        ),
    )
    yield (
        "contact_c3d8_matching",
        deck(
            [
                "Two C3D8 blocks with matching meshes, joined by a surface-to-surface contact",
                "pair; the top of the upper block is pressed down.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (2, 2, 1), 101, 101),
            press=0.01,
            contact_print=("*CONTACT PRINT", "CDIS,CSTR", "CELS"),
        ),
    )
    yield (
        "contact_c3d8_nonmatching",
        deck(
            [
                "Two C3D8 blocks with non-matching meshes (3x3 slave faces on 2x2 master",
                "faces) in surface-to-surface contact, under a pressure on the upper block.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            pressure="100.",
            contact_print=("*CONTACT PRINT,TOTALS=YES", "CDISP,CSTRESS,CELS"),
            contact_file=("*CONTACT FILE", "CDISP,CSTRESS"),
        ),
    )
    yield (
        "contact_c3d20_c3d10",
        deck(
            [
                "A C3D10 block (slave, six-node faces) on a C3D20 block (master, eight-node",
                "faces) in surface-to-surface contact, under a pressure on the upper block.",
            ],
            Block("C3D20", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D10", (0, 0, 0.5), (1, 1, 0.5), (2, 2, 1), 201, 101),
            pressure="100.",
            contact_print=(
                "*CONTACT PRINT",
                "CDIS,CSTRE",
                "*CONTACT PRINT,TOTALS=ONLY",
                "CELS,CSTR",
            ),
            contact_file=("*CONTACT FILE", "CSTRE"),
        ),
    )
    yield (
        "contact_nlgeom",
        deck(
            [
                "Surface-to-surface contact with NLGEOM over four increments: a C3D8 block is",
                "pressed into a softer, wider C3D20R block, whose top (the slave surface)",
                "slides under it.",
            ],
            Block("C3D20R", (0, 0, 0), (1.5, 1.5, 0.5), (3, 3, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 301, 101),
            slave="lower",
            step="*STEP,NLGEOM",
            static=("*STATIC", "0.25,1."),
            press=0.05,
            youngs=("2000.", "210000."),
        ),
    )
    yield (
        "contact_initial_penetration",
        deck(
            [
                "A C3D4 block (slave) that starts 0.002 inside a C3D8 block: ccx takes the",
                "initial penetration off over the step, here in two increments, while a",
                "pressure on the upper block grows.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D4", (0, 0, 0.498), (1, 1, 0.5), (2, 2, 1), 101, 101),
            static=("*STATIC", "0.5,1."),
            pressure="100.",
            contact_file=("*CONTACT FILE", "CDIS"),
        ),
    )
    for name, comment, changes in PLATE_DECKS:
        plate = {
            "slope": "1.e6",
            "pressure": "20.",
            "loaded": lambda key: key[0] <= 2,
            "youngs": ("1000.", "210000."),
        }
        yield (
            name,
            deck(
                comment,
                Block("C3D6", (0, 0, 0), (4, 0.5, 1), (8, 1, 2), 1, 1),
                Block("C3D15", (0, 0, 1), (4, 0.5, 0.1), (8, 1, 1), 101, 101, wedge_axis="y"),
                **{**plate, **changes},
            ),
        )
    yield (
        "contact_output_frequency",
        deck(
            [
                "The deck contact_nlgeom with FREQUENCY= on both contact output cards. The last",
                "one read sets the output frequency of the job: of the four increments the",
                "third and the last are written, to the .dat and to the .frd file.",
            ],
            Block("C3D20R", (0, 0, 0), (1.5, 1.5, 0.5), (3, 3, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 301, 101),
            slave="lower",
            step="*STEP,NLGEOM",
            static=("*STATIC", "0.25,1."),
            press=0.05,
            youngs=("2000.", "210000."),
            contact_print=("*CONTACT PRINT,TOTALS=YES,FREQUENCY=2", "CDIS,CSTR,CELS"),
            contact_file=("*CONTACT FILE,FREQUENCY=3", "CDIS,CSTR"),
        ),
    )
    tied = [
        "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED",
        "1.e7",
        "*FRICTION",
        "1.e30,2.e6",
    ]
    yield (
        "contact_tied",
        deck(
            [
                "Two C3D8 blocks with non-matching meshes, tied (PRESSURE-OVERCLOSURE=TIED",
                "with the stick slope of *FRICTION): the top of the upper block is sheared",
                "and lifted in four increments, then sheared back and across in a second",
                "step of two. The slave integration points lie elsewhere in every increment.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            behavior=tied,
            held=("LOWBOT,1,3",),
            static=("*STATIC", "0.25,1."),
            moved=("UPTOP,1,1,0.01", "UPTOP,2,2,0.", "UPTOP,3,3,0.002"),
            later_steps=(
                "*STEP",
                "*STATIC",
                "0.5,1.",
                "*BOUNDARY",
                "UPTOP,1,1,-0.004",
                "UPTOP,2,2,0.006",
                "*END STEP",
            ),
        ),
    )
    yield (
        "contact_tied_nlgeom",
        deck(
            [
                "A C3D10 block tied to a softer C3D20 block (the slave) and sheared far",
                "enough under NLGEOM for the interface to turn: the tangential displacement",
                "of a contact point adds up from increments with different normals.",
            ],
            Block("C3D20", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D10", (0, 0, 0.5), (1, 1, 0.5), (2, 2, 1), 201, 101),
            slave="lower",
            behavior=tied,
            held=("LOWBOT,1,3",),
            step="*STEP,NLGEOM",
            static=("*STATIC", "0.25,1."),
            moved=("UPTOP,1,1,0.15", "UPTOP,2,2,0.05", "UPTOP,3,3,-0.02"),
            youngs=("20000.", "210000."),
            contact_print=("*CONTACT PRINT", "CDIS,CSTR"),
        ),
    )
    yield from reattempt_decks()
    yield from node_to_surface_decks()


def reattempt_decks():
    """Decks that force the rules of a reattempt with friction, with a tied pair and after
    contact elements that come and go."""
    plate = {
        "lower": Block("C3D6", (0, 0, 0), (4, 0.5, 1), (8, 1, 2), 1, 1),
        "upper": Block("C3D15", (0, 0, 1), (4, 0.5, 0.1), (8, 1, 1), 101, 101, wedge_axis="y"),
        **NLGEOM,
        "youngs": STIFF_UNITS["youngs"],
        "loaded": lambda key: key[0] <= 2,
    }
    top = plate["upper"]
    far_end = top.faces_where(lambda key: top.top(key) and key[0] >= 12)
    yield (
        "contact_friction_reattempt",
        deck(
            [
                f"{PLATE} with NLGEOM and friction, in units in which the",
                "forces are 1e9 times larger. Step 1 loads the plate near x = 0; step 2 moves",
                "the load to its far end. The first increment of step 2 diverges three times",
                "and the seventh once: ccx reattempts them with the contact stiffness and the",
                "stick slope divided by 100, and the contact points that had a contact element",
                "at the end of the last increment keep one whatever their clearance.",
            ],
            **plate,
            pressure="2.e9",
            behavior=[
                "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR",
                STIFF_UNITS["slope"],
                "*FRICTION",
                "0.2,1.e14",
            ],
            later_steps=(
                "*STEP,NLGEOM",
                "*STATIC",
                "*DLOAD,OP=NEW",
                *(f"{element},P{face},2.e10" for element, face in far_end),
                "*END STEP",
            ),
        ),
    )
    yield (
        "contact_tied_reattempt_fails",
        deck(
            [
                f"{PLATE}, tied, with NLGEOM, in units in which the forces",
                "are 1e9 times larger, under a pressure near the Young's modulus of the block:",
                "the first and the third increment diverge and ccx reattempts them with the",
                "contact stiffness and the stick slope of the tied pair divided by 100. The",
                "third increment diverges in each of its six attempts and ccx stops.",
            ],
            **plate,
            pressure="7.e11",
            behavior=[
                "*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=TIED",
                STIFF_UNITS["slope"],
                "*FRICTION",
                "1.e30,1.e14",
            ],
        ),
    )
    yield (
        "contact_repetitive_pattern",
        deck(
            [
                "A stiff C3D8 punch pressed 0.42 into a soft C3D20R block under NLGEOM with a",
                "slope of 1e13. The first attempt of increment 1 diverges with a residual force",
                "beyond 1e9. In the second, on the softened contact, contact elements come and",
                "go with the same residuals: ccx lets it diverge for that repetitive pattern,",
                "with a residual force of 7e5. *EL FILE asks for E only: the punch is nearly",
                "stress-free and the stress error estimate of its elements is round-off.",
            ],
            Block("C3D20R", (0, 0, 0), (1.5, 1.5, 0.5), (3, 3, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 301, 101),
            slave="lower",
            step="*STEP,NLGEOM",
            static=("*STATIC", "1.,1."),
            press=0.42,
            youngs=("2.e9", "2.1e11"),
            slope="1.e13",
            el_file="E",
        ),
    )


def node_to_surface_friction_decks():
    """The decks of node-to-surface contact with friction (#151)."""
    yield (
        "contact_n2s_coulomb_block",
        friction_deck(
            ["A C3D8 block of 3x3 elements on a node-to-surface pair is", *COULOMB_COMMENT],
            *coulomb_blocks(),
            COULOMB_STEPS,
            friction=COULOMB_FRICTION,
            node_to_surface=True,
        ),
    )
    yield (
        "contact_n2s_friction_block",
        friction_deck(
            [
                "The deck contact_friction_block with a node-to-surface pair: the block sticks",
                "(steps 1 and 2) and slides (step 3). Slave nodes at the far edge lift off",
                "while it slides.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            [
                (("*STATIC",), "5.e-5"),
                (("*STATIC",), "1.5e-4"),
                (("*STATIC", "0.2,1."), "1.5e-3"),
            ],
            node_to_surface=True,
        ),
    )
    yield (
        "contact_n2s_friction_back",
        friction_deck(
            [
                "The block of contact_n2s_friction_block, pressed on in step 1 and in step 2",
                "moved forth until it slides and back again, along an amplitude: its slave",
                "nodes stick again when the top turns round and then slide the other way,",
                "in ten increments of the same size.",
                "The top turns round within a step: an increment that starts a step from a",
                "sliding state has its first tangent decided by round-off.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 101, 101),
            [(("*STATIC",), "5.e-5"), (("*STATIC,DIRECT", "0.1,1."), "1.")],
            node_to_surface=True,
            amplitude=("0.,5.e-5,0.4,8.e-4,1.,-7.e-4",),
        ),
    )
    yield (
        "contact_n2s_friction_nlgeom",
        friction_deck(
            [
                "The deck contact_friction_nlgeom with a node-to-surface pair and an",
                "exponential pressure-overclosure: the nodes of the six-node slave faces slide",
                "on eight-node master faces, and the slip turns from node to node.",
            ],
            Block("C3D20", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D10", (0, 0, 0.5), (1, 1, 0.5), (2, 2, 1), 201, 101),
            [(("*STATIC", "0.5,1."), None), (("*STATIC", "0.25,1."), "1.e-3")],
            step="*STEP,NLGEOM",
            poisson="0.3",
            node_to_surface=True,
            behavior=("*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=EXPONENTIAL", "1.e-3,1."),
        ),
    )


def node_to_surface_decks():
    """The decks of node-to-surface contact (#149)."""
    yield from node_to_surface_friction_decks()
    node_to_surface = {"pair": "NODE TO SURFACE"}
    linear = ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", "1.e7,3."]
    exponential = ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=EXPONENTIAL", "0.01,1."]
    plate = {
        "pressure": "20.",
        "loaded": lambda key: key[0] <= 2,
        "youngs": ("1000.", "210000."),
        **node_to_surface,
    }
    plates = [
        (
            "contact_n2s_partial_opening",
            [
                f"{PLATE} with a node-to-surface pair: the slave nodes",
                "at the far end of the plate lift off and lose their contact elements, so the",
                "rows of the contact output are not those of all slave nodes.",
            ],
            {"behavior": ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", "1.e6,1."]},
        ),
        (
            "contact_n2s_slow_convergence",
            [
                f"{PLATE} with a node-to-surface pair on a",
                "pressure-overclosure of 1e8, with NLGEOM: increments 9 and 11 need more than",
                "ten iterations, so ccx makes the next increment three quarters of their size;",
                "increments 2 and 4 are cut back.",
            ],
            {
                **NLGEOM,
                "static": ("*STATIC", "0.25,1."),
                "behavior": ["*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR", "1.e8,1."],
            },
        ),
    ]
    for name, comment, changes in plates:
        yield (
            name,
            deck(
                comment,
                Block("C3D6", (0, 0, 0), (4, 0.5, 1), (8, 1, 2), 1, 1),
                Block("C3D15", (0, 0, 1), (4, 0.5, 0.1), (8, 1, 1), 101, 101, wedge_axis="y"),
                **{**plate, **changes},
            ),
        )
    yield (
        "contact_n2s_nodes_exponential",
        deck(
            [
                "A C3D20 block on a C3D8 block, joined by a node-to-surface pair whose slave",
                "surface is a surface of nodes, with an exponential pressure-overclosure. The",
                "midside nodes have no slave area and take theirs from the master face. The",
                "first increment is cut back and then needs 17 iterations.",
            ],
            Block("C3D8", (0, 0, 0), (1, 1, 0.5), (3, 3, 1), 1, 1),
            Block("C3D20", (0, 0, 0.5), (1, 1, 0.5), (2, 2, 1), 101, 101),
            **node_to_surface,
            slave_nodes=True,
            behavior=exponential,
            static=("*STATIC", "0.5,1."),
            pressure="100.",
        ),
    )
    yield (
        "contact_n2s_initial_penetration",
        deck(
            [
                "A C3D10 block (slave, six-node faces) that starts 0.002 inside a C3D20 block,",
                "joined by a node-to-surface pair: ccx takes the initial penetration off over",
                "the first increment only.",
            ],
            Block("C3D20", (0, 0, 0), (1, 1, 0.5), (2, 2, 1), 1, 1),
            Block("C3D10", (0, 0, 0.498), (1, 1, 0.5), (2, 2, 1), 201, 101),
            **node_to_surface,
            behavior=linear,
            static=("*STATIC", "0.5,1."),
            pressure="100.",
            contact_print=("*CONTACT PRINT", "CDIS,CSTR"),
        ),
    )
    sliding = {
        "behavior": linear,
        "slave": "lower",
        "step": "*STEP,NLGEOM",
        "static": ("*STATIC", "0.25,1."),
        "press": 0.05,
        "youngs": ("2000.", "210000."),
        **node_to_surface,
    }
    yield (
        "contact_n2s_nlgeom",
        deck(
            [
                "The deck contact_nlgeom with a node-to-surface pair: the nodes of the eight-node",
                "slave faces slide under the master faces above them.",
            ],
            Block("C3D20R", (0, 0, 0), (1.5, 1.5, 0.5), (3, 3, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 301, 101),
            **sliding,
            contact_print=("*CONTACT PRINT,TOTALS=ONLY", "CELS"),
        ),
    )
    yield (
        "contact_n2s_two_steps",
        deck(
            [
                "contact_n2s_nlgeom in two increments, then a second step that lifts the upper",
                "block most of the way and moves it sideways: slave nodes lose their contact",
                "elements, and ccx goes on printing the spring energies they had.",
            ],
            Block("C3D20R", (0, 0, 0), (1.5, 1.5, 0.5), (3, 3, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 301, 101),
            **{**sliding, "static": ("*STATIC", "0.5,1.")},
            later_steps=(
                "*STEP,NLGEOM",
                "*STATIC",
                "0.5,1.",
                "*BOUNDARY",
                "UPTOP,3,3,-0.01",
                "UPTOP,1,1,0.2",
                "*END STEP",
            ),
        ),
    )
    yield (
        "contact_n2s_cutbacks_fails",
        deck(
            [
                "contact_n2s_nlgeom with a slave surface of nodes: the first increment",
                "converges, the second diverges in each of its six attempts and ccx stops.",
            ],
            Block("C3D20R", (0, 0, 0), (1.5, 1.5, 0.5), (3, 3, 1), 1, 1),
            Block("C3D8", (0, 0, 0.5), (1, 1, 0.5), (3, 3, 1), 301, 101),
            **sliding,
            slave_nodes=True,
        ),
    )


def main():
    target = Path(sys.argv[1])
    for name, text in decks():
        (target / f"{name}.inp").write_text(text)


if __name__ == "__main__":
    main()
