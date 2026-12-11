"""The Lame cylinder with axisymmetric elements (bench/benchmarks.py): mesh, load, quantities."""

import mesh as meshing
import outputs
import pytest
from benchmarks import BENCHMARKS

LAME = BENCHMARKS["lame_axisymmetric"]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def test_only_axisymmetric_elements_run_and_no_other_benchmark_runs_them():
    running = {name for name, b in BENCHMARKS.items() if "CAX8" in b.element_types}
    assert running == {LAME.name}
    assert LAME.element_types == meshing.AXISYMMETRIC_TYPES


def test_the_exact_values_are_those_of_the_solid_benchmark():
    assert LAME.exact() == BENCHMARKS["lame"].exact()


@pytest.mark.parametrize("kind", meshing.AXISYMMETRIC_TYPES)
def test_the_mesh_is_the_section_of_the_wall_with_the_pressure_on_its_bore(kind):
    case = LAME.case(kind, 4)
    nodes = {
        int(n): (float(x), float(y), float(z))
        for n, x, y, z in (line.split(",") for line in card(case.deck, "*NODE,NSET=NALL"))
    }
    xs, ys, zs = zip(*nodes.values(), strict=True)
    assert (min(xs), max(xs), min(ys), max(ys), {*zs}) == (1.0, 2.0, 0.0, 0.25, {0.0})
    assert {nodes[n][0] for n in case.probes["bore"]} == {1.0}
    assert len(case.probes["bore"]) == (3 if kind in meshing.QUADRATIC else 2)

    elements = [line.split(",") for line in card(case.deck, f"*ELEMENT,TYPE={kind},ELSET=EALL")]
    [[element, label, pressure]] = [line.split(",") for line in card(case.deck, "*DLOAD")]
    assert float(pressure) == 100.0
    corners = elements[int(element) - 1][1 : 1 + (3 if kind in ("CAX3", "CAX6") else 4)]
    edge = int(label[1:])
    for n in (corners[edge - 1], corners[edge % len(corners)]):
        assert nodes[int(n)][0] == 1.0


def test_the_stresses_at_the_bore_are_sxx_and_szz(monkeypatch):
    case = LAME.case("CAX4", 4)
    stress = {n: [-1.0, 2.0, 3.0, 4.0, 5.0, 6.0] for n in case.probes["bore"]}

    class Block:
        rows = [[0.5, 0.0, 0.0], [0.7, 0.0, 0.0]]

    monkeypatch.setattr(outputs, "dat_block", lambda *_: Block)
    monkeypatch.setattr(outputs, "frd_field", lambda *_: stress)
    assert LAME.extract(case, None, None) == {
        "bore_radial_displacement": pytest.approx(0.6),
        "bore_radial_stress": -1.0,
        "bore_hoop_stress": 3.0,
    }
