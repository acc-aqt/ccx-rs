"""Accuracy gate of bench/outputs.py: compare() verdict and gate_ratio() margin."""

import math

from outputs import Block, compare, gate_ratio, read_dat


def block(title, rows):
    return Block(
        title,
        ids=[(i + 1,) for i in range(len(rows))],
        rows=rows,
        last_digit=[[0.0] * len(r) for r in rows],
    )


def test_gate_ratio_is_the_largest_difference_over_its_tolerance():
    reference = [block("displacements", [[1000.0, 0.0], [-500.0, 2.0]])]
    actual = [block("displacements", [[1000.0005, 0.0], [-500.0, 2.0]])]
    # tolerance = 1e-6 * 1000 + 1e-12; difference 5e-4 -> half the gate
    assert math.isclose(gate_ratio(actual, reference), 0.5, rel_tol=1e-6)
    assert compare(actual, reference) is None


def test_gate_ratio_takes_the_worst_block_and_exceeds_one_when_compare_fails():
    reference = [block("a", [[1.0]]), block("b", [[10.0]])]
    actual = [block("a", [[1.0]]), block("b", [[10.00003]])]
    assert math.isclose(gate_ratio(actual, reference), 3.0, rel_tol=1e-6)
    assert compare(actual, reference) is not None


def test_a_tolerance_decision_loosens_the_relative_part_of_the_gate():
    reference = [block("b", [[10.0]])]
    actual = [block("b", [[10.00003]])]
    assert math.isclose(gate_ratio(actual, reference, rel=1e-5), 0.3, rel_tol=1e-5)


def test_identical_outputs_have_ratio_zero_and_structural_differences_infinity():
    reference = [block("a", [[1.0, 2.0]])]
    assert gate_ratio(reference, reference) == 0.0
    assert gate_ratio([block("other", [[1.0, 2.0]])], reference) == math.inf
    assert gate_ratio([block("a", [[1.0, 2.0], [3.0, 4.0]])], reference) == math.inf


def test_one_unit_in_the_last_printed_digit_is_inside_the_gate():
    reference = [Block("step 1 DISP", ids=[(1,)], rows=[[1.23456]], last_digit=[[1e-5]])]
    actual = [Block("step 1 DISP", ids=[(1,)], rows=[[1.23457]], last_digit=[[1e-5]])]
    assert compare(actual, reference) is None
    assert gate_ratio(actual, reference) <= 1.0


def test_dat_rows_in_an_orientation_system_keep_the_orientation_name_as_structure(tmp_path):
    header = (
        " stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL and time  "
        "0.1000000E+01\n\n"
    )
    row = (
        "         1   1  3.377245E+02  4.357478E+01  4.682887E+01  2.124518E+01  1.357635E+01"
        " -5.322038E+00 {}\n"
    )
    (tmp_path / "a.dat").write_text(header + row.format("OR"))
    (tmp_path / "b.dat").write_text(header + row.format("OX"))
    a, b = read_dat(tmp_path / "a.dat"), read_dat(tmp_path / "b.dat")
    assert len(a) == 1 and a[0].ids == [(1, 1, "OR")]
    assert a[0].rows[0][0] == 337.7245
    assert gate_ratio(a, a) == 0.0
    assert gate_ratio(a, b) == math.inf
