"""Accuracy gate of bench/outputs.py: compare() verdict and gate_ratio() margin."""

import math

from outputs import Block, compare, gate_ratio, iteration_table, read_dat, read_frd, read_sta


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


def test_a_stress_error_estimate_of_round_off_size_passes_and_a_real_one_is_gated():
    reference = [block("step 1 ERROR", [[4.62481e-11]])]
    actual = [block("step 1 ERROR", [[4.28989e-11]])]
    assert compare(actual, reference) is None
    assert gate_ratio(actual, reference) < 1.0
    assert compare(
        [block("step 1 STRESS", [[4.28989e-11]])], [block("step 1 STRESS", [[4.62481e-11]])]
    )
    assert compare([block("step 1 ERROR", [[1.00001]])], [block("step 1 ERROR", [[1.0]])])


def test_a_tolerance_decision_loosens_the_error_block_alone():
    # 5e-6 of the largest estimate: beyond the plain gate, within 1e-5.
    reference = [block("step 1 STRESS", [[100.0]]), block("step 1 ERROR", [[100.0]])]
    actual = [block("step 1 STRESS", [[100.0]]), block("step 1 ERROR", [[100.0005]])]
    assert "ERROR" in compare(actual, reference)
    assert compare(actual, reference, error_rel=1e-5) is None
    assert math.isclose(gate_ratio(actual, reference, error_rel=1e-5), 0.5, rel_tol=1e-3)
    stress = [block("step 1 STRESS", [[100.0005]]), block("step 1 ERROR", [[100.0]])]
    assert "STRESS" in compare(stress, reference, error_rel=1e-5)
    assert gate_ratio(stress, reference, error_rel=1e-5) > 1.0


def test_state_variables_are_gated_component_by_component():
    # A hardening stress of 100 next to a slip of 2e-4: 1e-6 of each, not of the largest.
    for title in (
        "step 1 SDV",
        "internal state variables (elem, integ.pnt.,values) for set EALL",
    ):
        reference = [block(title, [[100.0, 2.0e-4], [50.0, 1.0e-4]])]
        within = [block(title, [[100.0 + 5e-5, 2.0e-4 + 1e-10], [50.0, 1.0e-4]])]
        beyond = [block(title, [[100.0, 2.0e-4 + 1e-8], [50.0, 1.0e-4]])]
        assert compare(within, reference) is None
        assert gate_ratio(within, reference) <= 1.0
        assert "SDV" in compare(beyond, reference) or "state variables" in compare(
            beyond, reference
        )
        assert gate_ratio(beyond, reference) > 1.0
    # Any other block keeps one scale: the same difference passes in a stress block.
    stress = "step 1 STRESS"
    reference = [block(stress, [[100.0, 2.0e-4]])]
    assert compare([block(stress, [[100.0, 2.0e-4 + 1e-8]])], reference) is None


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


def test_the_integration_point_number_of_peeq_and_sdv_rows_is_an_id_not_a_value(tmp_path):
    text = (
        " equivalent plastic strain (elem, integ.pnt.,pe)for set EALL and time  0.1000000E+01\n\n"
        "         5   8  1.250000E-03\n\n"
        " internal state variables (elem, integ.pnt.,values) for set EALL and time  "
        "0.1000000E+01\n\n"
        "         5  27  1.250000E-03  2.000000E-04\n"
    )
    (tmp_path / "a.dat").write_text(text)
    peeq, sdv = read_dat(tmp_path / "a.dat")
    assert peeq.ids == [(5, 8)] and peeq.rows == [[1.25e-3]]
    assert sdv.ids == [(5, 27)] and sdv.rows == [[1.25e-3, 2e-4]]


def test_section_print_parts_are_blocks_named_after_their_surface(tmp_path):
    def section(surface, shear):
        return (
            f"\n\n\n statistics for surface set {surface} and time  0.1000000E+01\n\n"
            "   total surface force (fx,fy,fz) and moment about the origin(mx,my,mz)\n\n"
            "    1.298273E-11  8.999640E+00  3.023359E-12 -7.199727E+01  1.049432E-10"
            "  4.499820E+00\n\n"
            "   area, normal force (+ = tension), shear force (size), torque and bending moment"
            " (size)\n\n"
            f"    1.000000E+00  3.023359E-12  {shear}E+00 -1.844902E-11  1.799943E+01\n"
        )

    (tmp_path / "a.dat").write_text(
        "\n                        S T E P       1\n\n\n"
        "                                INCREMENT     1\n\n"
        + section("S1", "8.999640")
        + section("S2", "7.000000")
    )
    blocks = read_dat(tmp_path / "a.dat")
    area = "area, normal force (+ = tension), shear force (size), torque and bending moment (size)"
    titles = [b.title for b in blocks]
    assert f"statistics for surface set S1: {area}" in titles
    s2 = blocks[titles.index(f"statistics for surface set S2: {area}")]
    assert s2.ids == [()] and s2.rows[0][2] == 7.0


INCREMENT_1 = (
    "\n                        S T E P       1\n\n\n"
    "                                INCREMENT     1\n\n"
)


def test_contact_print_blocks_are_read_with_their_ids(tmp_path):
    # ccx 2.24 on the suite decks friction1 (CDIS) and contactenergy (CELS), trimmed.
    (tmp_path / "a.dat").write_text(
        INCREMENT_1
        + "\n relative contact displacement (slave node,normal,tang1,tang2) for all contact"
        " elements and time 0.1000000E+01\n\n"
        "       126 -1.363436E-05  4.791598E-05  4.788053E-05\n"
        "\n contact spring energy (slave element+face,energy) for all contact elements and"
        " time 0.1000000E+01\n\n"
        "         2          3  1.125006E-06\n"
        "         2          3  6.296991E-07\n"
        "\n total contact spring energy for time  0.1000000E+01\n\n"
        "        2.000010E-05\n"
    )
    cdis, cels, total = read_dat(tmp_path / "a.dat")
    assert cdis.title == (
        "relative contact displacement (slave node,normal,tang1,tang2) for all contact elements"
    )
    assert cdis.ids == [(126,)] and cdis.rows == [[-1.363436e-5, 4.791598e-5, 4.788053e-5]]
    assert cels.ids == [(2, 3), (2, 3)] and cels.rows == [[1.125006e-6], [6.296991e-7]]
    assert total.title == "total contact spring energy"
    assert total.ids == [()] and total.rows == [[2.000010e-5]]


def test_contact_force_statistics_parts_are_blocks_named_after_their_pair(tmp_path):
    # ccx 2.24 on the suite deck contact5.
    (tmp_path / "a.dat").write_text(
        INCREMENT_1 + "\n total force (fx,fy,fz) for set NFIX and time  0.1000000E+01\n\n"
        "        3.026943E-01  6.054093E-01  2.500000E+01\n"
        "\n\n statistics for slave set SSLAV, master set SMAST and time  0.1000000E+01\n\n"
        "   total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)\n\n"
        "    3.026943E-01  6.054093E-01  2.500000E+01  1.209191E+01 -1.229596E+01"
        "  1.513575E-01\n\n"
        "   center of gravity and mean normal\n\n"
        "    4.999820E-01  4.999640E-01  9.998468E-01  1.477360E-18  1.230919E-17"
        " -1.000000E+00\n\n"
        "   moment about the center of gravity(mx,my,mz)\n\n"
        "    1.981246E-01 -9.905948E-02  1.115596E-10\n\n"
        "   area,  normal force (+ = tension) and shear force (size)\n\n"
        "    2.500000E-01 -2.500000E+01  6.768635E-01\n"
    )
    blocks = read_dat(tmp_path / "a.dat")
    pair = "statistics for slave set SSLAV, master set SMAST"
    assert [b.title for b in blocks] == [
        "total force (fx,fy,fz) for set NFIX",
        pair,
        f"{pair}: total surface force (fx,fy,fz) and moment about the origin (mx,my,mz)",
        f"{pair}: center of gravity and mean normal",
        f"{pair}: moment about the center of gravity(mx,my,mz)",
        f"{pair}: area,  normal force (+ = tension) and shear force (size)",
    ]
    assert blocks[-1].ids == [()] and blocks[-1].rows == [[0.25, -25.0, 0.6768635]]


def test_the_frd_contact_block_gates_displacements_and_stresses_separately():
    # ccx 2.24 on the suite deck cubes: COPEN, CSLIP1, CSLIP2, CPRESS, CSHEAR1, CSHEAR2.
    title = "step 1 CONTACT"
    row = [-1.00327e-5, 1.60949e-5, 1.30036e-17, 100.327, 1.60949, 1.30040e-12]
    reference = [block(title, [row])]
    assert compare([block(title, [row])], reference) is None
    # A clearance of 1e-5 next to a pressure of 100: 1e-6 of the largest relative
    # displacement, not of the pressure.
    clearance = [block(title, [[-1.00427e-5, *row[1:]]])]
    assert "CONTACT" in compare(clearance, reference)
    assert gate_ratio(clearance, reference) > 1.0
    pressure = [block(title, [[*row[:3], 100.337, *row[4:]]])]
    assert "CONTACT" in compare(pressure, reference)
    # A shear stress of round-off size is gated against the largest stress.
    noise = [block(title, [[*row[:5], -2.71051e-13]])]
    assert compare(noise, reference) is None


STA_HEADER = (
    "SUMMARY OF JOB INFORMATION\n"
    "  STEP      INC     ATT  ITRS     TOT TIME     STEP TIME      INC TIME\n"
)
# ccx 2.24 on the suite deck beamp2rotate, first rows: a cutback in increment 1 of step 2.
STA_ROWS = [
    "     1          1     1     6  0.100000E+01  0.100000E+01  0.100000E+01\n",
    "     2          1     1U    8  0.100000E+01  0.000000E+00  0.100000E+01\n",
    "     2          1     2     7  0.150000E+01  0.500000E+00  0.500000E+00\n",
]


def write_sta(path, rows):
    path.write_text(STA_HEADER + "".join(rows))
    return read_sta(path)


def test_a_status_file_is_read_as_attempts_with_their_iterations(tmp_path):
    # (step, increment, attempt, converged, iterations)
    assert write_sta(tmp_path / "a.sta", STA_ROWS) == [
        (1, 1, 1, True, 6),
        (2, 1, 1, False, 8),
        (2, 1, 2, True, 7),
    ]


def test_the_iteration_table_marks_the_first_row_that_differs(tmp_path):
    reference = write_sta(tmp_path / "ref.sta", STA_ROWS)
    converged_at_once = "     2          1     1     5  0.200000E+01  0.100000E+01  0.100000E+01\n"
    actual = write_sta(tmp_path / "act.sta", [STA_ROWS[0], converged_at_once])
    lines = iteration_table(actual, reference).splitlines()
    marked = [line for line in lines if "first difference" in line]
    assert marked == ["     2     1   1     5 |    2     1   1U    8  <-- first difference"]
    assert "     1     1   1     6 |    1     1   1     6" in lines
    # ccx-rs has no third row
    assert lines[-1].split("|")[0].strip() == "-"


def test_the_iteration_table_says_when_all_rows_match(tmp_path):
    reference = write_sta(tmp_path / "ref.sta", STA_ROWS)
    table = iteration_table(reference, reference)
    assert "all 3 rows equal ccx 2.24's" in table
    assert "first difference" not in table


def test_linear_steps_have_no_iteration_table(tmp_path):
    linear = [
        "     1          1     1     1  0.100000E+01  0.100000E+01  0.100000E+01\n",
        "     2          1     1     1  0.200000E+01  0.100000E+01  0.100000E+01\n",
    ]
    attempts = write_sta(tmp_path / "a.sta", linear)
    assert iteration_table(attempts, attempts) is None
    assert iteration_table(attempts, attempts[:1]) is None


def test_frd_rows_of_more_than_six_components_continue_on_the_next_lines(tmp_path):
    # ccx 2.24 on the suite deck anipla2: node 2 of an SDV block with 20 components.
    (tmp_path / "a.frd").write_text(
        "    1PSTEP                         1           1           1\n"
        " -4  SDV        20    1\n"
        " -1         2 1.99992E-02-9.99960E-03-9.99960E-03 1.99992E-02 1.26036E-16 1.76327E-16\n"
        " -2          -5.60593E-17 1.99992E-02-9.99960E-03-9.99960E-03 1.99992E-02 1.26036E-16\n"
        " -2           1.76327E-16-5.60593E-17 0.00000E+00 0.00000E+00 0.00000E+00 0.00000E+00\n"
        " -2           0.00000E+00 0.00000E+00\n"
        " -3\n"
    )
    (block,) = read_frd(tmp_path / "a.frd")
    assert block.ids == [(2,)]
    assert len(block.rows[0]) == 20 and len(block.last_digit[0]) == 20
    assert block.rows[0][6] == -5.60593e-17 and block.rows[0][12] == 1.76327e-16
