//! Decks in tests/decks compared against stored ccx 2.24 output (tests/reference).

mod common;

#[test]
fn single_distorted_c3d8_with_point_load_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8_single_cload");
}

#[test]
fn single_distorted_c3d8r_with_point_load_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8r_single_cload");
}

#[test]
fn volume_and_energy_of_a_distorted_c3d8r_match_ccx() {
    common::assert_deck_matches_ccx("c3d8r_distorted_volume");
}

#[test]
fn c3d8r_pressure_on_warped_faces_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8r_pressure_surface");
}

#[test]
fn mixed_c3d8r_and_c3d8_mesh_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8r_mixed_gravity");
}

#[test]
fn c3d8r_orthotropic_hourglass_uses_global_d1111_like_ccx() {
    common::assert_deck_matches_ccx("c3d8r_ortho_orientation");
}

#[test]
fn c3d8_cantilever_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8_cantilever");
}

#[test]
fn node_and_element_sets_with_generate_and_set_references_match_ccx() {
    common::assert_deck_matches_ccx("parser_sets");
}

#[test]
fn nested_includes_match_ccx() {
    common::assert_deck_matches_ccx("parser_include");
}

#[test]
fn ccx_syntax_conventions_and_whitelisted_keywords_match_ccx() {
    common::assert_deck_matches_ccx("parser_syntax");
}

#[test]
fn c3d8_pressure_by_element_and_element_set_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8_pressure_elements");
}

#[test]
fn c3d8_pressure_by_surface_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8_pressure_surface");
}

#[test]
fn c3d8_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8_gravity");
}

#[test]
fn dload_pressure_and_gravity_across_steps_with_op_new_and_amplitude_match_ccx() {
    common::assert_deck_matches_ccx("c3d8_dload_multistep");
}

#[test]
fn multistep_cload_and_boundary_persistence_and_op_new_match_ccx() {
    common::assert_deck_matches_ccx("multistep_op");
}

#[test]
fn boundary_op_new_in_first_step_removes_model_data_spcs_like_ccx() {
    common::assert_deck_matches_ccx("multistep_op_new_first_step");
}

#[test]
fn amplitude_scaled_loads_and_prescribed_displacements_match_ccx() {
    common::assert_deck_matches_ccx("multistep_amplitude");
}

#[test]
fn blocks_tied_by_equations_match_ccx() {
    common::assert_deck_matches_ccx("c3d8_equation_tie");
}

#[test]
fn face_coupled_to_reference_node_by_equations_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8_equation_coupling");
}

#[test]
fn element_prints_follow_set_order_and_interleave_with_node_prints_like_ccx() {
    common::assert_deck_matches_ccx("c3d8_el_print_order");
}

#[test]
fn internal_energy_per_element_with_its_total_matches_ccx_in_linear_and_nlgeom_steps() {
    common::assert_deck_matches_ccx("el_print_else_totals_yes");
}

#[test]
fn total_internal_energy_alone_matches_ccx_in_linear_and_nlgeom_steps() {
    common::assert_deck_matches_ccx("el_print_else_totals_only");
}

#[test]
fn internal_energy_of_the_undo_nlgeom_user_materials_is_the_work_on_the_biot_strain_like_ccx() {
    common::assert_deck_matches_ccx("el_print_else_undo_nlgeom");
}

#[test]
fn orthotropic_material_with_rotated_orientation_prints_local_axes_like_ccx() {
    common::assert_deck_matches_ccx("c3d8_ortho_orientation");
}

#[test]
fn engineering_constants_skew_and_isotropic_orientations_and_global_prints_match_ccx() {
    common::assert_deck_matches_ccx("c3d8_ortho_mixed_orientations");
}

#[test]
fn distribution_orientations_and_integration_point_coordinates_match_ccx() {
    common::assert_deck_matches_ccx("c3d8_ortho_distribution");
}

#[test]
fn node_and_element_print_requests_persist_independently_across_steps_like_ccx() {
    common::assert_deck_matches_ccx("multistep_print_persistence");
}

#[test]
fn equations_with_multistep_nonzero_prescribed_displacements_match_ccx() {
    common::assert_deck_matches_ccx("multistep_equation_prescribed");
}

#[test]
fn single_distorted_c3d6_with_point_load_matches_ccx() {
    common::assert_deck_matches_ccx("c3d6_cload");
}

#[test]
fn single_distorted_c3d6_with_pressure_on_warped_quad_face_matches_ccx() {
    common::assert_deck_matches_ccx("c3d6_pres");
}

#[test]
fn c3d6_under_tension_on_triangle_and_quad_faces_matches_ccx() {
    common::assert_deck_matches_ccx("c3d6_uni");
}

#[test]
fn single_distorted_c3d6_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d6_grav");
}

#[test]
fn single_distorted_c3d15_with_point_load_matches_ccx() {
    common::assert_deck_matches_ccx("c3d15_cload");
}

#[test]
fn single_distorted_c3d15_with_pressure_on_warped_quad_face_matches_ccx() {
    common::assert_deck_matches_ccx("c3d15_pres");
}

#[test]
fn c3d15_under_tension_on_triangle_and_quad_faces_matches_ccx() {
    common::assert_deck_matches_ccx("c3d15_uni");
}

#[test]
fn single_distorted_c3d15_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d15_grav");
}

#[test]
fn c3d4_beam_under_point_loads_matches_ccx() {
    common::assert_deck_matches_ccx("c3d4_cload");
}

#[test]
fn c3d4_beam_under_surface_and_element_face_pressure_matches_ccx() {
    common::assert_deck_matches_ccx("c3d4_pressure");
}

#[test]
fn c3d4_beam_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d4_gravity");
}

#[test]
fn c3d10_beam_with_curved_edges_under_point_loads_matches_ccx() {
    common::assert_deck_matches_ccx("c3d10_cload");
}

#[test]
fn c3d10_beam_with_curved_edges_under_surface_and_element_face_pressure_matches_ccx() {
    common::assert_deck_matches_ccx("c3d10_pressure");
}

#[test]
fn c3d10_beam_with_curved_edges_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d10_gravity");
}

#[test]
fn frd_mesh_blocks_sort_by_number_skip_orphan_nodes_and_number_materials_like_ccx() {
    common::assert_deck_matches_ccx("c3d8_frd_mesh_layout");
}

#[test]
fn frd_requests_persist_across_steps_and_blocks_are_numbered_per_file_like_ccx() {
    common::assert_deck_matches_ccx("multistep_file_requests");
}

#[test]
fn boundary_fixed_holds_the_previous_step_displacement_like_ccx() {
    common::assert_deck_matches_ccx("boundary_fixed");
}

#[test]
fn el_file_err_and_noe_control_the_error_block_like_ccx() {
    common::assert_deck_matches_ccx("el_file_error_estimator");
}

/// Displacements, reaction forces, stresses and the heuristic of C3D8I in the error estimate.
#[test]
fn c3d8i_in_linear_steps_matches_ccx() {
    common::assert_deck_matches_ccx("c3d8i_error_estimator");
}

#[test]
fn the_last_iterate_of_c3d8i_leaves_out_the_mode_nodes_like_ccx() {
    common::assert_failing_deck_matches_ccx(
        "c3d8i_divergence_fails",
        &["*ERROR in step 2, increment 1: the increment diverged"],
    );
}

#[test]
fn rectangular_transform_with_local_spcs_loads_and_output_matches_ccx() {
    common::assert_deck_matches_ccx("transform_rectangular");
}

#[test]
fn cylindrical_transform_with_nodes_on_the_axis_matches_ccx() {
    common::assert_deck_matches_ccx("transform_cylindrical");
}

#[test]
fn transform_combined_with_equations_matches_ccx() {
    common::assert_deck_matches_ccx("transform_equation");
}

#[test]
fn distorted_c3d6_beam_under_cload_face_pressures_then_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d6_beam");
}

#[test]
fn distorted_c3d15_beam_with_curved_edges_under_cload_face_pressures_then_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d15_beam");
}

#[test]
fn c3d20_beam_with_point_loads_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20_cload");
}

#[test]
fn c3d20_beam_with_face_pressures_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20_pressure");
}

#[test]
fn c3d20_beam_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20_gravity");
}

#[test]
fn c3d20r_beam_with_point_loads_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20r_cload");
}

#[test]
fn c3d20r_beam_with_face_pressures_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20r_pressure");
}

#[test]
fn c3d20r_beam_under_gravity_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20r_gravity");
}

#[test]
fn single_distorted_c3d20_with_face_pressure_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20_single_pressure");
}

#[test]
fn single_distorted_orthotropic_c3d20r_with_orientation_matches_ccx() {
    common::assert_deck_matches_ccx("c3d20r_single_ortho");
}

#[test]
fn benchmark_cantilever_c3d8_n2_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_c3d8_n2");
}

#[test]
fn benchmark_cantilever_c3d8_n4_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_c3d8_n4");
}

#[test]
fn benchmark_cantilever_c3d20r_n2_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_c3d20r_n2");
}

#[test]
fn a_nonlinear_material_without_nlgeom_is_solved_in_increments_with_small_strain_like_ccx() {
    let name = "user_material_small_strain";
    let run = common::run_stored_deck(name);
    common::assert_run_matches_ccx(name, &run);
    let reference = common::repo_path(&format!("tests/reference/{name}.sta"));
    assert_eq!(run.sta_text(), std::fs::read_to_string(reference).unwrap());
}

#[test]
fn stateless_user_materials_under_nlgeom_match_ccx_with_their_attempts_and_iterations() {
    for name in [
        "user_material_ciarlet_el",
        "user_material_ciarlet_el_c3d8r",
        "user_material_undo_nlgeom",
        "user_material_tension_only",
    ] {
        assert_deck_and_status_file_match_ccx(name);
    }
}

#[test]
fn compression_only_without_nlgeom_matches_ccx_with_its_attempts_and_iterations() {
    assert_deck_and_status_file_match_ccx("user_material_compression_only");
}

#[test]
fn rubber_and_foam_with_prescribed_displacements_take_the_iterations_of_ccx() {
    assert_deck_and_status_file_match_ccx("hyperelastic_prescribed_displacement");
}

#[test]
fn deformation_plasticity_switches_nlgeom_on_and_takes_the_iterations_of_ccx() {
    assert_deck_and_status_file_match_ccx("deformation_plasticity_prescribed");
}

#[test]
fn deformation_plasticity_scales_c3d8r_hourglass_control_by_its_tangent_like_ccx() {
    assert_deck_and_status_file_match_ccx("deformation_plasticity_c3d8r");
}

#[test]
fn the_equivalent_plastic_strain_prints_and_files_like_ccx_with_zero_for_an_elastic_element() {
    assert_deck_and_status_file_match_ccx("plastic_peeq");
}

#[test]
fn a_peeq_request_in_a_deck_without_a_plastic_material_is_dropped_like_ccx() {
    common::assert_deck_matches_ccx("peeq_without_plasticity");
}

#[test]
fn mohr_coulomb_matches_ccx_through_a_cutback_its_law_asks_for_and_a_prescribed_change() {
    assert_deck_and_status_file_match_ccx("mohr_coulomb_small_strain");
}

#[test]
fn mohr_coulomb_under_nlgeom_is_evaluated_at_the_logarithmic_strain_like_ccx() {
    assert_deck_and_status_file_match_ccx("mohr_coulomb_nlgeom");
}

fn assert_deck_and_status_file_match_ccx(name: &str) {
    let run = common::run_stored_deck(name);
    common::assert_run_matches_ccx(name, &run);
    let reference = common::repo_path(&format!("tests/reference/{name}.sta"));
    assert_eq!(run.sta_text(), std::fs::read_to_string(reference).unwrap());
}

#[test]
fn nlgeom_direct_increments_inherited_by_a_later_step_match_ccx_per_increment() {
    common::assert_deck_matches_ccx("nlgeom_direct_increments");
}

#[test]
fn the_user_materials_abaqus_and_abaqusnl_at_finite_strain_match_ccx_per_increment() {
    let name = "user_material_abaqus_finite_strain";
    let run = common::run_stored_deck(name);
    common::assert_run_matches_ccx(name, &run);
    let reference = common::repo_path(&format!("tests/reference/{name}.sta"));
    assert_eq!(run.sta_text(), std::fs::read_to_string(reference).unwrap());
}

#[test]
fn nlgeom_automatic_increments_grow_shorten_and_cut_back_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_automatic_increments");
}

#[test]
fn nlgeom_automatic_increments_are_bounded_by_the_maximum_increment_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_maximum_increment");
}

#[test]
fn nlgeom_cutback_below_the_minimum_increment_stops_like_ccx() {
    common::assert_failing_deck_matches_ccx(
        "nlgeom_minimum_increment_fails",
        &["*ERROR in step 2, increment 1: increment size smaller than minimum"],
    );
}

#[test]
fn nlgeom_time_incrementation_controls_change_growth_and_cutbacks_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_time_incrementation_controls");
}

#[test]
fn nlgeom_output_frequency_writes_every_nth_increment_and_the_last_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_output_frequency");
}

#[test]
fn nlgeom_output_card_frequency_sets_the_output_frequency_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_output_card_frequency");
}

#[test]
fn nlgeom_divergence_under_direct_stops_after_writing_the_last_iterate_and_residual_like_ccx() {
    common::assert_failing_deck_matches_ccx(
        "nlgeom_direct_divergence_fails",
        &["*ERROR in step 2, increment 1: the increment diverged"],
    );
}

#[test]
fn nlgeom_increment_limit_stops_after_writing_the_converged_increments_like_ccx() {
    common::assert_failing_deck_matches_ccx(
        "nlgeom_increment_limit_fails",
        &["*ERROR in step 2, increment 4: max. # of increments reached (INC=3)"],
    );
}

#[test]
fn nlgeom_loads_and_prescribed_displacements_ramp_from_the_previous_step_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_ramped_loads");
}

#[test]
fn nlgeom_amplitudes_step_amplitude_and_time_delay_follow_the_increment_time_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_amplitudes");
}

#[test]
fn nlgeom_increments_converging_slowly_keep_their_size_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_slow_increments_keep_their_size");
}

#[test]
fn nlgeom_later_step_changing_a_prescribed_displacement_starts_linear_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_later_step_prescribed_change");
}

#[test]
fn nlgeom_body_loads_under_step_amplitude_act_at_full_value_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_step_amplitude_body_loads");
}

#[test]
fn nlgeom_pressures_follow_the_deformed_faces_and_ramp_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_follower_pressure");
}

#[test]
fn nlgeom_op_new_and_spcs_on_transformed_nodes_ramp_like_ccx() {
    common::assert_deck_matches_ccx("nlgeom_boundary_op_new_transformed");
}

#[test]
fn benchmark_elastica_cantilever_c3d20r_n2_nlgeom_matches_ccx() {
    common::assert_deck_matches_ccx("elastica_cantilever_c3d20r_n2");
}

/// The end face turned to the arc in 24 steps with three holding steps: 88 attempts, of which
/// 19 are abandoned.
#[test]
fn benchmark_cantilever_circle_c3d20r_n1_prescribed_end_rotation_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_circle_c3d20r_n1");
}

#[test]
fn benchmark_cantilever_c3d10_n1_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_c3d10_n1");
}

#[test]
fn benchmark_gravity_bar_c3d20_n1_matches_ccx() {
    common::assert_deck_matches_ccx("gravity_bar_c3d20_n1");
}

#[test]
fn benchmark_gravity_bar_c3d15_n1_matches_ccx() {
    common::assert_deck_matches_ccx("gravity_bar_c3d15_n1");
}

#[test]
fn benchmark_lame_c3d20_n4_curved_mesh_with_bore_pressure_matches_ccx() {
    common::assert_deck_matches_ccx("lame_c3d20_n4");
}

#[test]
fn benchmark_kirsch_c3d20_n4_graded_mesh_with_traction_forces_matches_ccx() {
    common::assert_deck_matches_ccx("kirsch_c3d20_n4");
}

#[test]
fn benchmark_torsion_c3d20_n4_twisted_end_faces_matches_ccx() {
    common::assert_deck_matches_ccx("torsion_c3d20_n4");
}

#[test]
fn benchmark_lame_sphere_c3d20_n2_sector_held_by_equations_matches_ccx() {
    common::assert_deck_matches_ccx("lame_sphere_c3d20_n2");
}

#[test]
fn benchmark_inflated_cylinder_c3d20_n4_follower_pressure_matches_ccx() {
    common::assert_deck_matches_ccx("inflated_cylinder_c3d20_n4");
}

#[test]
fn benchmark_plastic_sphere_c3d20r_n4_yielded_wall_matches_ccx() {
    common::assert_deck_matches_ccx("plastic_sphere_c3d20r_n4");
}

#[test]
fn benchmark_cyclic_bar_kinematic_c3d8_n1_strain_cycle_matches_ccx() {
    common::assert_deck_matches_ccx("cyclic_bar_kinematic_c3d8_n1");
}

#[test]
fn benchmark_cyclic_bar_combined_c3d8r_n1_strain_cycle_matches_ccx() {
    common::assert_deck_matches_ccx("cyclic_bar_combined_c3d8r_n1");
}

#[test]
fn benchmark_creep_relaxation_c3d8_n1_fixed_strain_matches_ccx() {
    common::assert_deck_matches_ccx("creep_relaxation_c3d8_n1");
}

#[test]
fn benchmark_creep_cylinder_c3d20r_n4_steady_creep_matches_ccx() {
    common::assert_deck_matches_ccx("creep_cylinder_c3d20r_n4");
}

#[test]
fn benchmark_hyperelastic_neo_hooke_c3d8_n1_homogeneous_deformations_matches_ccx() {
    common::assert_deck_matches_ccx("hyperelastic_neo_hooke_c3d8_n1");
}

#[test]
fn benchmark_hyperelastic_ogden_c3d20_n1_homogeneous_deformations_matches_ccx() {
    common::assert_deck_matches_ccx("hyperelastic_ogden_c3d20_n1");
}

#[test]
fn benchmark_hyperfoam_c3d10_n1_homogeneous_deformations_matches_ccx() {
    common::assert_deck_matches_ccx("hyperfoam_c3d10_n1");
}

#[test]
fn benchmark_mohr_coulomb_compression_c3d8_n1_plane_strain_failure_matches_ccx() {
    common::assert_deck_matches_ccx("mohr_coulomb_compression_c3d8_n1");
}

#[test]
fn benchmark_lame_axisymmetric_cax4_n8_matches_ccx() {
    common::assert_deck_matches_ccx("lame_axisymmetric_cax4_n8");
}

#[test]
fn benchmark_lame_axisymmetric_cax8r_n4_matches_ccx() {
    common::assert_deck_matches_ccx("lame_axisymmetric_cax8r_n4");
}

#[test]
fn benchmark_lame_c3d8_n4_matches_ccx() {
    common::assert_deck_matches_ccx("lame_c3d8_n4");
}

#[test]
fn benchmark_lame_c3d8_n8_matches_ccx() {
    common::assert_deck_matches_ccx("lame_c3d8_n8");
}

#[test]
fn boundary_fixed_on_transformed_nodes_keeps_the_local_component_like_ccx() {
    common::assert_deck_matches_ccx("boundary_fixed_transformed");
}

#[test]
fn volume_forces_with_repeats_amplitude_and_op_new_match_ccx() {
    common::assert_deck_matches_ccx("c3d8r_mixed_volume_forces");
}

#[test]
fn centrifugal_loads_with_gravity_repeats_amplitude_and_op_new_match_ccx() {
    common::assert_deck_matches_ccx("c3d8r_mixed_centrifugal");
}

#[test]
fn benchmark_rotating_bar_c3d20_n2_matches_ccx() {
    common::assert_deck_matches_ccx("rotating_bar_c3d20_n2");
}

#[test]
fn benchmark_rotating_disk_c3d20_n4_curved_mesh_matches_ccx() {
    common::assert_deck_matches_ccx("rotating_disk_c3d20_n4");
}

#[test]
fn benchmark_rotating_disk_c3d8_n4_matches_ccx() {
    common::assert_deck_matches_ccx("rotating_disk_c3d8_n4");
}

#[test]
fn benchmark_rotating_disk_c3d8_n8_matches_ccx() {
    common::assert_deck_matches_ccx("rotating_disk_c3d8_n8");
}

#[test]
fn benchmark_rotating_disk_c3d10_n2_matches_ccx() {
    common::assert_deck_matches_ccx("rotating_disk_c3d10_n2");
}

#[test]
fn benchmark_cantilever_sections_c3d8_n4_section_print_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_sections_c3d8_n4");
}

#[test]
fn benchmark_cantilever_sections_c3d20r_n2_section_print_matches_ccx() {
    common::assert_deck_matches_ccx("cantilever_sections_c3d20r_n2");
}

#[test]
fn section_print_bar_c3d10_matches_ccx() {
    common::assert_deck_matches_ccx("section_print_bar_c3d10");
}

/// The attempts and iterations of ccx-rs on the stored deck `name` are those of ccx 2.24.
fn assert_status_file_matches_ccx(name: &str) {
    let run = common::run_stored_deck(name);
    let reference = common::repo_path(&format!("tests/reference/{name}.sta"));
    assert_eq!(run.sta_text(), std::fs::read_to_string(reference).unwrap());
}

#[test]
fn plastic_loading_past_yield_unloading_and_reloading_matches_ccx_increment_for_increment() {
    let name = "plastic_load_unload_reload";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn a_cutback_while_yielding_restarts_from_the_committed_plastic_state_like_ccx() {
    let name = "plastic_cutback";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn kinematic_and_combined_hardening_yield_back_under_a_reversed_load_like_ccx() {
    let name = "plastic_kinematic_and_combined";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn a_law_that_cannot_integrate_cuts_the_increment_back_until_the_minimum_like_ccx() {
    let name = "plastic_law_cutback_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 8: increment size smaller than minimum"],
    );
    assert_status_file_matches_ccx(name);
}

#[test]
fn a_law_that_cannot_integrate_stops_a_direct_step_like_ccx() {
    let name = "plastic_law_cutback_direct_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 2: a material law asked for a smaller increment"],
    );
    assert_status_file_matches_ccx(name);
}

#[test]
fn visco_increments_limited_by_cetol_match_ccx_increment_for_increment() {
    let name = "visco_creep_cetol";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
    let reference = common::repo_path(&format!("tests/reference/{name}.sta"));
    let attempts = common::sta::parse(&std::fs::read_to_string(reference).unwrap()).unwrap();
    let cutbacks = attempts.iter().filter(|a| !a.converged).count();
    assert_eq!((attempts.len(), cutbacks), (35, 7));
}

#[test]
fn creep_above_a_yield_stress_under_nlgeom_takes_the_increments_of_ccx() {
    let name = "visco_creep_plastic_nlgeom";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// ccx counts the equivalent plastic strain and the state variables of a law when it reads
/// the card, and keeps both when a later `*ELASTIC` replaces the law.
#[test]
fn elastic_after_plastic_is_elastic_and_still_writes_peeq_and_sdv_like_ccx() {
    let name = "elastic_after_plastic";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// At the apex ccx's tangent has two wrong signs, which decide how its attempts converge, and
/// an attempt that starts with the law failing at the first point of an element goes on with
/// the tangent of the last point of the element before.
#[test]
fn mohr_coulomb_returns_to_the_apex_take_the_attempts_and_iterations_of_ccx() {
    let name = "mohr_coulomb_apex";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// Under NLGEOM ccx takes the creep strain error of `*CREEP` materials only (incplas.f), so
/// a `*PLASTIC` material without `*CREEP` can be followed there.
#[test]
fn plastic_without_creep_in_visco_steps_under_nlgeom_takes_the_increments_of_ccx() {
    let name = "visco_plastic_nlgeom";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// `*CREEP` without `*PLASTIC` under NLGEOM, after `*PLASTIC` without NLGEOM, and after a
/// `*PLASTIC` with kinematic and with combined hardening, on isotropic and on orthotropic
/// `*ELASTIC`: no suite deck has them, so these decks are what keeps them accepted.
#[test]
fn creep_beyond_the_suite_decks_takes_the_increments_of_ccx() {
    for name in [
        "visco_creep_nlgeom",
        "visco_creep_plastic",
        "visco_creep_kinematic",
        "visco_creep_kinematic_nlgeom",
        "visco_creep_combined",
        "visco_creep_combined_nlgeom",
        "ortho_kinematic_creep",
        "ortho_combined_creep_nlgeom",
    ] {
        common::assert_deck_matches_ccx(name);
        assert_status_file_matches_ccx(name);
    }
}

#[test]
fn visco_steps_of_a_linear_elastic_deck_are_linear_static_steps_like_ccx() {
    let name = "visco_elastic";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn creep_on_oriented_orthotropic_elasticity_takes_the_increments_of_ccx() {
    let name = "ortho_creep_oriented";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn creep_on_orthotropic_elasticity_under_nlgeom_takes_the_increments_of_ccx() {
    let name = "ortho_creep_nlgeom";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// The isotropic `*PLASTIC` of the neighbouring element has 13 state variables, which the
/// SDV block pads to the 20 of the orthotropic material.
#[test]
fn combined_hardening_on_oriented_orthotropic_elasticity_yields_back_like_ccx() {
    let name = "ortho_plastic_combined_oriented";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// SINGLE_CRYSTAL in its crystal axes next to SINGLE_CRYSTAL_CREEP with an `*ORIENTATION`,
/// without NLGEOM, slipping forwards and back: SDV in the `.dat` and the `.frd`, the 24
/// state variables of the creep law padded to the 60 of the other.
#[test]
fn the_single_crystal_laws_slip_back_and_forth_like_ccx() {
    let name = "single_crystal_two_laws";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn creep_after_plastic_on_orthotropic_elasticity_under_nlgeom_takes_the_increments_of_ccx() {
    let name = "ortho_plastic_creep_nlgeom";
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

#[test]
fn a_direct_visco_increment_beyond_cetol_stops_like_ccx() {
    let name = "visco_cetol_direct_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 1: the creep strain error exceeds CETOL"],
    );
    assert_status_file_matches_ccx(name);
}

/// Frictionless surface-to-surface contact with a linear pressure-overclosure: a deck of
/// `scripts/gen_contact_decks.py`, with the increments and iterations of ccx.
fn assert_contact_deck_matches_ccx(name: &str) {
    common::assert_deck_matches_ccx(name);
    assert_status_file_matches_ccx(name);
}

/// Friction over three steps on non-matching meshes: the block sticks, then slides, so the
/// friction states are carried from the integration points of one increment to those of the
/// next, and from step to step. With the statistics of the contact force (CF).
#[test]
fn a_block_that_sticks_and_then_slides_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_friction_block");
}

/// A block that sticks along the stick slope and then slides at the Coulomb limit, increment
/// by increment under displacement control (the closed form: tests/coulomb_friction.rs), for
/// a surface-to-surface and for a node-to-surface pair.
#[test]
fn a_block_at_the_coulomb_limit_matches_ccx_in_both_contact_formulations() {
    assert_contact_deck_matches_ccx("contact_coulomb_block");
    assert_contact_deck_matches_ccx("contact_n2s_coulomb_block");
}

/// Friction with NLGEOM between six-node and eight-node faces, the slip turning from point
/// to point.
#[test]
fn friction_under_nlgeom_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_friction_nlgeom");
}

/// `*CHANGE FRICTION` raises and then lowers the friction coefficient of a sliding block, and
/// `*CONTROLS, PARAMETERS=LINE SEARCH` narrows and then widens the line search factor: ccx
/// scales corrections by 0.8 in step 1 and by more than 1.01 from step 2 on.
#[test]
fn friction_and_line_search_limits_changed_between_steps_match_ccx() {
    assert_contact_deck_matches_ccx("contact_change_friction");
}

/// `*CHANGE SURFACE BEHAVIOR` turns tied surfaces into surfaces with friction and back: the
/// state of the contact points goes from one behaviour to the other.
#[test]
fn a_pressure_overclosure_changed_between_steps_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_change_surface_behavior");
}

#[test]
fn two_c3d8_blocks_with_matching_meshes_press_on_each_other_like_ccx() {
    assert_contact_deck_matches_ccx("contact_c3d8_matching");
}

#[test]
fn two_c3d8_blocks_with_non_matching_meshes_press_on_each_other_like_ccx() {
    assert_contact_deck_matches_ccx("contact_c3d8_nonmatching");
}

#[test]
fn a_c3d10_block_presses_on_a_c3d20_block_like_ccx() {
    assert_contact_deck_matches_ccx("contact_c3d20_c3d10");
}

/// A shell of ordinary thickness tied to a block as the slave surface, and pressed onto one
/// as the master surface under NLGEOM: its face is that of the solid its expansion makes.
#[test]
fn a_shell_in_contact_with_a_block_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_shell_tied");
    assert_contact_deck_matches_ccx("contact_shell_master");
}

#[test]
fn contact_under_nlgeom_takes_the_increments_of_ccx() {
    assert_contact_deck_matches_ccx("contact_nlgeom");
}

#[test]
fn an_initial_penetration_is_taken_off_over_the_first_step_like_ccx() {
    assert_contact_deck_matches_ccx("contact_initial_penetration");
}

#[test]
fn contact_that_opens_over_a_part_of_the_surface_takes_the_iterations_of_ccx() {
    assert_contact_deck_matches_ccx("contact_partial_opening");
}

#[test]
fn a_step_that_ends_with_contact_in_tension_gets_the_zero_size_increment_of_ccx() {
    assert_contact_deck_matches_ccx("contact_tension_at_step_end");
}

#[test]
fn an_increment_with_contact_that_reaches_sixty_iterations_is_reattempted_like_ccx() {
    assert_contact_deck_matches_ccx("contact_reattempt");
}

#[test]
fn only_the_first_reattempt_of_an_increment_with_contact_keeps_its_size_like_ccx() {
    assert_contact_deck_matches_ccx("contact_reattempt_nlgeom");
}

#[test]
fn an_increment_with_contact_that_diverges_is_reattempted_like_ccx() {
    assert_contact_deck_matches_ccx("contact_divergence");
}

#[test]
fn a_zero_size_increment_that_cannot_converge_stops_after_the_converged_increment_like_ccx() {
    let name = "contact_zero_size_increment_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 2: increment size smaller than minimum"],
    );
    assert_status_file_matches_ccx(name);
}

#[test]
fn contact_that_diverges_in_every_attempt_stops_after_the_converged_increments_like_ccx() {
    let name = "contact_divergence_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 10: too many cutbacks"],
    );
    assert_status_file_matches_ccx(name);
}

/// With friction a reattempt keeps the contact elements of the points that had one at the end
/// of the last increment, whatever their clearance, and softens the stick slope with the
/// contact stiffness: without either the attempts of step 2 are not those of ccx.
#[test]
fn a_reattempt_with_friction_keeps_its_contact_elements_and_softens_the_stick_slope_like_ccx() {
    assert_contact_deck_matches_ccx("contact_friction_reattempt");
}

/// The stick slope of a tied pair is softened in a reattempt too.
#[test]
fn a_reattempt_of_a_tied_pair_softens_its_stick_slope_like_ccx() {
    let name = "contact_tied_reattempt_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 3: too many cutbacks"],
    );
    assert_status_file_matches_ccx(name);
}

/// The second attempt of the first increment has a residual force far below 1e9: only the
/// repetitive pattern of its contact elements lets it diverge.
///
/// On aarch64 only, where the ccx 2.24 reference was made: that attempt never settles, so the
/// iteration at which it is abandoned depends on round-off (55 on x86-64, 57 in the reference).
#[cfg(target_arch = "aarch64")]
#[test]
fn contact_elements_that_come_and_go_with_the_same_residuals_are_reattempted_like_ccx() {
    assert_contact_deck_matches_ccx("contact_repetitive_pattern");
}

#[test]
fn slave_nodes_that_lift_off_a_node_to_surface_pair_match_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_partial_opening");
}

#[test]
fn a_slow_increment_of_node_to_surface_contact_shortens_the_next_one_like_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_slow_convergence");
}

#[test]
fn a_slave_surface_of_nodes_on_an_exponential_pressure_overclosure_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_nodes_exponential");
}

#[test]
fn node_to_surface_contact_takes_an_initial_penetration_off_like_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_initial_penetration");
}

#[test]
fn slave_nodes_that_slide_under_nlgeom_match_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_nlgeom");
}

#[test]
fn node_to_surface_contact_keeps_its_spring_energies_over_two_steps_like_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_two_steps");
}

/// Friction of a node-to-surface pair over three steps: the slave nodes stick, then slide,
/// and some lift off, so the friction state of a node is carried over increments and steps.
#[test]
fn a_block_on_a_node_to_surface_pair_that_sticks_and_then_slides_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_friction_block");
}

/// The block moved forth and back within a step: slave nodes that slid stick again and
/// slide the other way.
#[test]
fn a_block_on_a_node_to_surface_pair_that_slides_forth_and_back_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_friction_back");
}

/// Friction of a node-to-surface pair with NLGEOM between six-node and eight-node faces on
/// an exponential pressure-overclosure.
#[test]
fn friction_of_a_node_to_surface_pair_under_nlgeom_matches_ccx() {
    assert_contact_deck_matches_ccx("contact_n2s_friction_nlgeom");
}

/// On aarch64 only, where the ccx 2.24 reference was made: the residual forces ccx writes for
/// the abandoned increment are those of an iterate that diverges, so they depend on round-off
/// (one value is off by 2e-5 of itself on x86-64).
#[cfg(target_arch = "aarch64")]
#[test]
fn node_to_surface_contact_that_diverges_in_every_attempt_stops_like_ccx() {
    let name = "contact_n2s_cutbacks_fails";
    common::assert_failing_deck_matches_ccx(
        name,
        &["*ERROR in step 1, increment 2: too many cutbacks"],
    );
    assert_status_file_matches_ccx(name);
}

/// `*CONTACT PRINT, FREQUENCY=2` followed by `*CONTACT FILE, FREQUENCY=3` in a step of four
/// increments: the last value read holds for both files.
#[test]
fn frequency_on_the_contact_output_cards_sets_the_written_increments_like_ccx() {
    let name = "contact_output_frequency";
    assert_contact_deck_matches_ccx(name);

    let reference = common::repo_path("tests/reference");
    let dat = std::fs::read_to_string(reference.join(format!("{name}.dat"))).unwrap();
    let dat = common::dat::parse(&dat).unwrap();
    let written: Vec<Option<u32>> = dat.increments.iter().map(|i| i.increment).collect();
    assert_eq!(written, [Some(3), Some(4)]);
    let frd = std::fs::read_to_string(reference.join(format!("{name}.frd"))).unwrap();
    let frd = common::frd::parse(&frd).unwrap();
    let contact_blocks: Vec<usize> = frd
        .results
        .iter()
        .filter(|block| block.name() == "CONTACT")
        .map(|block| block.increment())
        .collect();
    assert_eq!(contact_blocks, [3, 4]);
}

#[test]
fn benchmark_hertz_c3d20_n4_sphere_on_a_flat_takes_the_iterations_of_ccx() {
    assert_contact_deck_matches_ccx("hertz_c3d20_n4");
}

/// Two concentric cylinders in frictionless contact on a curved interface, with meshes that
/// do not match around it: once with the inner and once with the outer one as the slave.
#[test]
fn benchmark_concentric_cylinders_c3d20_n4_take_the_iterations_of_ccx() {
    assert_contact_deck_matches_ccx("concentric_cylinders_c3d20_n4");
    assert_contact_deck_matches_ccx("concentric_cylinders_outer_slave_c3d20_n4");
}

#[test]
fn tied_blocks_sheared_and_lifted_over_two_steps_match_ccx() {
    assert_contact_deck_matches_ccx("contact_tied");
}

#[test]
fn tied_blocks_sheared_under_nlgeom_match_ccx() {
    assert_contact_deck_matches_ccx("contact_tied_nlgeom");
}

#[test]
fn a_refined_block_tied_to_a_cube_by_faces_matches_ccx() {
    common::assert_deck_matches_ccx("tie_c3d8_refined");
}

/// ccx 2.24 leaves out a slave node beside the master face, one beyond the default
/// tolerance, a DOF that an `*EQUATION` has as dependent DOF and one with a boundary
/// condition in the first step.
#[test]
fn a_tie_that_leaves_slave_nodes_and_dofs_out_matches_ccx() {
    common::assert_deck_matches_ccx("tie_left_out");
}

/// The default tolerance is taken from the master triangles of both ties together.
#[test]
fn two_ties_on_cube_and_wedge_faces_match_ccx() {
    common::assert_deck_matches_ccx("tie_two_ties_wedges");
}

#[test]
fn a_tie_onto_a_curved_face_of_six_nodes_matches_ccx() {
    common::assert_deck_matches_ccx("tie_c3d10_master");
}

/// A cube loaded through a reference node away from it, coupled by single nodes and a node
/// set with different weights, one of them negative; the reference node is printed.
#[test]
fn a_mean_displacement_coupling_with_unequal_weights_matches_ccx() {
    common::assert_deck_matches_ccx("distcoup_weights");
}

/// The cantilever loaded through the reference node of a `*DISTRIBUTING COUPLING`, with
/// negative weights on the corner nodes of the C3D20R faces.
#[test]
fn benchmark_coupled_cantilevers_match_ccx() {
    common::assert_deck_matches_ccx("coupled_cantilever_c3d20r_n2");
    common::assert_deck_matches_ccx("coupled_cantilever_c3d8_n4");
}

/// Two concentric cylinders tied on a curved interface, with meshes that do not match
/// around it; on C3D8 through `POSITION TOLERANCE`.
#[test]
fn benchmark_tied_cylinders_match_ccx() {
    common::assert_deck_matches_ccx("tied_cylinders_c3d20_n4");
    common::assert_deck_matches_ccx("tied_cylinders_c3d8_n4");
}

/// A beam bent by a moment on the rotation node of its rigid end face; the reference and
/// rotation nodes, which belong to no element, are printed.
#[test]
fn a_rigid_body_loaded_by_a_moment_on_its_rotation_node_matches_ccx() {
    common::assert_deck_matches_ccx("rigid_body_moment");
}

/// Rotation and translation of a rigid body prescribed on its two nodes, then a force and a
/// moment on them in a second step; the node set is defined after the card and holds the
/// two nodes.
#[test]
fn a_rigid_body_moved_and_loaded_through_its_two_nodes_matches_ccx() {
    common::assert_deck_matches_ccx("rigid_body_prescribed");
}

/// A cantilever bent through a rigid end face (bench/benchmarks.py).
#[test]
fn benchmark_rigid_end_moment_matches_ccx() {
    common::assert_deck_matches_ccx("rigid_end_moment_c3d20r_n2");
    common::assert_deck_matches_ccx("rigid_end_moment_c3d8_n4");
}

/// Moments on the DOFs 4 and 6 of the reference node, then its DOFs 1 to 5 fixed in one
/// range and a rotation on DOF 6; `REF NODE=` is a node set, and the reference node, which
/// belongs to no element, is printed.
#[test]
fn a_kinematic_coupling_loaded_and_turned_through_its_reference_node_matches_ccx() {
    common::assert_deck_matches_ccx("kinematic_coupling_moment");
}

/// A surface of nodes that follows the reference node in two local directions of a
/// rectangular orientation with an extra rotation.
#[test]
fn a_kinematic_coupling_in_the_local_directions_of_an_orientation_matches_ccx() {
    common::assert_deck_matches_ccx("kinematic_coupling_oriented");
}

/// A distributing coupling whose reference node is printed: ccx gives it no displacement.
/// The load changes over three steps.
#[test]
fn a_distributing_coupling_leaves_its_reference_node_where_it_is_as_in_ccx() {
    common::assert_deck_matches_ccx("distributing_coupling_reference_node");
}

/// Faces of tetrahedra that do not lie in a plane, the load in the axes of an orientation,
/// under NLGEOM.
#[test]
fn a_distributing_coupling_on_tetrahedra_with_an_orientation_under_nlgeom_matches_ccx() {
    common::assert_deck_matches_ccx("distributing_coupling_tets_nlgeom");
}

/// Triangles and quadrilaterals of wedges in one surface, the load in the axes of a
/// cylindrical orientation.
#[test]
fn a_distributing_coupling_on_two_sides_of_wedges_matches_ccx() {
    common::assert_deck_matches_ccx("distributing_coupling_wedges");
}

/// A beam bent through a kinematic coupling that keeps its end face plane
/// (bench/benchmarks.py).
#[test]
fn benchmark_coupling_end_moment_matches_ccx() {
    common::assert_deck_matches_ccx("coupling_end_moment_c3d20r_n2");
    common::assert_deck_matches_ccx("coupling_end_moment_c3d8_n4");
}

/// A beam bent through a distributing coupling on its end face (bench/benchmarks.py).
#[test]
fn benchmark_distributing_end_moment_matches_ccx() {
    common::assert_deck_matches_ccx("distributing_end_moment_c3d20r_n2");
    common::assert_deck_matches_ccx("distributing_end_moment_c3d8_n4");
}

#[test]
fn internal_energy_density_of_isotropic_and_orthotropic_elastic_elements_matches_ccx() {
    common::assert_deck_matches_ccx("el_print_ener");
}

#[test]
fn mean_rotations_about_three_axes_prescribed_loaded_and_measured_match_ccx() {
    common::assert_deck_matches_ccx("meanrot_three_axes");
}

/// ENER (and ELSE) in a step with NLGEOM between two steps that do not iterate.
#[test]
fn internal_energy_density_under_nlgeom_matches_ccx() {
    common::assert_deck_matches_ccx("el_print_ener_nlgeom");
}

/// Mean rotations under NLGEOM: one loaded by a moment, one measuring and then prescribed,
/// after a step that does not iterate.
#[test]
fn mean_rotations_loaded_measured_and_prescribed_under_nlgeom_match_ccx() {
    common::assert_deck_matches_ccx("meanrot_nlgeom_moment");
}

/// A mean rotation whose dependent DOF loses its coefficient as the nodes turn takes the
/// other direction of its node, keeps it while it can, and goes back.
#[test]
fn a_mean_rotation_that_changes_its_dependent_dof_under_nlgeom_matches_ccx() {
    common::assert_deck_matches_ccx("meanrot_nlgeom_dependent_change");
}

/// The mean rotation of a cross section of a bent cantilever (bench/benchmarks.py).
#[test]
fn benchmark_mean_rotation_bending_matches_ccx() {
    common::assert_deck_matches_ccx("mean_rotation_bending_c3d20r_n2");
    common::assert_deck_matches_ccx("mean_rotation_bending_c3d8_n4");
}

/// A rigid body under NLGEOM, bent by a moment on its rotation node and then twisted and
/// pulled through its two nodes: the nonlinear MPCs are linearised anew in every iteration.
#[test]
fn a_rigid_body_loaded_and_turned_by_finite_rotations_matches_ccx() {
    common::assert_deck_matches_ccx("rigid_body_nlgeom");
}

/// An NLGEOM step after a step that does not iterate starts with the rigid body constraints
/// violated by what the linear MPCs left out.
#[test]
fn a_rigid_body_in_an_nlgeom_step_after_a_linear_step_matches_ccx() {
    common::assert_deck_matches_ccx("rigid_body_nlgeom_after_linear");
}

/// A bar pulled through a `*MPC` BEAM link on its end face, which a `*MPC` PLANE keeps plane
/// (bench/benchmarks.py).
#[test]
fn benchmark_linked_bar_matches_ccx() {
    common::assert_deck_matches_ccx("linked_bar_c3d8_n2");
    common::assert_deck_matches_ccx("linked_bar_c3d10_n1");
}

/// `*MPC` STRAIGHT with a node that is not on its line in the input: the violation is taken
/// away in proportion to the step, and the step after starts from what it left.
#[test]
fn a_straight_mpc_that_starts_off_its_line_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_straight_off_line");
}

/// `*MPC` BEAM to a node without elements that is moved, over two steps.
#[test]
fn a_beam_mpc_dragged_by_a_moved_node_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_beam_swings");
}

/// `*MPC` PLANE whose plane turns until it holds the dependent direction of its MPCs: they
/// take another dependent DOF, the equations are made anew and the displacements put on
/// them, in the iterations of the last increment of step 1; step 2 goes on from there.
#[test]
fn a_plane_mpc_that_changes_its_dependent_dof_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_plane_turns");
}

/// `*MPC` STRAIGHT whose line turns across the direction its MPCs are made for: ccx stops
/// when it changes their dependent DOFs, ccx-rs where the first of them would change.
#[test]
fn a_straight_mpc_whose_line_turns_across_its_direction_stops_like_ccx() {
    common::assert_failing_deck_matches_ccx(
        "mpc_straight_turns_fails",
        &["*MPC STRAIGHT has turned across direction 3"],
    );
}

/// `*MPC` DIST linked on the way of a pull whose increments grow, and a step with it linked.
#[test]
fn a_dist_mpc_that_is_linked_on_the_way_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_dist_links");
}

/// `*MPC` DIST with its nodes beyond the distance in the input: linked in the first
/// increment, then freed, linked and freed again over three steps.
#[test]
fn a_dist_mpc_that_is_freed_and_linked_again_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_dist_frees");
}

/// A step that starts with a linked `*MPC` DIST violated by another amount than at its last
/// linearisation in the step before: its first iteration is a linear one.
#[test]
fn a_step_that_starts_with_a_linked_dist_mpc_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_dist_linked_step_start");
}

/// `*MPC` DIST linked in an increment that is cut back: the reattempt keeps it linked.
#[test]
fn a_dist_mpc_linked_in_an_increment_that_is_cut_back_matches_ccx() {
    common::assert_deck_matches_ccx("mpc_dist_cut_back");
}

/// A bar whose middle half `*MPC` DIST keeps from stretching (bench/benchmarks.py).
#[test]
fn benchmark_limited_bar_matches_ccx() {
    common::assert_deck_matches_ccx("limited_bar_c3d8_n2");
    common::assert_deck_matches_ccx("limited_bar_c3d6_n1");
}

/// A cantilever rolled into a quarter circle by its rigid end face (bench/benchmarks.py).
#[test]
fn benchmark_rigid_end_roll_matches_ccx() {
    common::assert_deck_matches_ccx("rigid_end_roll_c3d20r_n2");
    common::assert_deck_matches_ccx("rigid_end_roll_c3d10_n1");
}

/// The mean rotation of the middle section of that cantilever (bench/benchmarks.py).
#[test]
fn benchmark_mean_rotation_roll_matches_ccx() {
    common::assert_deck_matches_ccx("mean_rotation_roll_c3d20r_n2");
    common::assert_deck_matches_ccx("mean_rotation_roll_c3d10_n1");
}

#[test]
fn a_kinematic_coupling_loaded_and_turned_by_finite_rotations_matches_ccx() {
    common::assert_deck_matches_ccx("kinematic_coupling_nlgeom");
}

#[test]
fn a_homogeneous_mpc_on_a_fixed_dof_prints_zero_without_a_sign_like_ccx() {
    // The gate compares numbers, for which -0 is 0; ccx 2.24 writes 0.000000E+00 here.
    let deck = std::fs::read_to_string(common::repo_path("tests/decks/c3d8_single_cload.inp"))
        .expect("read deck");
    let deck = deck.replace("*BOUNDARY\n", "*EQUATION\n2\n2,1,1.,1,1,1.\n*BOUNDARY\n");
    let run = common::run_deck("signless_zero", &deck);
    assert!(run.succeeded(), "{}", run.stderr);
    let (dat, frd) = (run.dat_text(), run.frd_text());
    let of_node_2 = dat.lines().find(|line| line.starts_with("         2 "));
    let of_node_2 = of_node_2.expect("node 2 is printed");
    assert!(of_node_2.contains("  0.000000E+00"), "{of_node_2}");
    assert!(!dat.contains("-0.000000E+00"), "{dat}");
    assert!(!frd.contains("-0.00000E+00"), "{frd}");
}

#[test]
fn cpe3() {
    common::assert_deck_matches_ccx("cpe3");
}

#[test]
fn cpe4r() {
    common::assert_deck_matches_ccx("cpe4r");
}

#[test]
fn cax3() {
    common::assert_deck_matches_ccx("cax3");
}

#[test]
fn cax4() {
    common::assert_deck_matches_ccx("cax4");
}

#[test]
fn a_node_of_an_axisymmetric_element_shows_the_mean_until_a_step_uses_it_like_ccx() {
    common::assert_deck_matches_ccx("cax4_later_load");
}

#[test]
fn cax4r() {
    common::assert_deck_matches_ccx("cax4r");
}

#[test]
fn a_preload_that_is_a_force_and_then_held_matches_ccx() {
    common::assert_deck_matches_ccx("pretension_axisymmetric");
}

#[test]
fn cpe6() {
    common::assert_deck_matches_ccx("cpe6");
}

#[test]
fn cpe8r() {
    common::assert_deck_matches_ccx("cpe8r");
}

#[test]
fn cps3() {
    common::assert_deck_matches_ccx("cps3");
}

#[test]
fn cps4r() {
    common::assert_deck_matches_ccx("cps4r");
}

#[test]
fn cps6() {
    common::assert_deck_matches_ccx("cps6");
}

#[test]
fn plane_elements_and_a_solid_are_written_with_their_original_nodes_like_ccx() {
    common::assert_deck_matches_ccx("output_2d");
}

#[test]
fn an_unconverged_step_is_written_on_the_original_nodes_like_ccx() {
    common::assert_failing_deck_matches_ccx(
        "output_2d_fails",
        &["*ERROR in step 1, increment 1: the increment diverged"],
    );
}

#[test]
fn m3d4r() {
    common::assert_deck_matches_ccx("m3d4r");
}

#[test]
fn m3d6() {
    common::assert_deck_matches_ccx("m3d6");
}

/// The expanded nodes have motions without stiffness.
#[test]
fn m3d3() {
    common::assert_deck_matches_ccx("m3d3");
}

#[test]
fn m3d8r_one_element() {
    common::assert_deck_matches_ccx("m3d8r_one_element");
}

#[test]
fn t3d3() {
    common::assert_deck_matches_ccx("t3d3");
}

#[test]
fn t3d3_output_3d() {
    common::assert_deck_matches_ccx("t3d3_output_3d");
}

#[test]
fn the_stress_error_estimate_of_structural_elements_matches_ccx() {
    for family in [
        "plane_strain",
        "plane_stress",
        "axisymmetric",
        "truss",
        "membrane",
    ] {
        for output in ["", "_output_3d"] {
            common::assert_deck_matches_ccx(&format!("error_estimator_{family}{output}"));
        }
    }
}

#[test]
fn a_truss_weighs_four_times_at_a_node_it_shares_with_plane_elements_like_ccx() {
    common::assert_deck_matches_ccx("plane_truss_shared_node");
}

#[test]
fn a_shallow_arch_of_plane_trusses_pushed_down_under_nlgeom_matches_ccx() {
    common::assert_deck_matches_ccx("truss_nlgeom_arch");
}

#[test]
fn a_tripod_of_trusses_pushed_down_under_nlgeom_matches_ccx() {
    common::assert_deck_matches_ccx("truss_nlgeom_tripod");
}

#[test]
fn boundary_fixed_holds_original_nodes_at_their_mean_displacement_like_ccx() {
    common::assert_deck_matches_ccx("cax_boundary_fixed");
    common::assert_deck_matches_ccx("m3d8_boundary_fixed");
}

#[test]
fn an_nlgeom_step_goes_on_from_the_mean_displacement_of_original_nodes_like_ccx() {
    common::assert_deck_matches_ccx("cax_carry_over_nlgeom");
}

#[test]
fn shells_of_every_type_match_ccx() {
    for element_type in ["s3", "s4", "s4r", "s6", "s8", "s8r"] {
        common::assert_deck_matches_ccx(&format!("shell_{element_type}"));
    }
    common::assert_deck_matches_ccx("shell_output_2d");
}

#[test]
fn a_distributing_coupling_on_shells_and_on_beams_matches_ccx() {
    common::assert_deck_matches_ccx("distributing_coupling_shell");
    common::assert_deck_matches_ccx("distributing_coupling_beam");
}

#[test]
fn shells_under_nlgeom_match_ccx() {
    common::assert_deck_matches_ccx("shell_nlgeom");
}

#[test]
fn shells_with_nodal_thickness_match_ccx() {
    common::assert_deck_matches_ccx("shell_nodal_thickness");
}

#[test]
fn shells_with_an_orientation_match_ccx() {
    common::assert_deck_matches_ccx("shell_orientation");
    common::assert_deck_matches_ccx("shell_orientation_curved");
}

#[test]
fn shells_with_an_offset_match_ccx() {
    common::assert_deck_matches_ccx("shell_offset");
    common::assert_deck_matches_ccx("shell_offset_output_2d");
}

#[test]
fn composite_shells_match_ccx() {
    common::assert_deck_matches_ccx("shell_composite");
    common::assert_deck_matches_ccx("shell_composite_output_2d");
    common::assert_deck_matches_ccx("shell_composite_nlgeom");
}

#[test]
fn gravity_on_shells_matches_ccx() {
    common::assert_deck_matches_ccx("shell_gravity");
}

#[test]
fn pressure_on_shells_matches_ccx() {
    common::assert_deck_matches_ccx("shell_pressure");
    common::assert_deck_matches_ccx("shell_pressure_nlgeom");
}

#[test]
fn shells_that_share_nodes_with_a_solid_match_ccx() {
    common::assert_deck_matches_ccx("shell_solid_output_2d");
    common::assert_deck_matches_ccx("shell_solid_output_3d");
}

#[test]
fn rotations_and_moments_on_shells_match_ccx() {
    common::assert_deck_matches_ccx("shell_moment");
    common::assert_deck_matches_ccx("shell_moment_near_normal");
    common::assert_deck_matches_ccx("shell_rotation");
    common::assert_deck_matches_ccx("shell_rotation_steps");
    common::assert_deck_matches_ccx("shell_rotation_nlgeom");
}

#[test]
fn knots_of_shells_match_ccx() {
    common::assert_deck_matches_ccx("shell_knot");
    common::assert_deck_matches_ccx("shell_knot_nlgeom");
    common::assert_deck_matches_ccx("shell_knot_thickness");
    common::assert_deck_matches_ccx("shell_knot_thickness_nlgeom");
}

#[test]
fn knots_of_beams_match_ccx() {
    common::assert_deck_matches_ccx("beam_normal");
    common::assert_deck_matches_ccx("beam_knot_in_plane");
    common::assert_deck_matches_ccx("beam_knot_off_plane");
}

/// Hand-written decks whose reference output is stored ahead of scope: the gate's readers
/// must accept it, and ccx-rs must still reject the deck.
#[test]
fn decks_ahead_of_scope_have_a_readable_reference_and_are_rejected() {
    let reference_dir = common::repo_path("tests/reference");
    for name in common::DECKS_AHEAD_OF_SCOPE {
        common::assert_reference_is_readable(&reference_dir, name);
        assert!(
            !common::run_stored_deck(name).succeeded(),
            "{name} runs now: take it off the list and compare it with ccx"
        );
    }
}

#[test]
fn beams_of_every_type_match_ccx() {
    common::assert_deck_matches_ccx("beam_b31_output_3d");
    common::assert_deck_matches_ccx("beam_b31r_output_2d");
    common::assert_deck_matches_ccx("beam_b32_output_2d");
    common::assert_deck_matches_ccx("beam_b32r_output_3d");
}

#[test]
fn pipes_and_boxes_with_walls_of_different_thickness_match_ccx() {
    common::assert_deck_matches_ccx("beam_pipe_box_output_3d");
}

#[test]
fn beams_that_share_nodes_with_a_solid_match_ccx() {
    common::assert_deck_matches_ccx("beam_solid_output_2d");
}
