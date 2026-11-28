"""Run the explicitly listed compiler regression panel (not nested -c args)."""
from pathlib import Path
import argparse
import json
import subprocess
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--receipt', type=Path, required=True); a = p.parse_args()
    manifest = json.loads(Path('research_results/compact_campaign_20261001/round1796_manifest.json').read_bytes())
    args = [v for v in manifest['jobs'][-1]['args'] if not v.startswith('--junitxml=')]
    if args[:3] != ['-m', 'pytest', '-q']:
        raise ValueError('explicit pytest baseline required, never append tests to a nested Python -c')
    files = [
        'source_objective_energy', 'pure_state_prefix_shears', 'decoder_spectator_quotient',
        'joint_cyclic_inverse_cell', 'collective_spectator_energy', 'affine_inverse_radix_family',
        'cyclic_geometry_benders', 'cnf_cyclic_zero_master', 'majority_cell_orientation',
        'half_weight_mux_recoding', 'majority_relation_cones', 'selector_value_recoding',
        'binary_fiber_cell_lp', 'branch_carry_recipes', 'one_carry_response_band',
        'zero_chart_dyadic_lift', 'bounded_four_cell_join', 'affine_count_circuit',
        'large_shared_certificate_api', 'free_high_orbit_proof', 'majority_count_program',
        'count_program_dyadic_lift', 'mixed_majority_mux_recognition',
        'weighted_affine_mux_residual', 'count_program_specialization', 'count_state_retirement',
        'boolean_readout_module', 'collective_count_replacement', 'promised_terminal_relation',
        'majority_butterfly_cell', 'certified_cell_program', 'butterfly_rewriter',
        'affine_port_dyadic_lift', 'promised_counter_cell', 'compact_four_cell_join',
        'parity_pair_coordinates', 'parity_pair_composition', 'sparse_xor_cell_selection',
        'affine_port_lift_certificate', 'fixed_cell_portfolio', 'syndrome_exchange',
        'cascaded_port_dyadic_lift', 'certified_cell_gauge', 'majority_polarity_ports','majority_state_rechart','quaternary_carry_fit','sparse_energy_replay','count_parity_symmetry','two_output_count_slab','ten_input_relation_cell','joint_output_difference_screen']
    for name in files:
        path = f'tests/test_{name}.py'
        if path not in args:
            args.append(path)
    for name in ('general_count_dyadic_lift','binary_minor_count_range','independent_count_roots',
                 'two_count_clique_linearization','count_clique_geometry','redundant_count_mod4','lazy_count_band_master',
                 'count_retirement_geometry','target_count_template_geometry','conditional_count_augmentation',
                 'lazy_binary_minor_range','count_wire_trace','boolean_count_decomposition','count_label_orbit',
                 'count_label_choice','count_bank_cover','count_cell_cosets','binary_count_packets',
                 'parity_majority_labels','modular_root_packet_audit','three_cell_cosets','gray_count_range',
                 'gapped_count_geometry','projected_gray_geometry','projected_gray_checkpoint',
                 'non_dyadic_count_packets','bridge_count_band','bridge_band_oracle',
                 'bridge_band_phase_master','bridge_minor_range','weighted_range_cnf','bridge_pair_oracle',
                 'bridge_odd_half_geometry','three_count_wire_completion','weighted_count_wire_completion',
                 'ternary_readout_geometry','costed_cell_cosets','affine_boolean_bank_audit',
                 'sequential_count_block_lift','cascaded_counter_cells','gated_affine_readout',
                 'ambiguous_counter_majority','count_coordinate_perturbation','parallel_majority_counter',
                 'free_readout_and_cells','bulk_free_readout_cells','binary_counter_signature','quadratic_carry_chart',
                 'current_care_technology','parity_majority_macros','parity_factor_network',
                 'short_parity_product_synthesis','count_parity_transfer','shared_parity_gate_mapper',
                 'gate_plane_selection','inverse_chart_cell_transport','count_cell_mixed_cover',
                 'prescribed_count_high_bit','dyadic_inverse_derivative','count_prefix_cell_cover',
                 'prescribed_count_top','warm_threshold_bank','threshold_trade_cache',
                 'quadratic_moment_screen','fixed_branch_gray_band','band_variance_geometry','parity_phase_spectrum',
                 'affine_interval_projection','cubic_star_count_compiler',
                 'grouped_affine_carry','three_output_count_projection','joint_count_phase_sat',
                 'composed_count_packets','count_relation_ports','integer_domain_cell',
                 'count_relation_certificate','count_block_triples','nested_count_gate',
                 'optimal_count_gate','three_input_parity_cells','count_technology_synthesis',
                 'count_bank_coefficient_selection','count_bank_selection_mip','feature_group_benders',
                 'feature_relation_certificate','new_count_feature_master','one_new_count_geometry',
                 'conditional_new_count_pair','quadratic_native_xor','characteristic_odd_triple',
                 'incremental_characteristic_master','direct_binary_minor_mip','bounded_syndrome_cover',
                 'symbolic_count_range_oracle','admitted_count_source','symbolic_count_geometry',
                 'higher_count_geometry','count_readout_decomposition','count_parity_variant_pool','count_mask_orbit',
                 'count_mask_span_cover','bounded_next_carry_profile','streamed_count_context','streamed_count_dyadic_lift','paired_count_span','dual_guided_count_directions','subspace_pair_count_master','refreshed_count_source','fixed_chart_coefficient_dual','odd_count_characteristic','count_parity_coset_range','characteristic_majority_bank','streamed_count_cell_cover','fixed_pair_count_geometry','count_class_wing_geometry','count_wing_rank_factor','binary_rank_symmetrizer','count_enrichment_spaces','count_pair_span_lifting','canonical_count_pair_geometry','medium_NAE_decoder_proposals','lowerQ_parent_lookahead','streamed_prefix_context'):
        path = f'tests/test_{name}.py'
        if path not in args:
            args.append(path)
    args.append('tests/test_streamed_sequential_count_lift.py')
    args.append('tests/test_ordered_count_identity.py')
    args.append('tests/test_streamed_counter_prefix.py')
    args.append('tests/test_streamed_word_prefix.py')
    args.append('tests/test_any_section_benders.py')
    args.append('tests/test_lazy_fixed_chart_lp.py')
    args.append('tests/test_count_word_join.py')
    args.append('tests/test_lazy_any_chart.py')
    args.append('tests/test_medium_farkas_recovery.py')
    args.append('tests/test_rational_boolean_coordinates.py')
    args.append('tests/test_exact_quadratic_vertex_recovery.py')
    args.append('tests/test_real_coordinate_admission.py')
    args.append('tests/test_coordinate_refresh_source.py')
    args.append('tests/test_boolean_numerator_projection.py')
    args.append('tests/test_real_coordinate_conflict_replay.py')
    args.append('tests/test_capped_quadratic_conflict.py')
    args.append('tests/test_collective_boolean_coordinates.py')
    args.append('tests/test_inverse_witness_groups.py')
    args.append('tests/test_mandatory_witness_relaxation.py')
    args.append('tests/test_soft_witness_coefficient_search.py')
    args.append('tests/test_mandatory_ANY_scalar_audit.py')
    args.append('tests/test_complement_witness_mutations.py')
    args.append('tests/test_post_feasibility_coefficient_targets.py')
    args.append('tests/test_witness_orbit_admission.py')
    args.append('tests/test_witness_orbit_refresh_source.py')
    args.append('tests/test_wide_arithmetic_coordinate_lineage.py')
    args.append('tests/test_arithmetic_unit_sections.py')
    args.append('tests/test_modular_arithmetic_basis.py')
    args.append('tests/test_signed_count_coordinates.py')
    args.append('tests/test_arithmetic_lineage_certificate.py')
    args.append('tests/test_arithmetic_lineage_refresh_source.py')
    args.append('tests/test_arithmetic_polish_refresh_source.py')
    args.append('tests/test_arithmetic_ANY_frontier.py')
    args.append('tests/test_joint_decoder_group_coordinates.py')
    args.append('tests/test_mixed_operand_radix_chart.py')
    args.append('tests/test_local_pair_section_master.py')
    args.append('tests/test_medium_decoder_equivalence.py')
    args.append('tests/test_context_cut_screen.py')
    args.append('tests/test_active_context_cuts.py')
    args.append('tests/test_exact_local_min_projection.py')
    args.append('tests/test_dyadic_affine_cell_fit.py')
    args.append('tests/test_semantic_cell_replacement.py')
    args.append('tests/test_dyadic_cell_pair_join.py')
    args.append('tests/test_popcount_relation_cell.py')
    args.append('tests/test_dyadic_readout_witness.py')
    args.append('tests/test_popcount_affine_cell_catalog.py')
    args.append('tests/test_popcount_quotient_lift.py')
    args.append('tests/test_carry_degree_quotient.py')
    args.append('tests/test_unit_power_charts.py')
    args.append('tests/test_translated_inverse_cells.py')
    args.append('tests/test_zero_field_relation_cells.py')
    args.append('tests/test_relation_cell_replacement.py')
    args.append('tests/test_six_cell_pair_graphs.py')
    args.append('tests/test_local_function_scope.py')
    args.append('tests/test_affine_relation_ports.py')
    args.append('tests/test_arithmetic_graph_cells.py')
    args.append('tests/test_multioutput_relation_catalog.py')
    args.append('--junitxml=' + str(a.receipt))
    return subprocess.run([sys.executable, *args]).returncode


if __name__ == '__main__':
    raise SystemExit(main())
