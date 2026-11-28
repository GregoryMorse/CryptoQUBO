"""Archive terminal small-chart campaigns and their exact catalog sources."""
from pathlib import Path
import argparse
import json
import re
import subprocess
import sys
import zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def require_terminal_campaign(report,number):
    """Inspect the recorded cgroup's actual unit, not a guessed date prefix."""
    unit=Path(report['limits']['path']).name
    if not re.fullmatch(r'cryptoqubo-compact-\d{8}-r'+str(number)+r'\.service',unit):
        raise ValueError('campaign report does not bind the requested systemd unit')
    state=subprocess.check_output(['systemctl','--user','show',unit,'-p','ActiveState','--value'],text=True).strip()
    if state not in('inactive','failed'):raise ValueError('campaign is not terminal')
    return unit


def run(output,rounds,promotion_path=None,forensic_rounds=(),prior_publications=()):
    base=ROOT/'research_results/compact_campaign_20261001'
    output=output.resolve();output.parent.mkdir(parents=True,exist_ok=True)
    receipt=output.with_suffix('.receipt.json')
    if output.exists()or receipt.exists():raise ValueError('immutable evidence archive already exists')
    files=[];summaries=[];forensic=[]
    for number in rounds:
        folder=base/f'round{number}'
        report=json.loads((folder/'campaign_summary.json').read_bytes())
        require_terminal_campaign(report,number)
        if report['status']!='complete'or any(j['returncode']for j in report['jobs']):
            raise ValueError('campaign did not complete all jobs successfully')
        files.extend(p for p in folder.rglob('*')if p.is_file())
        files.append(base/f'round{number}_manifest.json');summaries.append(report)
    for number in forensic_rounds:
        folder=base/f'round{number}';report=json.loads((folder/'campaign_summary.json').read_bytes())
        require_terminal_campaign(report,number)
        files.extend(p for p in folder.rglob('*')if p.is_file());files.append(base/f'round{number}_manifest.json')
        summaries.append(report);forensic.append(dict(round=number,status=report['status'],jobs=report['jobs']))
    for number,name in((1470,'nae_decoder_merge_proposals.json'),(1475,'promotion.json'),
        (1477,'next_NAE_proposals.json'),(1480,'promotion.json'),
        (1481,'third_generation_proposals.json'),(1485,'portfolio_proposals.json')):
        files.append(base/f'round{number}'/name)
    sources=(
        'sat_qubo/shared_inverse_leaf.py','sat_qubo/ternary_unit_chart.py','sat_qubo/modular_qubo.py',
        'scripts/polish_streaming_fixed_leaf.py','scripts/audit_partial_alias_candidate.py',
        'scripts/probe_exact_signed_trit_two_state_cell.py','scripts/proof_streaming.py',
        'scripts/propose_signed_NAE_decoder_merges.py','scripts/probe_small_NAE_merge_charts.py',
        'scripts/publish_small_NAE_chart_gains.py','scripts/audit_small_chart_ANY_obstructions.py',
        'scripts/probe_small_chart_ANY_sections.py','scripts/probe_shared_prime_power_lift.py',
        'scripts/archive_small_chart_evidence.py','scripts/regenerate_shared_inverse_leaf_catalog.py',
        'tests/test_signed_NAE_decoder_proposals.py','tests/test_small_chart_mandatory_fibers.py',
        'tests/test_small_NAE_merge_charts.py','tests/test_small_NAE_catalog_frontier.py',
        'tests/test_finite_signed_unit729_circuit.py','tests/test_signed_trit_product_and_243_circuit.py')
    files.extend(ROOT/p for p in sources)
    files.extend(ROOT/p for p in(
        'compiler/affine_qubo_elimination.py','scripts/census_affine_source_eliminations.py',
        'scripts/compile_affine_source_quotients.py','scripts/propose_Boolean_affine_decoder_merges.py',
        'scripts/publish_affine_quotient_frontiers.py','tests/shared_inverse_ancestor_fixtures.py',
        'tests/test_affine_qubo_elimination.py','tests/test_Boolean_affine_decoder_merges.py'))
    files.extend(ROOT/p for p in('scripts/seed_verified_disjoint_inverse_parents.py',
        'scripts/probe_legacy_prime_coordinate_frontier.py','scripts/polish_selected_coordinate_frontier.py',
        'scripts/publish_verified_coordinate_frontiers.py','tests/test_legacy_inverse_parent_bridge.py',
        'tests/test_shared_catalog_regeneration.py'))
    files.extend(ROOT/p for p in('scripts/publish_compact_ternary_frontier.py',
        'scripts/publish_signed_trit_circuit_gain.py','scripts/promote_round244_1024.py'))
    files.extend(ROOT/p for p in('compiler/modular_boolean_dictionary.py',
        'scripts/propose_modular_dictionary_bases.py','tests/test_modular_boolean_dictionary.py'))
    files.extend(ROOT/p for p in('compiler/finite_inverse_cells.py','tests/test_finite_inverse_cells.py',
        'tests/test_coordinate_frontier_publication.py'))
    files.extend(ROOT/p for p in('compiler/relation_cell_cover.py','tests/test_relation_cell_cover.py'))
    files.extend(ROOT/p for p in('scripts/analyze_complete_affine_root_network.py',
        'tests/test_complete_affine_root_network.py'))
    files.extend(ROOT/p for p in('scripts/verify_prime_root_network_evidence.py',
        'compiler/finite_relation_cells.py','compiler/data/six_coordinate_facets.npz',
        'compiler/data/six_coordinate_relation_cells.json'))
    files.extend(ROOT/p for p in('compiler/affine_decoder_equivalence.py','compiler/dyadic_boolean_dictionary.py',
        'scripts/search_unique_collective_frontier.py','scripts/propose_dyadic_dictionary_bases.py',
        'scripts/propose_scaled_dyadic_dictionary_bases.py','scripts/propose_scaled_cyclic_decoder_folds.py',
        'tests/test_affine_decoder_equivalence.py','tests/test_dyadic_boolean_dictionary.py',
        'tests/test_unique_collective_frontier.py'))
    files.extend(ROOT/p for p in('scripts/probe_small_chart_cube_sat_lp.py','scripts/propose_minimum_support_dictionary.py',
        'scripts/polish_native_shared_zero_lattice.py','scripts/search_dyadic_sat_lp_any.py',
        'scripts/generate_dyadic_parity_cube_cuts.py','scripts/recover_dyadic_zero_lattice.py',
        'scripts/recondition_leaf_integer_lattice.py','scripts/probe_collective_rechart_teacher.py',
        'tests/test_small_chart_cube_sat_lp.py','tests/test_minimum_support_dictionary.py',
        'tests/test_native_shared_lattice_polish.py'))
    files.extend(ROOT/p for p in('scripts/search_dictionary_support_feedback.py',
        'tests/test_dictionary_support_feedback.py'))
    files.extend(ROOT/p for p in('scripts/solve_active_native_chart.py',
        'tests/test_active_native_chart.py'))
    files.extend(ROOT/p for p in('compiler/prime_inverse_cube_geometry.py',
        'scripts/audit_prime_inverse_variable_bounds.py','tests/test_prime_inverse_cube_geometry.py'))
    files.extend(ROOT/p for p in('compiler/finite_field_support.py','scripts/search_prime_field_span_master.py',
        'tests/test_finite_field_support.py','tests/test_prime_field_span_master.py','tests/test_coordinate_portfolio_polish.py'))
    files.extend(ROOT/p for p in('scripts/search_source_coordinate_extensions.py',
        'scripts/search_paired_source_extensions.py','tests/test_source_coordinate_extensions.py',
        'tests/test_paired_source_extensions.py'))
    files.extend(ROOT/p for p in('scripts/probe_Q2_parent_native_projections.py',
        'tests/test_Q2_parent_native_projections.py'))
    files.extend(ROOT/p for p in('scripts/probe_rank_two_coordinate_windows.py',
        'tests/test_rank_two_coordinate_windows.py','scripts/probe_repeated_coordinate_lifts.py',
        'tests/test_repeated_coordinate_lifts.py','scripts/probe_window_ANY_frontier.py',
        'tests/test_window_ANY_frontier.py'))
    files.extend(ROOT/p for p in('compiler/dyadic_coordinate_windows.py',
        'scripts/probe_dyadic_coordinate_windows.py','tests/test_dyadic_coordinate_windows.py'))
    files.extend(ROOT/p for p in('scripts/probe_native_energy_ANY.py',
        'scripts/search_dyadic_smaller_digit_faces.py','tests/test_native_energy_ANY.py',
        'tests/test_unfrozen_energy_faces.py'))
    files.extend(ROOT/p for p in('compiler/fiber_response_geometry.py',
        'scripts/probe_canonical_native_sections.py','tests/test_fiber_response_geometry.py',
        'tests/test_canonical_native_sections.py','compiler/fiber_threshold_classes.py',
        'compiler/fiber_response_preferences.py','scripts/native_threshold_oracle.py',
        'scripts/search_threshold_native_frontier.py','scripts/search_conditional_scalar_carry.py',
        'tests/test_fiber_threshold_classes.py','tests/test_threshold_filtered_native_ANY.py',
        'tests/test_threshold_native_frontier.py','tests/test_fiber_response_preferences.py',
        'tests/test_small_chart_evidence_unit_binding.py'))
    prior_summaries=output.parent/'before_summary_sync'
    if prior_summaries.exists():files.extend(p for p in prior_summaries.rglob('*')if p.is_file())
    files.extend(ROOT/'sat_qubo/data'/name for name in(
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_shared_decoders.json','qubo_mod_n_eq_k_shared_decoders.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt'))
    promotion_path=promotion_path.resolve()if promotion_path else base/'round1480/promotion.json'
    files.append(promotion_path)
    files.extend(promotion_path.parent.glob('*.json'))
    files.extend(promotion_path.parent.glob('*.xml'))
    for name in('catalog_before_affine_quotient_frontiers','catalog_before_coordinate_frontiers'):
        prior_catalogs=promotion_path.parent/name
        if prior_catalogs.exists():files.extend(p for p in prior_catalogs.rglob('*')if p.is_file())
    for prior in prior_publications:
        prior=prior.resolve()
        if not prior.is_file():raise ValueError('missing prior publication receipt')
        files.extend(p for p in prior.parent.rglob('*')if p.is_file()and p.suffix in('.json','.txt','.xml'))
    promotion=json.loads(promotion_path.read_bytes())
    for name,expected in promotion['protected_catalog_hashes_unchanged'].items():
        if file_sha256(ROOT/'sat_qubo/data'/name)!=expected:raise ValueError('protected catalog changed')
    if file_sha256(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json')!=promotion['new_shared_sha256']:
        raise ValueError('catalog differs from independently replayed publication')
    if 'new_shared_maxQ2_sha256'in promotion and file_sha256(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_maxQ2.json')!=promotion['new_shared_maxQ2_sha256']:
        raise ValueError('Q2 profile differs from independently replayed publication')
    rows=[dict(path=p.resolve().relative_to(ROOT).as_posix(),bytes=p.stat().st_size,
        sha256=file_sha256(p))for p in sorted(set(files))]
    if sum(r['bytes']for r in rows)>256*2**20:raise ValueError('unexpectedly large evidence bundle')
    with zipfile.ZipFile(output,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as archive:
        for row in rows:archive.write(ROOT/row['path'],row['path'])
        archive.writestr('MANIFEST.json',json.dumps(dict(files=rows),indent=2))
    result=dict(status='terminal_small_chart_evidence_archived',archive=output.name,
        sha256=file_sha256(output),bytes=output.stat().st_size,members=len(rows),
        rounds=rounds,all_gated_jobs_successful=True,additional_forensic_rounds=forensic,
        prior_publication_receipts=[p.resolve().relative_to(ROOT).as_posix()for p in prior_publications],
        all_jobs_successful=all(not j['returncode']for r in summaries for j in r['jobs']),
        maximum_campaign_peak_bytes=max(r['peak_cgroup_bytes']for r in summaries),
        minimum_system_available_bytes=min(r['minimum_system_available_bytes']for r in summaries),
        all_memory_events_zero=all('oom 0' in r['final_memory_events']and 'oom_kill 0' in r['final_memory_events']
            and 'max 0' in r['final_memory_events']for r in summaries),
        uniform_linear_recurrence_proved=False)
    atomic_json(receipt,result);print(json.dumps(result),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--rounds',type=int,nargs='+',required=True)
    p.add_argument('--promotion',type=Path)
    p.add_argument('--forensic-rounds',type=int,nargs='*',default=[])
    p.add_argument('--prior-publication',type=Path,action='append',default=[])
    a=p.parse_args();run(a.output,a.rounds,a.promotion,a.forensic_rounds,a.prior_publication)
