"""Record independently completed lift/recognition campaigns and public gains."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_binary_controller_leaf,metrics


def main():
    directory=ROOT/'research_results/compact_campaign_20261001'
    campaigns={}
    for number in range(255,260):
        summary=json.loads((directory/f'round{number}/campaign_summary.json').read_text())
        if summary['status']!='complete' or any(j['returncode'] for j in summary['jobs']):
            raise ValueError('all owned batches must be terminal and retrieved')
        campaigns[str(number)]=summary
    control=compile_shared_binary_controller_leaf(128)
    signatures={}
    for name in ('512_f5.json','1024_f5.json'):
        record=json.loads((directory/'round259'/name).read_text())
        if not record['completed_all_windows'] or len(record['recognized_windows'])!=1:
            raise ValueError('complete unique five-coordinate signatures required')
        signatures[str(record['modulus'])]=record['recognized_windows'][0]
    if signatures['512']['xor_truth_table']!=signatures['1024']['xor_truth_table']:
        raise AssertionError('claimed transferable signature differs')
    primitives=json.loads((ROOT/'sat_qubo/data/qubo_dyadic_affine_carry_cells_maxQ2.json').read_text())
    report=dict(format='cryptoqubo.compact-progress.v1',round=259,goal_status='active',
        useful_published_gains=dict(
            binary128_alternative=dict(physical_variables=7,auxiliary_bits=0,metrics=metrics(control),
                unit_pairs=64,complete_cube_assignments=128,controller_modulo_adapter_variables=0,
                ordinary_primary_chart_unchanged=True,quality_tied_interface_improvement_not_count_gain=True),
            affine_carry_primitive_catalog=dict(affine_classes=16,three_input_truth_tables=256,
                maximum_new_nonconstant_radix_states=2,maximum_cell_coefficient=2,
                source='sat_qubo/data/qubo_dyadic_affine_carry_cells_maxQ2.json',
                not_an_observable_output_XOR_gate=True,assembled_coefficient_accumulation_not_controlled=True,
                not_an_allwidth_inverse_or_factoring_compiler=True)),
        joint_phase_orbit_model=dict(complete_semantic_parent_domain=True,
            all_affine_high_lifts_searched_jointly=True,old_zero_chart_not_required=True,
            free_inverse_orbit_bits=1,corrector_states=2,
            known128_and256_controls_integer_verified=True,
            master_positive_control_integer_verified=True,
            frontier512_1024_2048_no_incumbents_within_limits=True,
            timeout_is_not_infeasibility=True),
        exact_inherited_chart_recognition=dict(
            three_four_coordinate_windows_failed_for512_1024_2048=True,
            unique_five_coordinate_signatures=signatures,
            common_truth_table_decimal=56190271,common_truth_table_hex='0x0359653f',
            complete_five_and_six_coordinate_scans_failed_for2048=True,
            negative_scope='fixed published parent zero chart; no global QUBO lower bound',
            no_signature_is_published_as_a_leaf=True,
            exploratory_kernel_only_diagnostic='H5 is not signed-symmetric modulo its five raw affine inputs, nor XOR of two AND2/Maj3 cells in a two-gate cascade. This diagnostic excludes free nonlinear old-state context and is NOT a cell/leaf infeasibility result.'),
        targeted_local_tests_passed=57,unchanged_large4096_tests_deselected=2,
        campaigns=campaigns,all_owned_batches_terminal=True,owned_running_campaigns=0,
        complete_results_and_logs_retrieved=True,
        maximum_sampled_aggregate_memory_bytes=max(v['peak_cgroup_bytes'] for v in campaigns.values()),
        minimum_system_available_bytes=min(v['minimum_system_available_bytes'] for v in campaigns.values()),
        enforced_aggregate_memory_bytes=16*2**30,enforced_high_memory_bytes=12*2**30,
        child_address_space_bytes=6*2**30,campaign_swap_max=0,workers=2,affinity_cores=6,
        execution_server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
        no_new2048_leaf_or_uniform_linear_compiler_yet=True,
        next_priority='Use the identicalH5 signature at512/1024 as ONE small multi-output cell target, not two full modular-leaf MILPs. First unbounded LP zero-face probes, then a5-input/2-output ANY graph on128assignments with optional affine phase freedom; recover integer and independently verify. If the bare cell fails or stalls, add existing nonlinear state contexts from the parent QUBO Markov boundary and use exact parent-penalty restoration for conditional cells. Kernel-only negatives do not exclude contextual cells. Also seed phase-specific conditional/global LPs using the recognized high-lift phases; the earlier joint model only tested allzero/allone fixed faces. For2048 test explicit low seven-input windows or retire/rechart redundant old state pairs; do not just lengthen blind18-variable searches.')
    for name,key in (
        ('qubo_mod_n_eq_k.json','current_main_JSON_SHA256'),
        ('qubo_mod_n_eq_k_maxQ2.json','current_maxQ2_JSON_SHA256'),
        ('qubo_mod_n_eq_k_shared_decoders.json','current_shared_JSON_SHA256'),
        ('qubo_dyadic_affine_carry_cells_maxQ2.json','current_carry_cells_JSON_SHA256')):
        report[key]=hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
    progress=directory/'catalog_progress_round259.json';atomic_json(progress,report)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',
        current_main_JSON_SHA256=report['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=report['current_shared_JSON_SHA256'],
        round255_to259_progress_artifact=progress.name,
        round255_to259_closeout=report,next_priority_after259=report['next_priority'],
        latest_state_compression_campaign_manifest='round259_manifest.json')
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',binary128_variant=True,affine_Q2_classes=16,
        common_five_input_signature='0x0359653f',peak_bytes=report['maximum_sampled_aggregate_memory_bytes'],
        owned_running_campaigns=0,progress=str(progress)))


if __name__=='__main__':main()
