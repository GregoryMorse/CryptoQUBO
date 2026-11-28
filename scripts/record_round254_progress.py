"""Close out the verified243 gain and precise complete-domain729 diagnostics."""
from pathlib import Path
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics


def main():
    directory=ROOT/'research_results/compact_campaign_20261001'
    records={}
    for round_number in (249,250,251,253,254):
        current=directory/f'round{round_number}'
        summary=json.loads((current/'campaign_summary.json').read_text())
        if summary['status']!='complete' or any(job['returncode'] for job in summary['jobs']):
            raise ValueError('terminal complete successful infrastructure/controls required')
        if any(f'{name} {value}' not in summary['final_memory_events'] for name,value in
            [('high',0),('max',0),('oom',0),('oom_kill',0)]):
            raise ValueError('unexpected cgroup memory event')
        records[str(round_number)]=dict(status=summary['status'],jobs=summary['jobs'],
            peak_cgroup_bytes=summary['peak_cgroup_bytes'],
            minimum_system_available_bytes=summary['minimum_system_available_bytes'],
            final_memory_events=summary['final_memory_events'],
            complete_results_and_logs_retrieved=True)
    latest={chart:json.loads((directory/'round254'/f'729_{chart}.json').read_text())
        for chart in ('canonical','balanced')}
    for report in latest.values():
        if report['status']!='unresolved' or report['parent_all_decoded_valid_words']!=1096:
            raise ValueError('new certificate or changed census needs explicit independent review')
    leaf=compile_shared_inverse_leaf(243)
    next_attack=(
        'Transfer the COMPLETE decoded-semantic streaming architecture to dyadic parents. '
        'First recover known small64to128/128to256 controls; canonical/balanced lifts alone '
        'are only two choices, so study affine high-bit lift phases, input/output exchange, '
        'and exact inverse-orbit digit bits. Then target512to1024/1024to2048 with one orbit '
        'bit (+3physical bits) at15/18variables. Keep all valid parent representations, '
        'unbounded face LP checks first, exact integer full-cube audits, and the same RAM caps. '
        'Do not extend the canonical729timeout blindly or treat any restricted UNSAT as global.'
    )
    progress=dict(format='cryptoqubo.compact-progress.v1',round=254,goal_status='active',
        genuine_catalog_gain=dict(modulus=243,physical_variables=14,auxiliary_bits=0,
            metrics=metrics(leaf),source_disjoint_affine_variables=23,unit_pairs=162,
            complete_assignments_verified=16384,shared_catalog_only=True,
            main_and_strict_maxQ2_unchanged=True,unit_targets_only=True,
            adapters_factor_ranges_embeddings_excluded=True,uniform_recurrence_proved=False),
        semantic_correction=dict(parent_existing_zeros=256,parent_all_valid_words=1096,
            canonical_child_valid_representatives=5820,balanced_child_valid_representatives=5913,
            complete_child_unit_groups=486,
            old_parent_zero_chart_model_was_restricted=True,
            corrected_master_rows=17536,complete_cube_assignments=262144,
            memory_bounded_streaming_separation=True,maximum_cut_batch=256,oracle_chunk=1024),
        measured_peak_memory_reduction=float(records['253']['peak_cgroup_bytes']/records['254']['peak_cgroup_bytes']),
        latest729_outcomes={chart:dict(status=report['status'],seconds=report['seconds'],
            joint_numeric_status=report['stages'][-1]['numeric_status'],
            joint_solutions=report['stages'][-1]['solutions'],
            interpretation=('Timeout with no incumbent; open' if chart=='canonical' else
                'Solver-reported infeasible relaxed ANY master for this decoder pair; no exported exact/global proof'))
            for chart,report in latest.items()},
        dense_round253_outcome='Fixed faces time out; joint models hit SoftMemLimit2GiB, not mathematical infeasibility.',
        prepared_round252_not_launched=True,all_owned_campaigns_terminal=True,
        owned_running_campaigns=0,local_targeted_tests_passed=48,unchanged_large4096_tests_deselected=2,
        server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
        enforced_aggregate_memory_bytes=16*2**30,enforced_high_memory_bytes=12*2**30,
        child_address_space_bytes=6*2**30,campaign_swap_max=0,workers=2,affinity_cores=6,
        campaigns=records,next_priority=next_attack,
        open_result='No verified729leaf and no practical all-width linear sparse bounded-coefficient compiler yet.')
    for name,key in [('qubo_mod_n_eq_k.json','main'),('qubo_mod_n_eq_k_shared_decoders.json','shared'),('qubo_mod_n_eq_k_maxQ2.json','maxQ2')]:
        progress[f'current_{key}_JSON_SHA256']=hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
    atomic_json(directory/'catalog_progress_round254.json',progress)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',latest_owned_running_campaigns=0,
        round254_progress_artifact='catalog_progress_round254.json',round254_closeout=progress,
        next_priority_after254=next_attack,
        current_main_JSON_SHA256=progress['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=progress['current_shared_JSON_SHA256'])
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',new_shared243=metrics(leaf),new729_entries=0,
        streaming_peak_MiB=records['254']['peak_cgroup_bytes']/2**20,
        memory_reduction=progress['measured_peak_memory_reduction'],owned_running_jobs=0))


if __name__=='__main__':main()
