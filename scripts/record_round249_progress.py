"""Record the genuinely published243 shared core and safe campaign closeout."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory=ROOT/'research_results/compact_campaign_20261001';current=directory/'round249'
    promotion=json.loads((current/'243_catalog_promotion.json').read_text())
    summary=json.loads((current/'campaign_summary.json').read_text())
    if summary['status']!='complete' or any(job['returncode'] for job in summary['jobs']):
        raise ValueError('successful terminal campaign required')
    preferred=json.loads((current/'polished_preferred.json').read_text())
    progress=dict(format='cryptoqubo.compact-progress.v1',round=249,goal_status='active',
        catalog_promotion=promotion,actual_new_shared_catalog_entries=[243],
        verified_shared_catalog_count=18,source_disjoint_affine_ports=23,shared_physical_ports=14,
        zero_auxiliaries=True,primary_legacy_zero_offset_wrapper_excluded=True,
        decoder_offsets_preserved=True,source_COPY_pairs_removed=9,
        complete_shared_cube_assignments=16384,complete_unit_inverse_pairs=162,
        construction_and_polish='Exact forced alias quotient, all bit-complement gauges, then decoded-semantic12bitcore LP/integer norm/nnz/L1',
        gauge_radius=9,polish_before=preferred['source_score'],polish_after=preferred['best_score'],
        graph_tradeoff='nnz64to60/edges55to54, but L1increases227to243; zero Isingfields/maxJ2.25 remain',
        additional_valid_zero_words=preferred['additional_semantically_valid_zero_words'],
        original_complete_zero_chart_preserved=True,unit_targets_only=True,
        next_attack='Try direct243to729 shared-parent Hensel extension with two ternary high digits (four physical bits), conditional on independently audited parent zero rows. Child unit groups choose ANY valid parent/high-digit representatives, not an internal prefix chart. First verify all486unit pairs and the known243 control; unbounded LP feasibility before integer polish.',
        remaining_open='No uniform practical O(r) compiler; no adapter-inclusive factorization count or hardware embedding claim. Nonunit prime-power targets remain separate work.',
        safety=dict(server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
            hard_memory_bytes=17179869184,high_memory_bytes=12884901888,campaign_swap_max=0,
            child_address_space_bytes=6442450944,cores=6,workers=2,
            sampled_peak_memory_bytes=summary['peak_cgroup_bytes'],
            minimum_system_available_bytes=summary['minimum_system_available_bytes'],
            final_memory_events=summary['final_memory_events'],all_results_and_logs_retrieved=True,
            owned_running_campaigns=0),
        local_shared_targeted_tests=36,unchanged_large4096tests_deselected=2)
    for name,key in [('qubo_mod_n_eq_k.json','main'),('qubo_mod_n_eq_k_shared_decoders.json','shared'),('qubo_mod_n_eq_k_maxQ2.json','maxQ2')]:
        progress[f'current_{key}_JSON_SHA256']=hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
    atomic_json(directory/'catalog_progress_round249.json',progress)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',latest_owned_running_campaigns=0,
        round249_progress_artifact='catalog_progress_round249.json',round249_closeout=progress,
        next_priority_after249=progress['next_attack'],
        current_main_JSON_SHA256=progress['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=progress['current_shared_JSON_SHA256'])
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',new_shared_modulus=243,variables=14,maxQ=9,nnz=60,
        shared_entries=18,owned_running_jobs=0,sampled_peak_MiB=summary['peak_cgroup_bytes']/2**20))


if __name__=='__main__':main()
