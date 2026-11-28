"""Close out finite two-state scans and genuine1024 coefficient promotions."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory=ROOT/'research_results/compact_campaign_20261001';current=directory/'round244'
    promotion=json.loads((current/'1024_catalog_promotion.json').read_text())
    summary=json.loads((current/'campaign_summary.json').read_text())
    scans=[json.loads(p.read_text()) for p in sorted(current.glob('parent_r*.json'))]
    progress=dict(format='cryptoqubo.compact-progress.v1',round=244,goal_status='active',
        catalog_promotion=promotion,scans=[{k:p[k] for k in ('parent_r','tested','candidate_count','outcomes','seconds')} for p in scans],
        frontier_numerical_exclusions=16384,global_infeasibility_proved=False,
        independent_integer_shared_cube_audit_assignments=32768,unit_pairs=512,
        gauge_census_assignments=32768,gauge_minimum_count=192,
        remaining_open='No practical all-width O(r) compiler proved; dyadic2048/4096 counts unchanged',
        graph_tradeoff='1024 shared maxQ4to2 and maxJ1to0.5, but edges29to40; new embeddings not measured',
        next_attack='Replace earlier state coordinates jointly, not preserve every old majority. Candidate: controlled exchanges of equal-weight parent fields preserve decoder sums exactly; remaining-domain LP then full semantic separator. This is a proposal, not a theorem.',
        safety=dict(server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
            hard_memory_bytes=17179869184,campaign_swap_max=0,cores=6,workers=2,
            peak_memory_bytes=summary['peak_cgroup_bytes'],
            minimum_system_available_bytes=summary['minimum_system_available_bytes'],
            final_memory_events=summary['final_memory_events'],
            all_terminal_results_and_logs_retrieved_locally=True,owned_running_campaigns=0),
        final_local_targeted_tests=66,better_existing_shared_catalog_points_preserved_on_regeneration=True,
        main_and_shared_JSON_TXT_regenerated_together=True)
    atomic_json(directory/'catalog_progress_round244.json',progress)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',latest_owned_running_campaigns=0,
        round244_progress_artifact='catalog_progress_round244.json',round244_closeout=progress,
        next_priority_after244=progress['next_attack'],
        current_main_JSON_SHA256=hashlib.sha256((ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json').read_bytes()).hexdigest(),
        current_shared_decoder_JSON_SHA256=hashlib.sha256((ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json').read_bytes()).hexdigest())
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',shared1024_Q=2,legacy1024_nnz=70,owned_running_jobs=0))


if __name__=='__main__':main()
