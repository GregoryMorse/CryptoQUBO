"""Record terminal measurements and the exact finite512 promotion."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory=ROOT/'research_results/compact_campaign_20261001'
    promotion=json.loads((directory/'round242/control512_promotion.json').read_text())
    summaries={r:json.loads((directory/f'round{r}/campaign_summary.json').read_text()) for r in (242,243)}
    lifts=[json.loads(p.read_text()) for p in sorted((directory/'round243').glob('parent_r*.json'))]
    progress=dict(format='cryptoqubo.compact-progress.v1',rounds=[242,243],goal_status='active',
        catalog_improvement=promotion,
        shared_decoder_formulas_unchanged=True,
        round242=dict(actual_new_frontier_certificates=0,broad_free_representative_lanes=10,
            actual_status='all ten timed out without incumbent; UNKNOWN, not infeasible',
            known512_control_seconds=0.03845457),
        round243=dict(candidates=sum(p['tested'] for p in lifts),
            source_control_only=True,actual_new_frontier_certificates=0,
            scans=[{k:p[k] for k in ('parent_r','child_r','tested','candidate_count','outcomes','seconds')}
                   for p in lifts],
            scope='All one-half-state high-bit weight lifts of these independently verified parent zero charts; not allradixes'),
        safety=dict(server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
            aggregate_memory_max=17179869184,child_address_space_max=6442450944,
            affinity=[122,123,124,125,126,127],workers=2,campaign_swap_max=0,
            peak_bytes={str(r):s['peak_cgroup_bytes'] for r,s in summaries.items()},
            minimum_system_available_bytes=min(s['minimum_system_available_bytes'] for s in summaries.values()),
            all_jobs_returned_zero=all(j['returncode']==0 for s in summaries.values() for j in s['jobs']),
            all_terminal_results_and_logs_retrieved=True),
        next='Technology-seeded two-half-state parent lifts; all high-bit changes of oldweights, not only fixed source weights; unbounded LP before polish',
        no_uniform_linear_compiler_proved=True,no_hardware_success_claim=True)
    atomic_json(directory/'catalog_progress_round242_243.json',progress)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',
        latest_state_compression_campaign_manifest='round244_manifest.json',
        round242_243_progress_artifact='catalog_progress_round242_243.json',
        round242_243_closeout=progress,latest_owned_running_campaigns=0,
        current_main_JSON_SHA256=hashlib.sha256((ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json').read_bytes()).hexdigest())
    ledger['limitations']=[s.replace('nnz53 versus main incumbent51','nnz53 versus the now improved main incumbent50')
                           for s in ledger.get('limitations',[])]
    atomic_json(ledger_path,ledger)
    print(dict(progress='catalog_progress_round242_243.json',candidates=progress['round243']['candidates'],
               promoted=promotion['selected'],goal='active'))


if __name__=='__main__':main()
