"""Record terminal exchanged/sum-coordinate searches without inflating results."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory=ROOT/'research_results/compact_campaign_20261001'
    closeouts=[]
    for number in (245,246):
        current=directory/f'round{number}'
        summary=json.loads((current/'campaign_summary.json').read_text())
        if summary['status']!='complete':raise ValueError('terminal campaign summary required')
        reports=[]
        for path in sorted(current.glob('*.json')):
            if path.name=='campaign_summary.json':continue
            record=json.loads(path.read_text())
            if 'tested' not in record:continue
            reports.append(dict(file=path.name,**{k:record[k] for k in
                ('parent_r','tested','candidate_count','outcomes','seconds','status')},
                certificates=len(record.get('certificates',[])),control=path.name.startswith('control')))
        closeouts.append(dict(round=number,reports=reports,
            no_global_infeasibility_proved=True,public_catalog_mutated=False,
            safety=dict(server='157.181.172.78',never_use_server='157.181.172.80',
                hard_memory_bytes=17179869184,high_memory_bytes=12884901888,swap_max=0,
                child_address_space_bytes=6442450944,cores=6,workers=2,
                peak_memory_bytes=summary['peak_cgroup_bytes'],
                minimum_system_available_bytes=summary['minimum_system_available_bytes'],
                final_memory_events=summary['final_memory_events'],
                all_terminal_results_and_logs_retrieved_locally=True),
            jobs=summary['jobs']))
    progress=dict(format='cryptoqubo.compact-progress.v1',round=246,goal_status='active',
        closeouts=closeouts,local_targeted_tests_passed=66,
        current_catalog_counts_not_an_allwidth_proof=True,
        sum_coordinate_identity='s=a+b+d-2c; c=(a+b+d-s)/2, c=Maj(a,b,d)',
        exact_decoder_recoding_tested_including_nested_quarter_coefficients=True,
        feasibility_before_coefficient_polish=True,
        next_priority='Use actual feasible-certificate structure if found; otherwise diagnose failure of the carry-to-sum grammar before any wider or longer rerun.',
        remaining_open='A practical solver-free all-width compact O(r) inverse compiler and its complete factor-range/interface cost.')
    for name,key in [('qubo_mod_n_eq_k.json','main'),('qubo_mod_n_eq_k_shared_decoders.json','shared'),('qubo_mod_n_eq_k_maxQ2.json','maxQ2')]:
        progress[f'current_{key}_JSON_SHA256']=hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
    atomic_json(directory/'catalog_progress_round246.json',progress)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',latest_owned_running_campaigns=0,
        round246_progress_artifact='catalog_progress_round246.json',round246_closeout=progress,
        next_priority_after246=progress['next_priority'],
        current_main_JSON_SHA256=progress['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=progress['current_shared_JSON_SHA256'])
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',rounds=[245,246],owned_running_campaigns=0,
        frontier_certificates=sum(p['certificates'] for c in closeouts for p in c['reports'] if not p['control'])))


if __name__=='__main__':main()
