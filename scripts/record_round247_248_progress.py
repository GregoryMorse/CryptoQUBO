"""Close out failed restricted recodings, keeping the research goal active."""
from pathlib import Path
import sys
import json
import hashlib
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory=ROOT/'research_results/compact_campaign_20261001';closeouts=[]
    for number in (247,248):
        current=directory/f'round{number}';summary=json.loads((current/'campaign_summary.json').read_text())
        if summary['status']!='complete':raise ValueError('terminal summary required')
        rows=[]
        for path in sorted(current.glob('*.json')):
            if path.name=='campaign_summary.json':continue
            data=json.loads(path.read_text())
            if 'tested' not in data:continue
            row={k:data[k] for k in ('parent_r','tested','candidate_count','outcomes','status','seconds')}
            row.update(file=path.name,control=path.name.startswith('control'),
                certificates=len(data.get('certificates',[])))
            rows.append(row)
        closeouts.append(dict(round=number,reports=rows,
            frontier_candidates_tested=sum(p['tested'] for p in rows if not p['control']),
            frontier_certificates=sum(p['certificates'] for p in rows if not p['control']),
            all_frontier_scans_complete=all(p['status']=='complete' for p in rows if not p['control']),
            global_infeasibility_proved=False,public_catalog_mutated=False,
            safety=dict(server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
                aggregate_hard_memory_bytes=17179869184,aggregate_high_memory_bytes=12884901888,
                swap_max=0,child_address_space_bytes=6442450944,cores=6,workers=2,
                peak_cgroup_bytes=summary['peak_cgroup_bytes'],
                minimum_system_available_bytes=summary['minimum_system_available_bytes'],
                final_memory_events=summary['final_memory_events'],
                all_results_and_logs_retrieved_locally=True),jobs=summary['jobs']))
    progress=dict(format='cryptoqubo.compact-progress.v1',round=248,goal_status='active',
        closeouts=closeouts,local_targeted_tests_passed=79,no_new_catalog_entries_in_these_rounds=True,
        exact_coordinate_identities_tested=[
            's=a+b+d-2c; c=(a+b+d-s)/2, c=Maj(a,b,d)',
            'a=t-b-d+2c; c=Maj(NOT t,b,d), t=a XOR b XOR d',
            '(m/2)*(z XOR a) == (m/2)*(z+a) mod m',
            'Maj(a,b,c) XOR Maj(a,b,d) XOR c = Maj(a XOR b XOR c,c,d)'],
        no_practical_allwidth_inverse_compiler_proved=True,
        small_width_evidence='All1272half-carry/raw-parity candidates tested numerically negative at512/1024; excludes only prescribed parent-chart grammar.',
        stopped_branch='Do not launch wider/longer half-carry relabel scans without a useful small-width certificate.',
        coefficient_gauge_limitation='Current shared2048and4096maxQ already equals maximum absolute quadratic coefficient(5and8), invariant under bit complements. A gauge alone cannot improve those maxima.',
        next_priority='Change the verified parent decoder/state family, not keep scanning reparameterizations of the same finite majority mother. Reproduce known512/1024 certificates as controls before further compact-family claims.',
        owned_running_campaigns=0)
    for name,key in [('qubo_mod_n_eq_k.json','main'),('qubo_mod_n_eq_k_shared_decoders.json','shared'),('qubo_mod_n_eq_k_maxQ2.json','maxQ2')]:
        progress[f'current_{key}_JSON_SHA256']=hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
    atomic_json(directory/'catalog_progress_round248.json',progress)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',latest_owned_running_campaigns=0,
        round248_progress_artifact='catalog_progress_round248.json',round248_closeout=progress,
        next_priority_after248=progress['next_priority'],
        current_main_JSON_SHA256=progress['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=progress['current_shared_JSON_SHA256'])
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',rounds=[247,248],owned_running_jobs=0,
        frontier_certificates=sum(c['frontier_certificates'] for c in closeouts),
        tested=[c['frontier_candidates_tested'] for c in closeouts],
        peak_RAM_MiB=max(c['safety']['peak_cgroup_bytes'] for c in closeouts)/2**20))


if __name__=='__main__':main()
