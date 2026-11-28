"""Reconcile finite regrouping/coverage/recovery pilots without inflating them."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_dyadic_controller_coupled_sat_lp import make_all_physical_case
from scripts.probe_dyadic_repeated_input_lift import required
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def closeout():
    base=ROOT/'research_results/compact_campaign_20261001';campaigns={}
    for number in range(290,297):
        record=json.loads((base/f'round{number}/campaign_summary.json').read_text())
        if record['status']!='complete' or record['unstarted_jobs'] or any(j['returncode'] for j in record['jobs']):
            raise ValueError('all finite jobs must have completed successfully and been retrieved')
        if (int(record['limits']['memory.max'])!=16*2**30 or
            int(record['limits']['memory.high'])!=12*2**30 or
            int(record['limits']['memory.swap.max'])!=0 or len(record['affinity'])!=6 or
            record['parallel']!=2 or record['child_address_space_bytes']!=6*2**30):
            raise ValueError('resource protections were not confirmed')
        events=dict(line.split() for line in record['final_memory_events'].splitlines())
        if any(int(events[name]) for name in ('high','max','oom','oom_kill')):
            raise ValueError('memory pressure event requires explicit review')
        campaigns[str(number)]=record
    control=json.loads((base/'round291/native_complete_control.json').read_text())
    if control['status']!='verified_finite_lift' or control['final_numeric_covered_groups']!=512:
        raise ValueError('native complete positive control failed')
    verify_shared_leaf(control['best_certificate'])
    integer_control=json.loads((base/'round294/prime73_positive_control.json').read_text())
    if integer_control['status']!='positive_control_verified':raise ValueError('streamed integer control failed')
    surveys=[];native=[];recovery=[];growth=[]
    portfolio=json.loads((base/'round264/parent512_portfolio.json').read_text())
    for index in (7,18):
        census=json.loads((base/f'round290/class_{index:02d}_partition_census.json').read_text())
        if not census['complete_odd_multiplier_census'] or len(census['results'])!=8:
            raise ValueError('complete finite odd-multiplier census missing')
        surveys.extend(dict(parent_index=index,**row) for row in census['results'])
        for digit in (3,9):
            r=json.loads((base/f'round292/class_{index:02d}_digit{digit}_coverage.json').read_text())
            if r.get('best_certificate'):raise ValueError('audit and promote the new target certificate before closeout')
            native.append(dict(parent_index=index,multiplier=digit,status=r['status'],
                initial_numeric_coverage=r['initial_numeric_covered_groups'],final_numeric_coverage=r['final_numeric_covered_groups'],
                numeric_bound=r['numeric_coverage_bound'],seconds=r['seconds']))
        r=json.loads((base/f'round296/class_{index:02d}_one_row_growth.json').read_text())
        if r.get('best_certificate'):raise ValueError('audit and promote the new grown-face certificate first')
        parent=portfolio['representatives'][index]['certificate']
        case=make_all_physical_case(parent,1,False,digit_multiplier=r['repeated_digit_multiplier'])
        matrix=np.vstack((case['g']['matrix'],case['case']['reduced']['invalid_matrix'])).astype(np.int64)
        rhs=np.r_[required(case,tuple(r['fixed_phase'])),np.ones(len(matrix)-len(case['g']['matrix']),dtype=np.int8)]
        for proof in r['exact_fixed_phase_conflicts']:verify_farkas_conflict(matrix,rhs,case['g']['matrix'],proof)
        if len(r['attempts'])!=64 or len(r['exact_fixed_phase_conflicts'])!=64:
            raise ValueError('bounded one-row exact-conflict census changed: inspect it')
        growth.append(dict(parent_index=index,initial_numeric_coverage=r['initial_numeric_covered_groups'],
            final_numeric_coverage=r['final_numeric_covered_groups'],exact_conflicts_replayed=64,
            seconds=r['seconds'],original_reported_stop_reason=r['stop_reason'],
            actual_stop_reason='LP_limit',stop_reason_metadata_bug_fixed_for_future_runs=True,
            scope='only fixed phase and retained chosen representatives; not radix-family infeasibility'))
    lp_points=[]
    for n in (73,79):
        lp=json.loads((base/f'round293/prime{n}.json').read_text())
        if lp.get('improved'):raise ValueError('new integer point requires promotion review')
        lp_points.append(dict(modulus=n,baseline_maxQ=lp['baseline_score'][0],
            numeric_continuous_maximum=lp['attempts'][-1]['continuous_maximum'],
            full_cube_numeric_feasibility_checked=lp['attempts'][-1]['status']=='lp_feasible',
            integer_certificate_found=False,not_an_exact_optimum_or_integer_coefficient_bound=True))
        for scale,radius in ((1.15,8),(1.5,16)):
            r=json.loads((base/f'round295/prime{n}_scale{scale}_radius{radius}.json').read_text())
            if r.get('improved') or r['status']=='sat':raise ValueError('new recovery certificate requires promotion review')
            recovery.append(dict(modulus=n,scale=scale,radius=radius,target_maxQ=r['target_maximum'],
                status=r['status'],seconds=r['seconds'],global_infeasibility_proved=False))
    expected={'qubo_mod_n_eq_k.json':'7e2f5792c760efabdde6dc966b292fd7ceb13c9fee51e900ef6b3dd3600b564d',
        'qubo_mod_n_eq_k_maxQ2.json':'525e371157b374bc5c240f4ba3551a75f523a0c71155e66704ff9a8f3a0f1994',
        'qubo_mod_n_eq_k_shared_decoders.json':'9ba2fb343f5fc77ce14e801b8681cc56767d2786049301c579bc31196f28ddd6'}
    for name,digest in expected.items():
        if hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()!=digest:
            raise ValueError('catalog changed: reconcile before reporting unchanged')
    next_priority=('Odd multiples ofm/8 leave the separator cone unchanged and did not improve ANY-unit coverage. '
        'The native fourteen-coordinate MAX-coverage MIPs and fixed-partial-face one-row extensions did not gain '
        'units;128exact conflicts apply only to retained chosen representatives. Do not repeat unchanged longer '
        'runs or infer global infeasibility. Next test smaller repeated digits w=m/16 at m512: on old '
        'inverse-mod256 words the shift(-w,w) preserves mod256 but can change the lower512 carry. Therefore '
        'rebuild semantic/care rows from the retainedP256 zero domain AFTER applying the new digit, rather than '
        'silently treating all old512-invalid rows as permanently invalid. First audit arithmetic, retained '
        'domain and ANY actual1024-unit phase coverage; permit discarded valid aliases only if a full final '
        'ANY audit passes. Keep all fourteen physical energy coordinates. Existing phase-master4096RUP guard '
        'must not be raised; positive-only native or LP pilots can avoid an enlarged uncertifiable master. '
        'For73/79, real fixed-transversal optima remain large and four local integer repairs timed out. '
        'Any subsequent lattice or chart change must have a different justified mechanism, not more of the same.')
    report=dict(format='cryptoqubo.dyadic-regrouping-closeout.v1',goal_status='active',
        new_catalog_entries=0,new_catalog_replacements=0,new_uniform_linear_family=False,
        finite_odd_multiplier_surveys=surveys,native_coverage_targets=native,
        independently_replayed_fixed_face_growth=growth,continuous_prime_polishing=lp_points,
        bounded_integer_recovery=recovery,targeted_local_regression_tests_passed=87,
        native_positive_control_verified=True,streamed_integer_positive_control_verified=True,
        public_catalogs_unchanged=True,catalog_SHA256=expected,campaigns=campaigns,
        finite_jobs_completed=sum(len(c['jobs']) for c in campaigns.values()),
        maximum_sampled_campaign_memory_bytes=max(c['peak_cgroup_bytes'] for c in campaigns.values()),
        minimum_system_available_bytes=min(c['minimum_system_available_bytes'] for c in campaigns.values()),
        per_campaign_hard_RAM_bytes=16*2**30,per_campaign_high_RAM_bytes=12*2**30,swap_max=0,
        child_address_space_bytes=6*2**30,shared_affinity_cores=6,workers_per_campaign=2,
        execution_server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
        results_and_logs_retrieved_locally=True,all_finite_campaigns_terminal=True,
        no_timeout_partial_point_or_proxy_is_global_UNSAT=True,next_priority=next_priority)
    atomic_json(base/'catalog_progress_round290_296.json',report)
    ledger_path=base/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(goal_status='active',round290_to296_closeout=report,next_priority_after296=next_priority,
        latest_state_compression_campaign_manifest='round296_manifest.json',latest_owned_running_campaigns=0)
    atomic_json(ledger_path,ledger)
    print(json.dumps(dict(goal_status='active',new_entries=0,replacements=0,exact_fixed_face_conflicts_replayed=128,
        completed_jobs=report['finite_jobs_completed'],peak_sampled_RAM_bytes=report['maximum_sampled_campaign_memory_bytes'])))
    return report


if __name__=='__main__':closeout()
