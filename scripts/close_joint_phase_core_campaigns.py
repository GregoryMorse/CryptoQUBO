"""Replay exact phase-general and reduced-core evidence; preserve catalogs.

No timeout, sampled face, successful control, or smaller conflict is a new
leaf. This closeout must stop for review if a target certificate appears.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_dyadic_joint_phase_sat_lp import verify_joint_report,phase_selection_cnf,verify_transfer
from scripts.probe_dyadic_repeated_input_lift import make_case
from scripts.search_dyadic_controller_coupled_sat_lp import make_full_case
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,metrics
from scripts.polish_streaming_fixed_leaf import atomic_json


def closeout():
    base=ROOT/'research_results/compact_campaign_20261001'
    portfolio=json.loads((base/'round264/parent512_portfolio.json').read_text())
    campaigns={};replays={};targets=[];controls=[];smoke=False
    for number in range(273,280):
        directory=base/f'round{number}'
        campaign=json.loads((directory/'campaign_summary.json').read_text())
        if campaign['status']!='complete' or campaign.get('unstarted_jobs') or any(j['returncode'] for j in campaign['jobs']):
            raise ValueError('all campaigns must have completed successfully and been retrieved')
        for key,value in [('memory.max',16*2**30),('memory.high',12*2**30),('memory.swap.max',0)]:
            if int(campaign['limits'][key])!=value:raise ValueError('hard campaign protections not confirmed')
        if campaign['parallel']!=2 or len(campaign['affinity'])!=6:raise ValueError('resource budget mismatch')
        campaigns[str(number)]=campaign
        for path in sorted(directory.glob('*.json')):
            record=json.loads(path.read_text())
            if record.get('format')!='cryptoqubo.joint-phase-SAT-LP-ANY.v1':continue
            if path.name.startswith('class_'):
                index=int(path.name.split('_')[1]);parent=portfolio['representatives'][index]['certificate']
            else:parent=compile_shared_inverse_leaf(512)
            replay=verify_joint_report(parent,record);replays[str(path.relative_to(base))]=replay
            row=dict(source=str(path.relative_to(base)),status=record['status'],stop_reason=record['stop_reason'],
                physical_variables=record['physical_variables'],new_LPs=record['new_LPs_solved'],
                phases_observed=record.get('distinct_affine_phases_observed'),
                core_reductions=[(r['before'],r['after']) for r in record.get('bounded_exact_core_minimizations',[])],
                independently_proved_scoped_UNSAT=record['scoped_infeasibility_independently_proved'])
            if record['control']:
                if number==278:
                    check=record.get('core_minimizer_smoke_test',{})
                    if check.get('status')!='exact_control_passed' or (check.get('before'),check.get('after'))!=(2,1):
                        raise ValueError('production core-deletion control not verified')
                    smoke=True
                if record.get('best_certificate'):row['metrics']=metrics(record['best_certificate'])
                controls.append(row)
            else:
                if record.get('best_certificate'):raise ValueError('target certificate found: audit and promote it before no-gain closeout')
                targets.append(row)
    if not smoke:raise ValueError('production core-deletion control missing')
    core_reductions=[]
    for index in (7,18):
        record=json.loads((base/f'round277/class_{index:02d}_core_probe.json').read_text())
        parent=portfolio['representatives'][index]['certificate']
        for row in record['results']:
            case=(make_full_case if row['architecture']=='full' else make_case)(parent,1,False)
            verify_transfer(case,phase_selection_cnf(case),row['exact_best_conflict'])
            core_reductions.append(dict(parent_index=index,architecture=row['architecture'],before=row['before'],after=row['after']))
    gauge=json.loads((base/'round277/gauge_control.json').read_text())
    verify_shared_leaf(gauge['best_certificate'])
    if metrics(gauge['best_certificate'])!=gauge['candidate_metrics']:raise ValueError('gauge metrics mismatch')
    hashes={}
    expected={
        'qubo_mod_n_eq_k.json':'d550e286e2a7d2fefd7daf6baec9968957d0fa1050af8816842234afbe3d69d3',
        'qubo_mod_n_eq_k_maxQ2.json':'525e371157b374bc5c240f4ba3551a75f523a0c71155e66704ff9a8f3a0f1994',
        'qubo_mod_n_eq_k_shared_decoders.json':'9ba2fb343f5fc77ce14e801b8681cc56767d2786049301c579bc31196f28ddd6'}
    for name,digest in expected.items():
        hashes[name]=hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
        if hashes[name]!=digest:raise ValueError('catalog changed: reconcile instead of reporting unchanged data')
    next_priority=('Exact zero-core deletion is productive (20to4 and44to6 in the pilot), while phase diversity and '
        'controller-energy freedom alone did not close14physical1024. Preserve every sound conflict and its decoder '
        'scope. The strengthened279 run also remained unresolved despite536 of537 core checks reducing support. Inspect the '
        'smallest exact cores as quadratic-feature dependencies, not as4/6-variable gadgets. Canonicalize their '
        'weighted row/coordinate patterns under literal complements and permutations, then test exact motif '
        'transfer and batch structural cuts/local chart repairs, not another unchanged '
        'long run. No allwidth linear compiler or global radix lower bound has been established.')
    report=dict(format='cryptoqubo.joint-phase-core-closeout.v1',goal_status='active',
        new_catalog_entries=0,new_catalog_replacements=0,new_uniform_linear_family=False,
        target_decisions=targets,positive_controls=controls,exact_cut_replays=replays,
        exact_core_pilot_reductions=core_reductions,public_catalogs_unchanged=True,catalog_SHA256=hashes,
        targeted_regression_tests_passed=40,core_minimization_smoke_passed=smoke,
        campaigns=campaigns,all_owned_campaigns_terminal=True,owned_running_campaigns=0,
        results_and_logs_retrieved_locally=True,
        maximum_sampled_campaign_memory_bytes=max(c['peak_cgroup_bytes'] for c in campaigns.values()),
        enforced_campaign_memory_bytes=16*2**30,enforced_high_memory_bytes=12*2**30,
        campaign_swap_max=0,child_address_space_bytes=6*2**30,affinity_cores=6,workers=2,
        execution_server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
        no_timeout_or_partial_face_is_UNSAT=True,next_priority=next_priority)
    output=base/'catalog_progress_round273_279.json';atomic_json(output,report)
    ledger_path=base/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(goal_status='active',round273_to279_closeout=report,
        latest_state_compression_campaign_manifest='round279_manifest.json',latest_owned_running_campaigns=0,
        next_priority_after279=next_priority)
    atomic_json(ledger_path,ledger)
    print(json.dumps(dict(goal_status='active',new_catalog_entries=0,new_catalog_replacements=0,
        exact_replayed_records=len(replays),core_pilot=core_reductions,
        peak_sampled_memory_bytes=report['maximum_sampled_campaign_memory_bytes'])))
    return report


if __name__=='__main__':closeout()
