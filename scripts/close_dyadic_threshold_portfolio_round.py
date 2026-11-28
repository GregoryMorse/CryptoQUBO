"""Replay and close a retrieved finite portfolio campaign; no server writes."""
from pathlib import Path
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.scan_dyadic_threshold_phase_cuts import verify_scan
from scripts.certify_dyadic_free_bit_obstruction import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_dyadic_joint_orbit_lift import small_control


def run():
    base=ROOT/'research_results/compact_campaign_20261001'
    folder=base/'round264'
    campaign=json.loads((folder/'campaign_summary.json').read_text())
    if campaign['status']!='complete' or len(campaign['jobs'])!=34 or any(j['returncode'] for j in campaign['jobs']):
        raise ValueError('complete successful retrieved campaign required')
    portfolio_path=folder/'parent512_portfolio.json'
    portfolio=json.loads(portfolio_path.read_text())
    proofs=json.loads((folder/'paired_bit_obstruction_certificates.json').read_text())
    digest=hashlib.sha256(portfolio_path.read_bytes()).hexdigest()
    replays=[]
    for index,row in enumerate(portfolio['representatives']):
        record=json.loads((folder/f'class_{index:02d}.json').read_text())
        if record['parent_portfolio_sha256']!=digest or record['parent_portfolio_class_id']!=row['class_id']:
            raise ValueError('portfolio/source mismatch')
        result=verify_scan(row['certificate'],record)
        if result['exact_phase_masks_covered']!=4096:raise ValueError('all phases must have exact replay')
        pair=proofs['records'][index]
        if pair['parent_class_id']!=row['class_id']:raise ValueError('paired proof source mismatch')
        verify_record(row['certificate'],pair)
        if not pair['all_affine_phases_impossible']:raise ValueError('paired-bit complete obstruction required')
        replays.append(dict(class_id=row['class_id'],**result,
            threshold_LPs=record['threshold_LPs_solved'],full_quadratic_LPs=record['full_quadratic_LPs_solved'],
            paired_bit_exact_replay=True,closing_coordinates=pair['closing_coordinates']))
    control=json.loads((folder/'positive_control.json').read_text())
    if control['status']!='verified_finite_lift':raise ValueError('positive control must be certified')
    verify_scan(small_control(),control)
    sha={name:hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest()
         for name in ('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')}
    report=dict(format='cryptoqubo.compact-campaign-round264-closeout.v1',goal_status='active',
        new_catalog_entries=0,public_catalog_SHA256=sha,all_retrieved_jobs_successful=True,
        independent_exact_phase_instances_rejected=sum(r['exact_phase_masks_covered'] for r in replays),
        threshold_LPs=sum(r['threshold_LPs'] for r in replays),
        full_quadratic_LPs=sum(r['full_quadratic_LPs'] for r in replays),
        both_exact_obstruction_methods_replayed=True,classes=replays,positive_control_verified=True,
        scope='all32 fixed complete inherited512 zero charts; one pure output correction state; '
              'all affine high-lift phases. Not global radix infeasibility, not ANY-representative infeasibility.',
        uniform_linear_recurrence_proved=False,campaign=campaign,
        next_priority='Change the coordinate roles, not the time limit: new digit weights '
                      '(L,R)=(-64+512*d,64), d0/1. Release old top-state meanings and allow ANY '
                      'valid representative per new input group. Feasibility LPs before native joint ANY.',
        execution_server='157.181.172.78',forbidden_server_never_used='157.181.172.80')
    atomic_json(base/'catalog_progress_round264.json',report)
    ledger_path=base/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger['round264_closeout']=report
    ledger['next_priority_after264']=report['next_priority']
    ledger['latest_state_compression_campaign_manifest']='round265_manifest.json'
    atomic_json(ledger_path,ledger)
    print(dict(classes=len(replays),exact_phase_instances=report['independent_exact_phase_instances_rejected'],
        threshold_LPs=report['threshold_LPs'],new_catalog_entries=0),flush=True)


if __name__=='__main__':run()
