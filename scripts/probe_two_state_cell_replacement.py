"""Collective state replacement with no QUBO or coefficient optimizer.

Choose two energy-eliminable states, recover the exact affine quotient of
both original operand labels, then batch-test explicit AND2/MAJ3 cells as
one shared replacement column. Positive cells receive complete cube audits.
"""
from pathlib import Path
import argparse
from itertools import combinations,permutations
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.semantic_cell_replacement import prepare_projection,palette,candidate
from compiler.dyadic_affine_cell_fit import fit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from sat_qubo.modular_cache import _zero_auxiliary_terms


def run(output,states=2):
    validate_current_catalog()
    if output.exists()or states not in(2,3):raise ValueError('fresh two/three-state analytic replacement experiment required')
    source=ROOT/'research_results/compact_campaign_20261001/round2522/elimination.json'
    successful(source.parent,1376);saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('same-epoch exact decimation source required')
    started=time.monotonic();deadline=started+205;queue=[];parents={}
    for m in(2048,1024,512,256):
        parent=compile_shared_inverse_leaf(m);parent['verification'],parent['independent_scalar_audit']=audit(parent)
        parents[m]=parent;fingerprint=inverse_leaf_fingerprint(parent)
        nodes=[r['axis']for r in saved['records']if r['modulus']==m and(r.get('status')==
            'original_semantic_labels_have_no_affine_readout_on_THIS_projection'or states==3 and
            r['local_projection']['status']=='local_minimum_is_NOT_quadratic')]
        if any(r['parent_fingerprint']!=fingerprint for r in saved['records']if r['modulus']==m):
            raise ValueError('exact decimation parent changed')
        _,_,edges=_zero_auxiliary_terms(parent['coefficients'],parent['variables'])
        neighbors={i:{b if a==i else a for(a,b),v in edges.items()if v and i in(a,b)}for i in nodes}
        for axes in combinations(nodes,states):
            common=set.intersection(*(neighbors[i]for i in axes))
            queue.append(dict(modulus=m,axes=list(axes),shared_neighbors=len(common)))
    queue.sort(key=lambda r:(-r['shared_neighbors'],-r['modulus'],r['axes']))
    report=dict(status='two_state_shared_cell_replacement_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source)},selected_pairs=queue,records=[],verified_candidates=[],
        QUBO_optimizer_used=False,coefficient_optimizer_used=False,catalog_mutated=False,source_states_replaced=states,
        scope=f'Exact minima of {states} current energy states plus at most ONE explicit AND2/MAJ3 cell; '
              'both original arithmetic labels preserved. Restricted family, not a general state-compression lower bound.')
    def retain(point,row):
        point['verification'],point['independent_scalar_audit']=audit(point);m=point['modulus']
        row.update(status='integer_verified_solver_free_shared_cell_gain',candidate_metrics=metrics(point))
        if shared_leaf_rank(point)<shared_leaf_rank(parents[m]):
            path=output.parent/f'private_cell_{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                parent_fingerprint=inverse_leaf_fingerprint(parents[m]),independent_admission_STILL_required=True))
    for entry in queue:
        if deadline-time.monotonic()<3:break
        row=dict(entry,tested_technology_cells=0,exact_readout_hits=0,all_declared_cells_processed=True);report['records'].append(row)
        projected=None;attempts=[]
        for axes in permutations(entry['axes']):
            try:trial=prepare_projection(parents[entry['modulus']],list(axes))
            except ValueError as exc:
                attempts.append(dict(axes=list(axes),status='local_minimum_profile_guard',reason=str(exc)));continue
            attempts.append(dict(axes=list(axes),status=trial['status']));projected=trial
            if 'NOT_quadratic'not in trial['status']:break
        row['elimination_orders']=attempts
        if projected is None:
            row.update(status='local_minimum_profile_guard_NOT_general_infeasibility');continue
        if projected['status']!='exact_energy_and_affine_quotient_prepared':
            row.update(status=projected['status']);continue
        prepared=projected['prepared'];row['projected_zero_words']=len(projected['words'])
        if not np.any(prepared['residual_targets']):
            base=prepared['inverse']@prepared['T'][prepared['pivots']]%prepared['modulus']
            retain(candidate(parents[entry['modulus']],projected,dict(base_coefficients=base.tolist(),
                new_column_coefficients=[0,0])),row)
        else:
            batch=[];columns=[];seen=set();found=False
            def check_batch():
                nonlocal found
                if not batch:return
                answers=fit(prepared,np.column_stack(columns));row['tested_technology_cells']+=len(batch)
                row['exact_readout_hits']+=len(answers)
                for answer in answers[:1]:
                    i=answer['column'];point=candidate(parents[entry['modulus']],projected,answer,batch[i],columns[i])
                    point['source_parent_fingerprint']=inverse_leaf_fingerprint(parents[entry['modulus']])
                    retain(point,row);found=True
            for gate,truth in palette(projected['bits']):
                key=np.packbits(truth).tobytes()
                if key in seen:continue
                seen.add(key);batch.append(gate);columns.append(truth)
                if len(batch)==128:
                    check_batch();batch=[];columns=[]
                    if found or deadline-time.monotonic()<1:
                        row['all_declared_cells_processed']=False;break
            if not found and deadline-time.monotonic()>1:check_batch()
            if not found:row['status']='no_single_AND2_MAJ3_readout_replacement_found_in_tested_cells'
        atomic_json(output,report)
        print('TWO_STATE_CELL',entry['modulus'],entry['axes'],row['status'],row['tested_technology_cells'],flush=True)
        if report['verified_candidates']:break
    report.update(status='two_state_shared_cell_replacement_finished',seconds=time.monotonic()-started,
                  all_selected_pairs_tested=len(report['records'])==len(queue)
                    and all(r['all_declared_cells_processed']for r in report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--states',type=int,choices=(2,3),default=2);a=p.parse_args();run(a.output.resolve(),a.states)
