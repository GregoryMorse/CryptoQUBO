"""Bounded renewed-license controls and source-bound actual frontier tests."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.solve_native_coefficient_separation import solve,control as native_control
from scripts.repair_native_energy_metric import global_counterexample
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def load(kernel,parent):
    k=json.loads(kernel.read_text());p=json.loads(parent.read_text());P=p['parent_coefficients']
    if k['core_variables']!=40 or len(P)!=821:raise ValueError('reviewed native40 frontier only')
    _,F=features([*k['complete_good_zero_words'],*k['complete_conditional_wrong_words']],40)
    if np.any(F.astype(np.int64)@np.asarray(P,dtype=np.int64)):
        raise ValueError('parent does not vanish on complete conditional care')
    return k,P


def native(kernel,parent,witness,audit,cuts,output,seconds=160):
    k,P=load(kernel,parent);w=json.loads(witness.read_text());a=json.loads(audit.read_text());c=json.loads(cuts.read_text())
    sha=hashlib.sha256(kernel.read_bytes()).hexdigest()
    if output.exists()or w['kernel_sha256']!=sha or c['kernel_sha256']!=sha or c['source_query']!=k['source_query'] or a['source_sha256']!=hashlib.sha256(witness.read_bytes()).hexdigest()or a['status']!='rational_native_neighborhood_independently_verified_by_literal_monomials':
        raise ValueError('fresh source-bound independently verified refined LP required')
    known=set(c['invalid_words'])|set(w['retained_invalid_words']);numerator=np.asarray(w['numerator_coefficients'],dtype=np.int64)
    _,F=features(sorted(known),40)
    if np.any(F.astype(np.int64)@numerator<w['denominator']):raise ValueError('rational seed lost retained inequalities')
    metadata=dict(kernel_sha256=sha,source_query=k['source_query'],parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
                  exact_refined_witness_sha256=hashlib.sha256(witness.read_bytes()).hexdigest(),independent_audit_sha256=hashlib.sha256(audit.read_bytes()).hexdigest(),
                  solver_entry_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    r=solve(k['complete_good_zero_words'],k['basis_proof']['independent_zero_rows'],40,known,output,cap=64,seconds=seconds,
            seed=numerator/w['denominator'],parent=P,metadata=metadata,threads=2,backend='gurobi')
    print(r['status'],r.get('maxQ'),r['seconds'],flush=True)


def global_probes(kernel,parent,recovery,output):
    import gurobipy as gp
    k,P=load(kernel,parent);r=json.loads(recovery.read_text())
    if output.exists()or r['source_sha256']['kernel']!=hashlib.sha256(kernel.read_bytes()).hexdigest():raise ValueError('fresh source-bound global probes required')
    result=dict(status='renewed_Gurobi_global_probes_in_progress',cases=[],public_catalog_mutated=False,
                global_positivity_NOT_proved=True,recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest())
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for i,row in enumerate(r['records']):
            if not row.get('radius_three_witness'):continue
            for multiplier in(2,3):
                q=tuple(a+multiplier*b for a,b in zip(row['coefficients'],P))
                counter=global_counterexample(env,P,q,40,15)
                result['cases'].append(dict(record_index=i,parent_multiplier=multiplier,maxQ=max(map(abs,q)),query=counter))
                atomic_json(output,result)
            break
    result['status']='renewed_Gurobi_global_probes_complete_NOT_external_proof';atomic_json(output,result)
    print(result['status'],[(c['parent_multiplier'],c['query']['solver_status'],c['query'].get('word'))for c in result['cases']],flush=True)


def control(output):
    import gurobipy as gp
    native_control(output.with_suffix('.native.json'),'gurobi')
    seeded=solve([0,1,2,7],[0,1,2,3],3,[3,4,5,6],output.with_suffix('.seeded.json'),cap=3,seconds=12,
                 seed=np.asarray([0,0,3,1,-2,-2,0],dtype=float),threads=1,backend='gurobi')
    if not seeded.get('feasible_LP_primal_start_supplied')or not seeded.get('coefficients'):
        raise ValueError('verified LP primal warm-start control failed')
    P=(1,1,0,-2,0,0,0);q=(-3,3,1,0,0,0,0)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        bad=global_counterexample(env,P,tuple(3*a+b for a,b in zip(P,q)),3,4)
        good=global_counterexample(env,P,tuple(4*a+b for a,b in zip(P,q)),3,4)
    if bad.get('word')is None or good['solver_status']!=gp.GRB.INFEASIBLE:raise ValueError('renewed Gurobi exact-primal/numeric-negative controls failed')
    atomic_json(output,dict(status='renewed_Gurobi_native_and_global_controls_passed',bad=bad,good=good,
                           numeric_infeasibility_is_NOT_external_proof=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','parent','witness','audit','cuts','recovery','output'):p.add_argument('--'+name,type=Path,required=name=='output')
    p.add_argument('--mode',choices=('control','native','global'),required=True);v=p.parse_args()
    if v.mode=='control':control(v.output)
    elif v.mode=='native':native(v.kernel,v.parent,v.witness,v.audit,v.cuts,v.output)
    else:global_probes(v.kernel,v.parent,v.recovery,v.output)
