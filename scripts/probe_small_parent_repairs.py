"""Exact global SAT probes of small parent repairs of new native integers.

Proof export is streaming and bounded; a truncated/unverified UNSAT is NOT
a certificate. All SAT points are replayed with literal integer energies.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.certify_conditional_global_gap import build_gap_cnf,write_cnf
from scripts.search_retained_geometry_height import timed_solve
from scripts.audit_retained_geometry_height import replay_proof
from scripts.proof_streaming import export_solver_proof
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def prove(P,Q,n,output,seconds=8):
    from pysat.solvers import Solver
    began=time.monotonic();output.parent.mkdir(parents=True,exist_ok=True)
    cnf=build_gap_cnf(P,Q,n);sha=write_cnf(cnf,output.with_suffix('.cnf'))
    result=dict(status='global_gap_unresolved_NOT_infeasibility',parent_coefficients=list(P),coefficients=list(Q),core_variables=n,
                CNF_sha256=sha,CNF_variables=cnf.top,CNF_clauses=len(cnf.clauses),query='P>=1 AND Q<=0')
    atomic_json(output,result)
    with Solver(name='g4',bootstrap_with=cnf.clauses,with_proof=True)as solver:
        state=timed_solve(solver,seconds)
        if state is True:
            model={abs(v):v>0 for v in solver.get_model()};word=sum(int(model[i+1])<<i for i in range(n))
            a,b=evaluate(tuple(P),word,n),evaluate(tuple(Q),word,n)
            if a<1 or b>0:
                raise ValueError('global SAT point failed literal exact replay')
            result.update(status='exact_global_gap_counterexample',word=word,parent_energy=a,candidate_energy=b)
        elif state is False:
            proof=output.with_suffix('.drup')
            try:
                exported=export_solver_proof(solver,proof,terminal_empty=True,maximum_lines=100000,maximum_bytes=16<<20)
            except ValueError:
                # Preserve a bounded prefix, but never append a terminal
                # clause or certify a truncated proof.
                exported=export_solver_proof(solver,proof,terminal_empty=False,maximum_lines=100000,maximum_bytes=16<<20)
            result.update(status='solver_reported_global_UNSAT_REQUIRES_complete_RUP',proof_export=exported)
            if not exported['export_limit_reached']:
                try:
                    with proof.open()as lines:
                        checked=replay_proof(cnf.clauses,lines,cnf.top)
                    result.update(status='global_parent_gap_UNSAT_RUP_verified',RUP=checked,proof_sha256=exported['sha256'])
                except ValueError as error:
                    result['proof_replay_rejected']=str(error)
    result.update(seconds=time.monotonic()-began);atomic_json(output,result)
    return result


def run(recovery,parent,kernel,output,lane='first',seconds=85):
    began=time.monotonic();deadline=began+seconds
    r=json.loads(recovery.read_text());p=json.loads(parent.read_text());k=json.loads(kernel.read_text())
    if output.exists()or r['source_sha256']['kernel']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or lane not in('first','others'):
        raise ValueError('fresh source-bound repair probe required')
    P=p['parent_coefficients'];n=k['core_variables'];_,Z=features(k['complete_good_zero_words'],n)
    _,wrong=features(k['complete_conditional_wrong_words'],n)
    candidates=[(i,row)for i,row in enumerate(r['records'])if row.get('radius_three_witness')]
    result=dict(status='small_parent_repairs_in_progress',source_recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest(),
                parent_ratio_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
                candidates=[],global_certificates=[],counterexamples=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():
        result['seconds']=time.monotonic()-began;atomic_json(output,result)
    save()
    for index,row in candidates:
        q=row['coefficients'];v=np.asarray(q,dtype=np.int64)
        if np.any(Z.astype(np.int64)@v)or np.any(wrong.astype(np.int64)@v<1):
            raise ValueError('integer proposal changed complete conditional graph')
        bad=row['radius_three_witness']['word'];old=evaluate(tuple(q),bad,n);pe=evaluate(tuple(P),bad,n)
        for multiplier in range(1,5):
            if time.monotonic()>deadline-3:
                break
            Q=tuple(a+multiplier*b for a,b in zip(q,P));norm=max(map(abs,Q))
            if norm>128 or old+multiplier*pe<1:
                continue
            name=f'point{index}_lambda{multiplier}'
            path=output.parent/(name+'.json')
            case=dict(record_index=index,parent_multiplier=multiplier,maxQ=norm,report=path.name)
            result['candidates'].append(case);save()
            proof=prove(P,Q,n,path,min(8,deadline-time.monotonic()-2))
            case['status']=proof['status'];case['seconds']=proof['seconds']
            if proof['status']=='exact_global_gap_counterexample':
                result['counterexamples'].append(dict(record_index=index,parent_multiplier=multiplier,word=proof['word'],
                    original_energy=evaluate(tuple(q),proof['word'],n),parent_energy=proof['parent_energy'],repaired_energy=proof['candidate_energy']))
            if proof['status']=='global_parent_gap_UNSAT_RUP_verified':
                result['global_certificates'].append(dict(case,coefficients=list(Q),requires_parent_and_physical_composition_audit=True))
                result['status']='global_gap_proved_REQUIRES_parent_native_composition_audit';save();return
            save()
        if time.monotonic()>deadline-3:
            break
    result['status']='small_parent_repairs_finished_without_global_certificate_NOT_infeasibility';save()
    print(result['status'],len(result['candidates']),len(result['counterexamples']),result['seconds'],flush=True)


def control(output):
    P=(1,1,0,-2,0,0,0);q=(-3,3,1,0,0,0,0)
    positive=prove(P,tuple(4*a+b for a,b in zip(P,q)),3,output.with_suffix('.positive.json'),5)
    negative=prove(P,tuple(3*a+b for a,b in zip(P,q)),3,output.with_suffix('.negative.json'),5)
    if positive['status']!='global_parent_gap_UNSAT_RUP_verified'or negative['status']!='exact_global_gap_counterexample':
        raise ValueError('streamed global parent repair controls failed')
    atomic_json(output,dict(status='streamed_parent_repair_positive_and_negative_controls_passed'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('recovery','parent','kernel','output'):
        p.add_argument('--'+name,type=Path,required=name=='output')
    p.add_argument('--lane',choices=('first','others'),default='first');p.add_argument('--seconds',type=float,default=85)
    p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    else:run(a.recovery,a.parent,a.kernel,a.output,a.lane,a.seconds)
