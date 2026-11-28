"""Global counterexamples with40Boolean inputs,not821integer coefficients.

An infeasibility/timeout is NOT an external proof. Every reported point is
replayed by literal integer polynomial evaluation before use.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.prove_global_gap_quadratic_relaxation import build
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json


def probe(P,Q,n,output,seconds=15):
    import highspy as hs
    began=time.monotonic();A,rhs,_,_=build(P,Q,n);A=A.tocsr();d=A.shape[1]
    result=dict(status='global_MIP_unresolved_NOT_external_infeasibility_proof',core_variables=n,
                parent_coefficients=list(P),coefficients=list(Q),Boolean_input_variables=n,
                continuous_product_variables=d-n)
    h=hs.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1)
    h.setOptionValue('time_limit',seconds);h.setOptionValue('mip_feasibility_tolerance',1e-9)
    h.addVars(d,np.zeros(d),np.ones(d));h.changeColsIntegrality(n,np.arange(n,dtype=np.int32),np.ones(n,dtype=np.uint8))
    h.addRows(A.shape[0],rhs.astype(float),np.full(len(rhs),hs.kHighsInf),A.nnz,A.indptr.astype(np.int32),A.indices.astype(np.int32),A.data.astype(float))
    atomic_json(output,result);h.run();info=h.getInfo();solution=h.getSolution()
    result.update(solver_status=str(h.getModelStatus()),nodes=int(info.mip_node_count))
    if int(info.primal_solution_status)==int(hs.SolutionStatus.kSolutionStatusFeasible)and solution.value_valid:
        word=sum(int(v>.5)<<i for i,v in enumerate(solution.col_value[:n]));a,b=evaluate(P,word,n),evaluate(Q,word,n)
        if a<1 or b>0:raise ValueError('global MIP candidate failed exact scalar replay')
        result.update(status='exact_global_gap_counterexample',word=word,parent_energy=a,candidate_energy=b)
    result['seconds']=time.monotonic()-began;atomic_json(output,result);return result


def run(recovery,parent,output):
    r=json.loads(recovery.read_text());P=tuple(json.loads(parent.read_text())['parent_coefficients']);reports=[]
    if output.exists():raise ValueError('fresh bounded global probe required')
    for index,row in enumerate(r['records']):
        if not row.get('radius_three_witness'):continue
        q=row['coefficients']
        for multiplier in(2,3):
            Q=tuple(a+multiplier*b for a,b in zip(q,P));p=output.parent/f'point{index}_lambda{multiplier}.json'
            d=probe(P,Q,40,p,15);reports.append(dict(record_index=index,parent_multiplier=multiplier,report=p.name,status=d['status']))
            atomic_json(output,dict(status='global_counterexample_MIP_probes_complete',reports=reports,external_infeasibility_NOT_proved=True))
        break
    print(reports,flush=True)


def control(output):
    P=(1,1,0,-2,0,0,0);q=(-3,3,1,0,0,0,0);Q=tuple(3*a+b for a,b in zip(P,q))
    d=probe(P,Q,3,output.with_suffix('.negative.json'),5)
    if d['status']!='exact_global_gap_counterexample':raise ValueError('exact global MIP counterexample control failed')
    atomic_json(output,dict(status='native_global_MIP_counterexample_control_passed'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--recovery',type=Path);p.add_argument('--parent',type=Path);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--control',action='store_true');v=p.parse_args()
    if v.control:control(v.output)
    else:run(v.recovery,v.parent,v.output)
