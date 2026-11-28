"""License-free strengthened quadratic relaxation; exact duals only prove gaps."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.prove_global_gap_quadratic_relaxation import build,verify_dual
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_all_retained_count import published_teacher_forms
from scripts.profile_conditional_parent_ratio import evaluate


def prove(P,Q,n,output,roots=(),seconds=15):
    import highspy as hs
    began=time.monotonic();A,rhs,rows,tags=build(P,Q,n,roots);A=A.tocsr()
    result=dict(status='global_gap_relaxation_unresolved_NOT_infeasibility',parent_coefficients=list(P),
                coefficients=list(Q),core_variables=n,relaxation_rows=len(rhs),relaxation_columns=A.shape[1])
    output.parent.mkdir(parents=True,exist_ok=True);atomic_json(output,result)
    h=hs.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1)
    h.setOptionValue('solver','simplex');h.setOptionValue('time_limit',seconds)
    h.setOptionValue('primal_feasibility_tolerance',1e-9);h.setOptionValue('dual_feasibility_tolerance',1e-9)
    h.addVars(A.shape[1],np.full(A.shape[1],-hs.kHighsInf),np.full(A.shape[1],hs.kHighsInf))
    h.addRows(A.shape[0],rhs.astype(float),np.full(len(rhs),hs.kHighsInf),A.nnz,A.indptr.astype(np.int32),A.indices.astype(np.int32),A.data.astype(float))
    h.run();status=h.getModelStatus();result['LP_status']=str(status)
    if status==hs.HighsModelStatus.kInfeasible:
        _,valid,ray=h.getDualRay()
        if valid:
            ray=np.asarray(ray)
            if float(ray@rhs)>0:ray=-ray
            support=np.flatnonzero(abs(ray)>1e-9)
            result.update(status='numerical_global_relaxation_infeasibility_REQUIRES_exact_dual',numeric_dual_support=len(support))
            proof=compact_farkas(A[support].toarray(),rhs[support],len(support),ray[support])
            if proof:
                premises=[]
                for local,weight in proof['weights']:
                    j=int(support[local]);premises.append(dict(coefficients=[[i,v]for i,v in rows[j].items()],rhs=int(rhs[j]),weight=int(weight),tag=tags[j]))
                result['exact_dual_premises']=premises;result['independent_dual_audit']=verify_dual(result)
                result['status']='global_parent_gap_exact_dual_verified'
    elif h.getSolution().value_valid:
        result['status']='fractional_relaxation_point_NOT_global_feasibility_or_counterexample'
        result['fractional_inputs']=list(map(float,h.getSolution().col_value[:n]))
    result['seconds']=time.monotonic()-began;atomic_json(output,result);return result


def run(recovery,parent,kernel,carry,output):
    r=json.loads(recovery.read_text());p=json.loads(parent.read_text());k=json.loads(kernel.read_text());c=json.loads(carry.read_text())
    if output.exists()or r['source_sha256']['kernel']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or k['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest():
        raise ValueError('fresh source-bound actual-carry proof attempt required')
    P=p['parent_coefficients'];n=40;kept=k['source_query']['retained_input_axes'];inputs=n-1-len(kept)
    forms=published_teacher_forms(c,inputs+1);roots=[]
    for j,index in enumerate(kept):
        row=[*map(int,forms[index,1:]),*([0]*(len(kept)+1))];row[inputs+j]=-2
        roots.append([int(forms[index,0]),*row])
    reports=[]
    for i,row in enumerate(r['records']):
        if not row.get('radius_three_witness'):continue
        q=row['coefficients']
        for multiplier in(2,3):
            Q=tuple(a+multiplier*b for a,b in zip(q,P));path=output.parent/f'point{i}_lambda{multiplier}.json'
            d=prove(P,Q,n,path,roots,15)
            reports.append(dict(record_index=i,parent_multiplier=multiplier,maxQ=max(map(abs,Q)),report=path.name,status=d['status']))
            atomic_json(output,dict(status='small_repairs_strengthened_relaxation_finished',reports=reports,
                source_recovery_sha256=hashlib.sha256(recovery.read_bytes()).hexdigest(),public_catalog_mutated=False))
        break
    print([(r['parent_multiplier'],r['status'])for r in reports],flush=True)


def control(output):
    P=(1,1,0,-2,0,0,0);q=(-3,3,1,0,0,0,0)
    d=prove(P,tuple(4*a+b for a,b in zip(P,q)),3,output.with_suffix('.positive.json'),seconds=5)
    if d['status']!='global_parent_gap_exact_dual_verified':raise ValueError('HiGHS exact dual positive control failed')
    verify_dual(d)
    Q=tuple(3*a+b for a,b in zip(P,q));bad=prove(P,Q,3,output.with_suffix('.negative.json'),seconds=5)
    if bad['status']=='global_parent_gap_exact_dual_verified'or evaluate(P,1,3)!=1 or evaluate(Q,1,3)!=0:
        raise ValueError('HiGHS negative control contradicted a literal Boolean counterexample')
    atomic_json(output,dict(status='HiGHS_exact_global_dual_control_passed',negative_has_exact_counterexample=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('recovery','parent','kernel','carry','output'):p.add_argument('--'+name,type=Path,required=name=='output')
    p.add_argument('--control',action='store_true');v=p.parse_args()
    if v.control:control(v.output)
    else:run(v.recovery,v.parent,v.kernel,v.carry,v.output)
