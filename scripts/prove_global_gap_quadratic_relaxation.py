"""Exact dual proof from a strengthened Boolean quadratic relaxation.

All small-support inequalities are independently truth-table validated;
larger rows are integer adjacent-root identities. Only exact Farkas rays
can prove the global gap. A feasible fractional relaxation proves nothing.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.profile_conditional_parent_ratio import evaluate
from scripts.polish_streaming_fixed_leaf import atomic_json


def build(P,Q,n,roots=()):
    import scipy.sparse as sparse
    pairs=list(combinations(range(n),2));position={ij:n+k for k,ij in enumerate(pairs)};dimension=n+len(pairs)
    rows=[];bounds=[];tags=[]
    def add(coefficients,rhs,tag):
        row={int(i):int(v)for i,v in coefficients.items()if v}
        if not row and rhs<=0:return
        rows.append(row);bounds.append(int(rhs));tags.append(tag)
    add(dict(enumerate(P[:-1])),1-P[-1],dict(kind='parent_query'))
    add({i:-v for i,v in enumerate(Q[:-1])},Q[-1],dict(kind='candidate_query'))
    for j in range(dimension):
        add({j:1},0,dict(kind='small_support'));add({j:-1},-1,dict(kind='small_support'))
    for i,j in pairs:
        z=position[i,j]
        add({i:1,z:-1},0,dict(kind='small_support'));add({j:1,z:-1},0,dict(kind='small_support'))
        add({z:1,i:-1,j:-1},-1,dict(kind='small_support'))
    for i,j,k in combinations(range(n),3):
        a=position[i,j];b=position[i,k];c=position[j,k]
        add({i:1,a:-1,b:-1,c:1},0,dict(kind='small_support'))
        add({j:1,a:-1,c:-1,b:1},0,dict(kind='small_support'))
        add({k:1,b:-1,c:-1,a:1},0,dict(kind='small_support'))
        add({i:-1,j:-1,k:-1,a:1,b:1,c:1},-1,dict(kind='small_support'))
    for form in roots:
        constant=int(form[0]);linear=[*map(int,form[1:]),*([0]*(n-len(form)+1))]
        if len(linear)!=n:raise ValueError('root exceeds current physical coordinates')
        values=[constant*a+a*(a-1)//2 for a in linear]
        values.extend(linear[i]*linear[j]for i,j in pairs)
        add(dict(enumerate(values)),-constant*(constant-1)//2,dict(kind='integer_root',form=[constant,*linear]))
    indices=[];columns=[];values=[]
    for r,row in enumerate(rows):
        for j,v in row.items():indices.append(r);columns.append(j);values.append(v)
    matrix=sparse.csr_matrix((values,(indices,columns)),shape=(len(rows),dimension),dtype=np.int64)
    return matrix,np.asarray(bounds,dtype=np.int64),rows,tags


def verify_dual(data):
    P=data['parent_coefficients'];Q=data['coefficients'];n=data['core_variables'];pairs=list(combinations(range(n),2))
    masks=[*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in pairs)];dimension=len(masks)
    total=[0]*dimension;bound=0;queries=set()
    for item in data['exact_dual_premises']:
        row={int(i):int(v)for i,v in item['coefficients']};rhs=item['rhs'];weight=item['weight'];tag=item['tag']
        if weight>=0 or any(not 0<=j<dimension for j in row):raise ValueError('invalid GE Farkas sign or monomial index')
        if tag['kind']=='parent_query':
            if row!={i:v for i,v in enumerate(P[:-1])if v}or rhs!=1-P[-1]:raise ValueError('parent query changed')
            queries.add('parent')
        elif tag['kind']=='candidate_query':
            if row!={i:-v for i,v in enumerate(Q[:-1])if v}or rhs!=Q[-1]:raise ValueError('candidate query changed')
            queries.add('candidate')
        elif tag['kind']=='small_support':
            support=0
            for j in row:support|=masks[j]
            axes=[j for j in range(n)if support>>j&1]
            if len(axes)>3:raise ValueError('small support row exceeds independent truth-table verifier')
            for code in range(1<<len(axes)):
                word=sum((code>>i&1)<<axis for i,axis in enumerate(axes))
                if sum(v for j,v in row.items()if word&masks[j]==masks[j])<rhs:raise ValueError('claimed valid inequality is false on a Boolean assignment')
        elif tag['kind']=='integer_root':
            form=tag['form'];c=form[0];a=form[1:]
            if len(a)!=n or any(type(v)is not int for v in form):raise ValueError('exact integer affine root required')
            expected=[c*v+v*(v-1)//2 for v in a]+[a[i]*a[j]for i,j in pairs]
            if row!={i:v for i,v in enumerate(expected)if v}or rhs!=-c*(c-1)//2:raise ValueError('integer adjacent-root identity differs')
        else:raise ValueError('unknown proof premise')
        for j,v in row.items():total[j]+=weight*v
        bound+=weight*rhs
    if any(total)or bound>=0 or queries!={'parent','candidate'}:raise ValueError('exact global dual fails coefficient annihilation,negative RHS,or query binding')
    return dict(all_valid_inequalities_verified_by_small_truth_tables_or_integer_root_identity=True,
                all_coefficients_annihilated_exactly=True,exact_negative_RHS=bound,
                strict_positive_integer_gap_off_parent=True)


def prove(P,Q,n,output,roots=(),seconds=45):
    import gurobipy as gp
    started=time.monotonic();A,rhs,rows,tags=build(P,Q,n,roots)
    result=dict(format='cryptoqubo.global-gap-quadratic-relaxation.v1',status='global_gap_relaxation_unresolved_NOT_infeasibility',
                parent_coefficients=list(P),coefficients=list(Q),core_variables=n,relaxation_rows=A.shape[0],relaxation_columns=A.shape[1])
    output.parent.mkdir(parents=True,exist_ok=True);atomic_json(output,result)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('strengthened_exact_global_gap',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
            model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1
            variables=model.addMVar(A.shape[1],lb=-gp.GRB.INFINITY);constraints=model.addMConstr(A.astype(float),variables,gp.GRB.GREATER_EQUAL,rhs)
            model.setObjective(0);model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-started));model.optimize()
            result.update(LP_status=int(model.Status),solver_seconds=float(model.Runtime))
            if model.Status==gp.GRB.INFEASIBLE:
                ray=np.asarray(constraints.FarkasDual);support=np.flatnonzero(abs(ray)>1e-9)
                selected=A[support].toarray();proof=compact_farkas(selected,rhs[support],len(support),ray[support])
                result.update(status='numerical_global_relaxation_infeasibility_REQUIRES_exact_dual',numeric_dual_support=len(support))
                if proof:
                    premises=[]
                    for local,w in proof['weights']:
                        i=int(support[local]);premises.append(dict(coefficients=[[j,v]for j,v in rows[i].items()],rhs=int(rhs[i]),weight=int(w),tag=tags[i]))
                    result['exact_dual_premises']=premises;result['independent_dual_audit']=verify_dual(result)
                    result['status']='global_parent_gap_exact_dual_verified'
            elif model.SolCount:
                point=np.asarray(variables.X)[:n];result.update(status='fractional_global_relaxation_feasible_NOT_a_counterexample',fractional_inputs=list(map(float,point)))
                rng=np.random.default_rng(1127)
                for bits in(np.rint(point).astype(np.int64),*[(rng.random(n)<point).astype(np.int64)for _ in range(256)]):
                    word=sum(int(v)<<i for i,v in enumerate(bits));p=evaluate(P,word,n);q=evaluate(Q,word,n)
                    if p>=1 and q<=0:
                        result.update(status='exact_global_gap_counterexample',word=word,parent_energy=p,candidate_energy=q);break
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print(result['status'],'rows',len(rhs),'seconds',result['seconds'],flush=True);return result


def run(native,parent_ratio,roots,output,seconds=45):
    saved=json.loads(native.read_text());parent=json.loads(parent_ratio.read_text());bank=json.loads(roots.read_text())if roots else{}
    result=prove(parent['parent_coefficients'],saved['coefficients'],saved['core_variables'],output,bank.get('root_coefficients',()),seconds)
    result.update(native_candidate_sha256=hashlib.sha256(native.read_bytes()).hexdigest(),parent_ratio_sha256=hashlib.sha256(parent_ratio.read_bytes()).hexdigest(),
                  source_problem_sha256=saved['source_problem_sha256'],carry_sha256=saved['carry_sha256'])
    if roots:result['root_bank_sha256']=hashlib.sha256(roots.read_bytes()).hexdigest()
    atomic_json(output,result);return result


def control(output):
    P=(1,1,0,-2,0,0,0);Q=(-3,3,1,0,0,0,0)
    positive=prove(P,tuple(4*a+b for a,b in zip(P,Q)),3,output.with_suffix('.positive.json'),seconds=5)
    negative=prove(P,tuple(3*a+b for a,b in zip(P,Q)),3,output.with_suffix('.negative.json'),seconds=5)
    if positive['status']!='global_parent_gap_exact_dual_verified'or negative['status']!='exact_global_gap_counterexample':raise ValueError('strengthened relaxation exact controls failed')
    atomic_json(output,dict(status='global_quadratic_relaxation_controls_passed'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('native','parent-ratio','roots'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=45);p.add_argument('--control',action='store_true');a=p.parse_args()
    if a.control:control(a.output)
    elif a.native and a.parent_ratio:run(a.native,a.parent_ratio,a.roots,a.output,a.seconds)
    else:p.error('source-bound native point and actual parent polynomial required')
