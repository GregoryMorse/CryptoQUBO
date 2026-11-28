"""One globally nonnegative adjacent-root cell with free output weight.

Seek integer c,a with a>=2 and 0<=B*c-a*h<=1 on COMPLETE actual care.
The resulting t(t-1)/2 has exactly the required scalar output on that care,
is nonnegative on the entire integer lattice, and needs no parent repair.
The usual0..3counter is only a=2;the output weight is NOT fixed here.
This remains one root cell,not an arbitrary-QUBO feasibility decision.
"""
from pathlib import Path
from itertools import product
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.search_all_retained_count import published_teacher_forms
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def verify_point(B,h,c,a):
    if type(a)is not int or a<2 or any(type(v)is not int for v in c):return False
    if sum(map(abs,c))+a>=1<<40:return False
    values=B@np.asarray(c,dtype=np.int64)-a*h
    return bool(np.all((values==0)|(values==1)))


def solve(env,B,h,seconds=3):
    import gurobipy as gp
    started=time.monotonic();F=np.column_stack([B,-h]);lower=np.r_[np.zeros(B.shape[1],dtype=np.int64),1]
    matrix=np.vstack([F,-F,lower]);rhs=np.r_[np.zeros(len(B),dtype=np.int64),-np.ones(len(B),dtype=np.int64),2]
    with gp.Model('variable_output_weight_adjacent_root',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Method=1
        model.Params.InfUnbdInfo=1;model.Params.DualReductions=0;model.Params.TimeLimit=max(.01,seconds)
        z=model.addMVar(B.shape[1]+1,lb=-gp.GRB.INFINITY)
        ge=model.addConstr(matrix.astype(float)@z>=rhs);model.setObjective(0);model.optimize()
        record=dict(LP_status=int(model.Status),status='variable_root_unresolved_NOT_infeasibility')
        if model.Status==gp.GRB.INFEASIBLE:
            proof=compact_farkas(matrix,rhs,len(matrix),np.asarray(ge.FarkasDual))
            record.update(status='exact_single_variable_weight_root_infeasible'if proof else'numerical_single_root_infeasibility_NOT_exact',farkas=proof)
        elif model.SolCount:
            start=np.rint(z.X);z.VType=gp.GRB.INTEGER;z.Start=start;model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-started));model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.optimize()
            record.update(integer_status=int(model.Status),integer_solutions=int(model.SolCount))
            if model.SolCount:
                point=list(map(int,np.rint(z.X)));c=point[:-1];a=point[-1]
                if not verify_point(B,h,c,a):raise ValueError('integer variable-weight root failed exact replay')
                q=adjacent_root_penalty(c[0],(*c[1:],-a))
                record.update(status='integer_globally_nonnegative_root_REQUIRES_native_compilation',
                              input_form=c,output_weight=a,coefficients=list(q),coefficient_max=max(map(abs,q)),
                              wrong_output_excluded_by_abs_weight_at_least_two=True,
                              parent_penalty_multiplier_required_for_this_cell=1)
    record['seconds']=time.monotonic()-started;return record


def run(source,carry,separators,output,seconds=95):
    import gurobipy as gp
    started=time.monotonic()
    if output.exists()or not 1<=seconds<=120:raise ValueError('fresh bounded variable-root portfolio required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    known=json.loads(carry.read_text());prior=json.loads(separators.read_text())
    if(prior['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or prior['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()
            or not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)
            or not np.array_equal(A@teacher.T//2,old)):raise ValueError('source truth binding differs')
    targets=sorted((q for q in prior['queries']if q.get('exact_separator')),key=lambda q:(len(q['support']),q['pair'],q['phase_mask']))
    result=dict(format='cryptoqubo.free-output-weight-root-portfolio.v1',status='root_portfolio_unfinished_NOT_infeasibility',
                source_problem_sha256=prior['source_problem_sha256'],carry_sha256=prior['carry_sha256'],
                queries=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for query in targets:
            if time.monotonic()-started>=seconds:break
            pair=query['pair'];mask=query['phase_mask'];kept=[j for j in range(len(teacher))if j not in pair]
            B=np.column_stack([A,old[:,kept]]);phi=np.asarray([mask>>j&1 for j in range(A.shape[1])],dtype=np.int64)
            h=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phi%2)
            record=solve(env,B,h,min(3,max(.01,seconds-(time.monotonic()-started))))
            record.update(pair=pair,phase_mask=mask,retained_input_axes=kept);result['queries'].append(record);atomic_json(output,result)
            if record.get('coefficients'):
                result['status']='globally_nonnegative_variable_root_REQUIRES_native_compilation';break
    if len(result['queries'])==len(targets)and'REQUIRES'not in result['status']:result['status']='submitted_single_root_portfolio_complete_NOT_all_QUBOs'
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print(result['status'],'queries',len(result['queries']),flush=True);return result


def control(output):
    import gurobipy as gp
    B=np.asarray([[1,*bits]for bits in product((0,1),repeat=3)],dtype=np.int64);h=(B[:,1:].sum(axis=1)>=2).astype(np.int64)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start();r=solve(env,B,h,5)
    if not r.get('coefficients')or not verify_point(B,h,r['input_form'],r['output_weight']):raise ValueError('variable root majority control failed')
    atomic_json(output,r);print('variable output-weight root exact control passed',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','separators'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=95);p.add_argument('--control',action='store_true')
    a=p.parse_args()
    if a.control:control(a.output)
    elif all((a.source,a.carry,a.separators)):run(a.source,a.carry,a.separators,a.output,a.seconds)
    else:p.error('actual source, teacher, and separated targets required')
