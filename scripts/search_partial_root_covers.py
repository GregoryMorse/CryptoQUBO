"""LP-first unit-output partial-root cover discovery,not general QUBO search.

For D=(1-2h)*B,a partial root is an integer c with D*c Boolean. It covers
rows where D*c=1. If even the real relaxation cannot cover one row,no sum
of this partial-root family can cover the graph,regardless of root count.
LP points are rounded and exact-tested;bounded integer mode is only used
when rounding fails. A full integer cover gives a globally nonnegative cell.
"""
from pathlib import Path
from itertools import product
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditional_scalar_charts import compact_farkas
from scripts.search_all_retained_count import published_teacher_forms
from compiler.partial_root_cover import partial_root_cell,verify_cover


def solve(env,B,h,seconds=20,maximum_roots=32,integer_seconds=1.5):
    import gurobipy as gp
    started=time.monotonic();D=(1-2*h[:,None])*B;matrix=np.vstack([D,-D]);rhs=np.r_[np.zeros(len(B),dtype=np.int64),-np.ones(len(B),dtype=np.int64)]
    result=dict(status='partial_root_cover_unresolved_NOT_infeasibility',roots=[],queries=[],real_row_obstruction_excludes_any_number_of_unit_output_roots=False)
    uncovered=np.ones(len(B),dtype=bool);attempted=set();known_roots=set();forced=None
    with gp.Model('LP_first_partial_root_cover',env=env)as model:
        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.75
        model.Params.Method=1;model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
        c=model.addMVar(B.shape[1],lb=-gp.GRB.INFINITY);ge=model.addConstr(matrix.astype(float)@c>=rhs)
        while time.monotonic()-started<seconds and len(result['roots'])<maximum_roots:
            choices=[i for i in np.flatnonzero(uncovered)if int(i)not in attempted]
            if not choices:break
            row=int(choices[0]);attempted.add(row)
            if forced is not None:model.remove(forced)
            forced=model.addConstr(D[row].astype(float)@c>=1)
            model.setObjective(-D[uncovered].sum(axis=0).astype(float)@c)
            model.Params.TimeLimit=min(2,max(.01,seconds-(time.monotonic()-started)));model.optimize()
            query=dict(forced_care_row=row,LP_status=int(model.Status));result['queries'].append(query)
            if model.Status==gp.GRB.INFEASIBLE:
                F=np.vstack([matrix,D[row]]);bounds=np.r_[rhs,1];ray=np.r_[np.asarray(ge.FarkasDual),float(forced.FarkasDual)]
                proof=compact_farkas(F,bounds,len(F),ray)
                if proof:
                    result.update(status='exact_row_uncoverable_by_any_partial_root_cover',obstruction_row=row,farkas=proof,
                                  real_row_obstruction_excludes_any_number_of_unit_output_roots=True)
                else:result['status']='numerical_partial_root_row_infeasibility_NOT_exact'
                break
            if not model.SolCount:continue
            point=np.asarray(c.X);candidate=np.rint(point).astype(np.int64)
            def valid(v):
                if np.max(abs(v),initial=0)>10**6:return False
                image=D@v
                return bool(image[row]==1 and np.all((image==0)|(image==1)))
            if not valid(candidate)and time.monotonic()-started+1<seconds:
                start=point.copy();c.VType=gp.GRB.INTEGER;c.Start=np.rint(start)
                model.Params.SolutionLimit=1;model.Params.MIPFocus=1;model.Params.TimeLimit=min(integer_seconds,max(.01,seconds-(time.monotonic()-started)));model.optimize()
                query.update(integer_status=int(model.Status),integer_solutions=int(model.SolCount))
                if model.SolCount:candidate=np.rint(c.X).astype(np.int64)
                c.VType=gp.GRB.CONTINUOUS;model.Params.SolutionLimit=2000000000
            if valid(candidate):
                signature=tuple(map(int,candidate));image=D@candidate
                if signature not in known_roots:
                    newly=int(np.sum(uncovered&(image!=0)));known_roots.add(signature);result['roots'].append(list(signature));uncovered&=(image==0)
                    query.update(integer_root=True,newly_covered=newly,remaining_uncovered=int(np.sum(uncovered)))
            if not np.any(uncovered):
                forms=result['roots'];q=partial_root_cell(forms)
                audit=verify_cover(forms,B[:,1:].tolist(),list(map(int,h)),q)
                result.update(status='integer_globally_nonnegative_partial_root_cover_REQUIRES_native_compilation',coefficients=list(q),care_audit=audit)
                break
    result.update(seconds=time.monotonic()-started,remaining_uncovered=int(np.sum(uncovered)),maximum_roots=maximum_roots,
                  no_general_QUBO_infeasibility_claim=True)
    return result


def run(source,carry,candidates,output,seconds=110,maximum_roots=32,all_phases=False,exclude_phases=()):
    import gurobipy as gp
    started=time.monotonic()
    if output.exists()or not 1<=seconds<=150:raise ValueError('fresh bounded root-cover portfolio required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    known=json.loads(carry.read_text());prior=json.loads(candidates.read_text())
    if(prior['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or prior['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()
            or not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)
            or not np.array_equal(A@teacher.T//2,old)):raise ValueError('actual care or teacher binding differs')
    selected=prior['queries']if all_phases else[q for q in prior['queries']if q.get('coefficients')]
    selected=[q for q in selected if q['phase_mask']not in exclude_phases]
    result=dict(format='cryptoqubo.partial-root-cover-portfolio.v1',status='partial_root_portfolio_unfinished_NOT_infeasibility',
                source_problem_sha256=prior['source_problem_sha256'],carry_sha256=prior['carry_sha256'],
                source_candidate_sha256=hashlib.sha256(candidates.read_bytes()).hexdigest(),queries=[],
                excluded_previously_tested_phases=list(exclude_phases),
                public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for query in selected:
            if time.monotonic()-started>=seconds:break
            pair=query['pair'];kept=query['retained_input_axes']if'retained_input_axes'in query else[j for j in range(len(teacher))if j not in pair]
            B=np.column_stack([A,old[:,kept]]);phi=np.asarray([query['phase_mask']>>j&1 for j in range(A.shape[1])],dtype=np.int64)
            h=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phi%2)
            record=solve(env,B,h,min(25,max(.01,seconds-(time.monotonic()-started))),maximum_roots)
            record.update(pair=pair,phase_mask=query['phase_mask'],retained_input_axes=kept);result['queries'].append(record)
            result['seconds']=time.monotonic()-started;atomic_json(output,result)
            if record.get('coefficients'):
                result['status']='globally_nonnegative_partial_root_cover_REQUIRES_native_compilation';break
    if len(result['queries'])==len(selected)and'REQUIRES'not in result['status']:result['status']='submitted_partial_root_cover_portfolio_complete_NOT_all_QUBOs'
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print([(q['phase_mask'],q['status'],len(q['roots']),q['remaining_uncovered'])for q in result['queries']],flush=True);return result


def control(output):
    import gurobipy as gp
    cases=[]
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for n in(2,3):
            B=np.asarray([[1,*bits]for bits in product((0,1),repeat=n)],dtype=np.int64)
            h=np.prod(B[:,1:],axis=1)if n==2 else(B[:,1:].sum(axis=1)>=2).astype(np.int64)
            r=solve(env,B,h,8,maximum_roots=8)
            if not r.get('coefficients'):raise ValueError('AND/majority root-cover control failed')
            cases.append(r)
        B=np.asarray([[1,*bits]for bits in product((0,1),repeat=2)],dtype=np.int64);h=B[:,1]^B[:,2]
        negative=solve(env,B,h,5,maximum_roots=8)
        if not negative.get('farkas'):raise ValueError('XOR nonseparable partial-root negative control failed')
    atomic_json(output,dict(status='shared_output_partial_root_cover_controls_passed',cases=cases,negative=negative));print('shared-output AND/majority and exact XOR-negative controls passed',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidates'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=110);p.add_argument('--maximum-roots',type=int,default=32)
    p.add_argument('--all-phases',action='store_true');p.add_argument('--control',action='store_true')
    p.add_argument('--exclude-phase',type=int,action='append',default=[]);a=p.parse_args()
    if a.control:control(a.output)
    elif all((a.source,a.carry,a.candidates)):run(a.source,a.carry,a.candidates,a.output,a.seconds,a.maximum_roots,a.all_phases,a.exclude_phase)
    else:p.error('actual source,teacher,and candidate targets required')
