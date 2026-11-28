"""One-shot joint representative/coefficient MILP for a fixed affine radix.

Coefficients are continuous with a declared generous cap, not maxQ2.
Indicators select one zero per semantic input; every invalid word has gap
at least1. Integer exactification and full-cube checking gate any positive.
Timeout and infeasibility are scoped to this fixed chart and coefficient cap.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_affine_square_witness_lp import square_case
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates,score
from compiler.quadratic_rectangle_trade import batch_rectangle_trades,verify_rectangle_trade
from sat_qubo.modular_cache import load_modular_cache


def solve(case,cap=2048,seconds=35,initial=None):
    import gurobipy as gp
    began=time.monotonic();p=case['modulus'];L=case['left_basis'];R=case['right_basis']
    a=case.get('left_offset',0);b=case.get('right_offset',0)
    F,valid,groups=square_case(p,L,R,a,b);rhs=(~valid).astype(np.int64)
    words=list(map(int,np.flatnonzero(valid)));index={w:i for i,w in enumerate(words)}
    left=[(a+sum(v*(w>>i&1)for i,v in enumerate(L)))%p for w in range(1<<len(L))]
    right=[(b+sum(v*(w>>i&1)for i,v in enumerate(R)))%p for w in range(1<<len(R))]
    cuts,cut_info=batch_rectangle_trades([(x,x*x%p)for x in left],right,maximum=8192)
    for trade in cuts:verify_rectangle_trade(trade,len(L)+len(R),valid)
    result=dict(modulus=p,left_basis=L,right_basis=R,left_offset=a,right_offset=b,
                variables=len(L)+len(R),physical_auxiliaries=0,coefficient_cap=cap,
                status='joint_square_model_unresolved_NOT_infeasibility',preloaded_trades=cut_info,
                exact_trade_blocks=cuts,coefficients_continuous=True,
                all_arithmetic_representatives_eligible=True)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('joint_square_representative_and_separator',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.6
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-began))
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.DualReductions=0
            q=model.addMVar(F.shape[1],lb=-cap,ub=cap)
            z=model.addMVar(len(words),vtype=gp.GRB.BINARY)
            model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,rhs.astype(float))
            for group in groups:model.addConstr(z[[index[int(w)]for w in group]].sum()==1)
            qlist=q.tolist();zlist=z.tolist()
            for word in words:
                expression=gp.LinExpr(F[word].astype(float).tolist(),qlist)
                model.addGenConstrIndicator(zlist[index[word]],True,expression,gp.GRB.LESS_EQUAL,0)
            for trade in cuts:model.addConstr(gp.quicksum(zlist[index[w]]for w in trade['zero_words'])<=3)
            if initial is not None:
                q.Start=np.asarray(initial,dtype=float);energy=F@np.asarray(initial,dtype=float)
                chosen={int(next(w for w in group if abs(energy[w])<1e-7))for group in groups}
                z.Start=np.asarray([int(w in chosen)for w in words])
            model.setObjective(0)
            model.optimize()
            result.update(solver_status=int(model.Status),sol_count=int(model.SolCount),
                          nodes=float(model.NodeCount),iterations=float(model.IterCount))
            if model.Status==gp.GRB.INFEASIBLE:
                result['status']='joint_fixed_chart_bounded_coefficient_model_infeasible_NOT_general_UNSAT'
            if model.SolCount:
                point=np.asarray(q.X);selected=[words[i]for i,v in enumerate(z.X)if v>.5]
                result.update(status='joint_continuous_square_feasible_REQUIRES_exactification',
                              selected_words=selected,continuous_coefficients=point.tolist())
                for candidate in common_denominator_candidates(point,F[selected],maximum=10**9,denominator_limit=4096):
                    if sum(map(abs,candidate))>=(1<<52):continue
                    E=F.astype(np.int64)@np.asarray(candidate,dtype=np.int64)
                    if np.any(E<rhs)or any(not np.any(E[group]==0)for group in groups):continue
                    result.update(status='joint_integer_square_HIT_REQUIRES_independent_audit',
                                  coefficients=list(candidate),score=list(score(candidate)),
                                  all_zero_words=list(map(int,np.flatnonzero(E==0))),
                                  minimum_energy=int(E.min()),minimum_invalid_energy=int(E[~valid].min()))
                    break
    result['seconds']=time.monotonic()-began
    return result


def controls(catalog,output):
    cache=load_modular_cache(catalog);records=[]
    for p in(5,11,13):
        e=cache[p,-1,True];case=dict(modulus=p,left_basis=list(e[2]),right_basis=list(e[4]))
        r=solve(case,cap=4096,seconds=15,initial=e[6]);records.append(r)
        atomic_json(output,dict(status='joint_square_controls_in_progress',records=records))
        if not r.get('coefficients'):raise ValueError('joint model lost known positive square control')
    unseeded=solve(dict(modulus=5,left_basis=[1,2,3],right_basis=[1,4]),cap=4096,seconds=15)
    negative=solve(dict(modulus=7,left_basis=[1,2,4],right_basis=[1,2,4]),cap=4096,seconds=15)
    if not unseeded.get('coefficients')or negative.get('solver_status')!=3:
        raise ValueError('unseeded positive or independently Hall-negative joint control failed')
    atomic_json(output,dict(status='joint_square_known_positive_controls_passed',records=records,
                           unseeded=unseeded,Hall_negative=negative))


def run(source,output,seconds=35,cap=2048):
    source_bytes=source.read_bytes();report=json.loads(source_bytes);queries=report['queries']
    # Same chart as an observed SAT/LP query; no new randomized search space.
    case=max(queries,key=lambda q:(q['LP_queries'],-q['seconds']))
    result=solve(case,cap,seconds)
    result.update(source_sha256=hashlib.sha256(source_bytes).hexdigest(),
                  source_query_index=queries.index(case),source_LP_queries=case['LP_queries'])
    atomic_json(output,result)
    print(result['modulus'],result['variables'],result['status'],result['nodes'],result['seconds'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path)
    parser.add_argument('--catalog',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--control',action='store_true')
    parser.add_argument('--seconds',type=float,default=35)
    parser.add_argument('--cap',type=int,default=2048)
    a=parser.parse_args()
    if a.control:controls(a.catalog,a.output)
    else:run(a.source,a.output,a.seconds,a.cap)
