"""Integer coefficient trim of a verified feasible conditional scalar chart.

An existing integer graph is the incumbent. No guessed coefficient cap and
no new radix/phase search;native global composition remains a separate gate.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_conditional_scalar_charts import graph_matrix, exact_graph, conditional_lower_bound, solve_graph
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_all_retained_count import published_teacher_forms


def run(source,carry,candidate,output,*,seconds=65,continuous_objective=None):
    import gurobipy as gp
    started=time.monotonic()
    if output.exists() or not 1<=seconds<=90:raise ValueError('fresh bounded polish required')
    prior=json.loads(candidate.read_text());known=json.loads(carry.read_text())
    if(prior['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()
            or prior['carry_sha256']!=hashlib.sha256(carry.read_bytes()).hexdigest()):raise ValueError('candidate belongs to another actual care')
    with np.load(source,allow_pickle=False)as f:A=f['A'];old=f['old'];teacher=f['teacher_forms']
    if not np.array_equal(published_teacher_forms(known,A.shape[1]),teacher)or not np.array_equal(A@teacher.T//2,old):raise ValueError('teacher changed')
    found=[q for q in prior['queries']if q.get('coefficients')]
    if len(found)!=1:raise ValueError('one verified source candidate required')
    before=found[0];pair=before['pair'];mask=before['phase_mask'];kept=before['retained_input_axes']
    inputs=np.column_stack([A[:,1:],old[:,kept]])if kept else A[:,1:]
    phi=np.asarray([mask>>j&1 for j in range(A.shape[1])],dtype=np.int64)
    target=np.bitwise_xor.reduce(old[:,pair],axis=1)^(A@phi%2)
    X,good,bad,rhs=graph_matrix(inputs,target);initial=tuple(before['coefficients'])
    if not exact_graph(initial,X,good,bad):raise ValueError('source integer graph failed exact replay')
    if continuous_objective:
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            entry=solve_graph(env,inputs,target,max(.01,seconds-(time.monotonic()-started)),objective=continuous_objective)
        entry.update(pair=pair,phase_mask=mask,retained_input_axes=kept)
        result=dict(prior,format='cryptoqubo.continuous-conditional-scalar-trim.v1',
                    status=entry['status'],queries=[entry],source_candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
                    seconds=time.monotonic()-started)
        atomic_json(output,result);print('continuous',continuous_objective,'status',entry['status'],
                                        'numeric maxQ',entry.get('numeric_maxQ'),'exact integer maxQ',entry.get('coefficient_max'),flush=True)
        return result
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',2);env.start()
        with gp.Model('integer_feasible_conditional_chart_trim',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=2;model.Params.SoftMemLimit=1.5
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1;model.Params.Heuristics=.5
            q=model.addMVar(X.shape[1],lb=-gp.GRB.INFINITY,vtype=gp.GRB.INTEGER)
            radius=model.addVar(lb=0,vtype=gp.GRB.INTEGER)
            absolute=model.addMVar(X.shape[1],lb=0)
            model.addConstr(X.astype(float)@q>=rhs);model.addConstr(X[good].sum(axis=0).astype(float)@q==0)
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.addConstr(absolute>=q);model.addConstr(absolute>=-q)
            model.setObjectiveN(radius,0,priority=2);model.setObjectiveN(absolute.sum(),1,priority=1)
            q.Start=np.asarray(initial,dtype=float);radius.Start=max(map(abs,initial));absolute.Start=np.abs(initial)
            model.Params.TimeLimit=max(.01,seconds-(time.monotonic()-started));model.optimize()
            record=dict(before)
            if model.SolCount:
                integers=tuple(map(int,np.rint(q.X)))
                if not exact_graph(integers,X,good,bad):raise ValueError('polished incumbent is not exact')
                lower=conditional_lower_bound(integers)
                record.update(coefficients=list(integers),global_Boolean_energy_lower_bound=lower,
                              sufficient_gap_one_parent_multiplier=1-lower,
                              coefficient_max=max(map(abs,integers)),nonzero_coefficients=sum(v!=0 for v in integers))
            result=dict(prior,format='cryptoqubo.polished-conditional-scalar-chart.v1',
                        status='integer_conditional_chart_REQUIRES_native_compilation',queries=[record],
                        source_candidate_sha256=hashlib.sha256(candidate.read_bytes()).hexdigest(),
                        initial_cell_maxQ=max(map(abs,initial)),integer_solver_status=int(model.Status),
                        integer_solutions=int(model.SolCount),global_coefficient_optimality_NOT_independently_proved=True,
                        seconds=time.monotonic()-started)
    atomic_json(output,result);print('conditional cell maxQ',result['initial_cell_maxQ'],'->',record['coefficient_max'],
                                    'negative-coefficient bound',record['global_Boolean_energy_lower_bound'],flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','candidate','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=65)
    p.add_argument('--continuous-objective',choices=('maxQ','negative_sum'))
    a=p.parse_args()
    run(a.source,a.carry,a.candidate,a.output,seconds=a.seconds,continuous_objective=a.continuous_objective)
