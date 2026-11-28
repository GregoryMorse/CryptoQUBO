"""Select at most six fixed verified cells; do NOT solve QUBO coefficients.

The complete four-cell join has closed the lower rung. Sparse exact XOR
coordinates feed a small-row Gurobi/CP-SAT feasibility model. Every positive
is checked in the ORIGINAL 4096-bit syndrome and compositional arithmetic.
Timeouts, numeric statuses, and empty incumbents are not infeasibility.
"""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.affine_port_dyadic_lift import wires,make_bank,construct,verify
from compiler.zero_chart_dyadic_lift import chart
from compiler.sparse_xor_cell_selection import coordinates
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics


def select(data,solver,seconds,maximum_cells=6,minimum_cells=5,hints=None,forced_indices=(),improve_incumbent=False):
    count=len(data['codes']);rows=data['rows'];target=data['target']
    if solver=='gurobi':
        import gurobipy as gp
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
            with gp.Model('sparse_fixed_cell_selection',env=env) as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
                model.Params.TimeLimit=seconds;model.Params.MIPFocus=1;model.Params.Heuristics=.5
                if not improve_incumbent:model.Params.SolutionLimit=1
                model.Params.Seed=1938
                x=model.addVars(count,vtype=gp.GRB.BINARY)
                wraps=model.addVars(len(rows),vtype=gp.GRB.INTEGER,lb=0,ub=maximum_cells//2)
                if any(type(i)is not int or not 0<=i<count for i in forced_indices):
                    raise ValueError('forced cell index out of range')
                for i in forced_indices:model.addConstr(x[i]==1)
                if hints is not None:
                    hinted=set(hints);actual=0
                    for i in hinted:
                        actual^=data['codes'][i]
                    if actual!=target:
                        raise ValueError('sparse-cell hint must itself be an exact feasible XOR seed')
                    for i in range(count):
                        x[i].VarHintVal=int(i in hinted)
                        x[i].VarHintPri=int(i in hinted)
                    if minimum_cells<=len(hinted)<=maximum_cells:
                        for i in range(count):
                            x[i].Start=int(i in hinted)
                        for j,indices in enumerate(rows):
                            wraps[j].Start=(sum(i in hinted for i in indices)-(target>>j&1))//2
                for j,indices in enumerate(rows):
                    model.addConstr(gp.quicksum(x[i] for i in indices)-2*wraps[j]==(target>>j&1))
                cost=gp.quicksum(x.values());model.addConstr(cost>=minimum_cells);model.addConstr(cost<=maximum_cells)
                model.setObjective(cost,gp.GRB.MINIMIZE);model.optimize()
                result=dict(solver='gurobi',status=int(model.Status),solutions=int(model.SolCount),seconds=float(model.Runtime),
                    selected=[i for i in range(count) if x[i].X>.5] if model.SolCount else None)
                if improve_incumbent:
                    result['cell_count_lower_bound_in_THIS_bank']=float(model.ObjBound)
    else:
        try:
            from ortools.sat.python import cp_model
        except ImportError:
            return dict(solver='cpsat',status='dependency_unavailable_NOT_infeasibility',selected=None)
        model=cp_model.CpModel();x=[model.NewBoolVar(f'x{i}') for i in range(count)]
        for i in forced_indices:model.Add(x[i]==1)
        for j,indices in enumerate(rows):
            model.AddBoolXOr([x[i] for i in indices]+([] if target>>j&1 else [True]))
        model.Add(sum(x)>=minimum_cells);model.Add(sum(x)<=maximum_cells);model.Minimize(sum(x))
        cp=cp_model.CpSolver();cp.parameters.max_time_in_seconds=seconds
        cp.parameters.num_search_workers=2;cp.parameters.random_seed=1938
        cp.parameters.stop_after_first_solution=not improve_incumbent
        status=cp.Solve(model)
        result=dict(solver='cpsat',status=cp.StatusName(status),seconds=cp.WallTime(),
            selected=[i for i in range(count) if cp.Value(x[i])] if status in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None)
    if result['selected'] is not None:
        selected=result['selected'];actual=0
        for i in selected:actual^=data['codes'][i]
        if (not minimum_cells<=len(selected)<=maximum_cells or actual!=target
                or not set(forced_indices)<=set(selected)):
            raise ValueError('selected cells failed independent exact syndrome/bounds replay')
    return result


def run(output,solver,maximum_cells=6):
    if output.exists():
        raise ValueError('fresh immutable fixed-cell selection report required')
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=json.loads((base/'round1926/lift16384.json').read_bytes())['records'][0]
    parent=previous['parent'];four=json.loads((base/'round1934/lift16384.json').read_bytes())['records'][0]
    if (four['parent_fingerprint']!=inverse_leaf_fingerprint(parent)
            or four['join']['status']!='exact_native_four_join_exhausted' or not four['join']['complete']):
        raise ValueError('exact four-cell lower rung for this parent required')
    zeros,columns,carry=chart(parent);mask=(1<<len(zeros))-1;span=BinarySpan((mask,*columns))
    target=span.reduce(carry)[0];bank=make_bank(wires(parent,zeros),span,mask,time.monotonic()+15)
    if len(bank)!=four['cell_cosets']:
        raise ValueError('selected alphabet differs from completed exact four-cell join')
    keys=list(bank);priority=[(len(bank[k][0]['inputs'])!=2,
        sum(len(p['terms']) for p in bank[k][0]['inputs'])) for k in keys]
    data=coordinates(keys,target,priorities=priority)
    report=dict(status='sparse_fixed_cell_selection_started',solver=solver,
        parent_fingerprint=inverse_leaf_fingerprint(parent),parent_variables=parent['variables'],
        cell_columns=len(keys),syndrome_rank=data['rank'],constraint_nonzeros=data['nonzeros'],
        maximum_column_nonzeros=data['maximum_column_nonzeros'],maximum_cells=maximum_cells,candidate=None,
        lower_rung_four_closed=True,public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);print('SPARSE_CELL_MODEL',report,flush=True)
    result=select(data,solver,65,maximum_cells);report['selection']=result
    if result['selected'] is not None:
        indices=result['selected'];residual=carry;syndrome=0
        if not 5<=len(indices)<=maximum_cells or len(set(indices))!=len(indices):
            raise ValueError('optimizer returned an invalid fixed-cell count')
        for i in indices:
            syndrome^=keys[i];residual^=bank[keys[i]][1]
        if syndrome!=target:
            raise ValueError('optimizer failed full ORIGINAL carry syndrome')
        rem,phase=span.reduce(residual)
        if rem:
            raise ValueError('fixed cell selection lost affine carry remainder')
        child=construct(parent,[bank[keys[i]][0] for i in indices],[(phase>>j)&1 for j in range(parent['variables']+1)])
        child['verification']=verify(parent,child);child['metrics']=metrics(child)
        report.update(status='exact_sparse_cell_lift_positive',candidate=child,parent=parent)
    else:
        report['status']='sparse_fixed_cell_search_no_incumbent_NOT_global_infeasibility'
    atomic_json(output,report)
    print('SPARSE_SELECTION_DONE',report['status'],result,
        report['candidate']['metrics'] if report['candidate'] else '',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--solver',choices=('gurobi','cpsat'),required=True)
    p.add_argument('--max-cells',type=int,choices=(5,6),default=6)
    a=p.parse_args();run(a.output,a.solver,a.max_cells)
