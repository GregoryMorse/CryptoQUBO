"""Enumerate distinct fixed-cardinality cell sets, not coefficient vectors.

Exact set no-good cuts avoid permutations of the same solution. Fixing the
known feasible cardinality avoids spending the diversity budget proving a
smaller size. Every selected set must satisfy the exact XOR coordinates.
"""
import time


def validate_selection(data,selected,cardinality):
    if len(selected)!=cardinality or len(set(selected))!=cardinality:
        raise ValueError('fixed-cardinality distinct cell set required')
    actual=0
    for i in selected:
        if type(i)is not int or not 0<=i<len(data['codes']):
            raise ValueError('selected cell index out of range')
        actual^=data['codes'][i]
    if actual!=data['target']:
        raise ValueError('selected cell set fails exact coordinate syndrome')
    return True


def enumerate_fixed(data,*,cardinality=6,seconds=50,maximum_solutions=8,seed=None):
    if not 1<=cardinality<=8 or not 0<seconds<=90 or not 1<=maximum_solutions<=16:
        raise ValueError('finite fixed-cell diversity budget required')
    if len(data['codes'])>40000 or len(data['rows'])>512 or data['nonzeros']>2000000:
        raise ValueError('bounded sparse fixed-cell model required')
    import gurobipy as gp
    started=time.monotonic();records=[];runs=[];known=set()
    if seed is not None:
        validate_selection(data,seed,cardinality)
        records.append(dict(selected=sorted(seed),known_seed=True));known.add(tuple(sorted(seed)))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('fixed_cardinality_cell_diversity',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.8
            model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.SolutionLimit=1
            model.Params.IntFeasTol=1e-9;model.Params.FeasibilityTol=1e-9
            x=model.addVars(len(data['codes']),vtype=gp.GRB.BINARY)
            wraps=model.addVars(len(data['rows']),vtype=gp.GRB.INTEGER,lb=0,ub=cardinality//2)
            for j,indices in enumerate(data['rows']):
                model.addConstr(gp.quicksum(x[i] for i in indices)-2*wraps[j]==(data['target']>>j&1))
            model.addConstr(gp.quicksum(x.values())==cardinality);model.setObjective(0)
            if seed is not None:
                model.addConstr(gp.quicksum(x[i] for i in seed)<=cardinality-1)
            while len(records)<maximum_solutions and time.monotonic()-started<seconds:
                remaining=seconds-(time.monotonic()-started)
                model.Params.TimeLimit=max(.01,min(15,remaining));model.Params.Seed=1950+len(runs)*541
                model.optimize()
                run=dict(status=int(model.Status),seconds=float(model.Runtime),solutions=int(model.SolCount))
                runs.append(run)
                if not model.SolCount:
                    if model.Status==gp.GRB.INFEASIBLE:
                        break
                    continue
                selected=sorted(i for i in range(len(data['codes'])) if x[i].X>.5)
                validate_selection(data,selected,cardinality);key=tuple(selected)
                if key in known:
                    raise ValueError('no-good cut admitted a repeated cell set')
                known.add(key);records.append(dict(selected=selected,known_seed=False,solver_run=len(runs)-1))
                model.addConstr(gp.quicksum(x[i] for i in selected)<=cardinality-1)
    return dict(records=records,solver_runs=runs,seconds=time.monotonic()-started,
        complete_all_fixed_cell_sets_NOT_claimed=True)
