"""Jointly choose two high-sector state representatives and a separator.

Do not prescribe a partition, circuit, or Sidon transversal. Keep the known
low arithmetic coordinates, but allow either parity-compatible two-bit state
for EVERY input. Continuous unbounded coefficients are tested first; integer
recovery and complete-cube verification must precede any positive report.
Search selectors never become QUBO variables. Finite scope only.
"""
from pathlib import Path
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_sector_trace_mobius_leaf import class_problem,compile_leaf,verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from scripts.search_trace_relation_window import solve_window,assert_counted_geometry
from scripts.search_free_orbit_fiber_rechart import copied_quality
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


def any_sector_case(exponent,low_rewrite='original',witness_scope='teacher'):
    if exponent not in (10,11):raise ValueError('finite1024/2048 ANY-sector window required')
    if witness_scope not in ('teacher','arithmetic'):
        raise ValueError('explicit teacher or complete arithmetic witness scope required')
    if low_rewrite not in ('original','majority_pair') or (low_rewrite!='original' and exponent!=11):
        raise ValueError('explicit original or finite2048 majority low-coordinate family required')
    if low_rewrite=='majority_pair':
        from scripts.search_majority_trace_rechart import rewritten_trace
        parent=rewritten_trace('pair')
    else:parent=class_problem(exponent,folded_high=True)
    m=1<<exponent;k=parent['k'];H=m//2
    top=tuple(i for i in range(k,len(parent['masks'])) if parent['trace_weights'][i]==H)
    if len(top)!=(5 if low_rewrite=='majority_pair' else 2 if exponent==10 else 4):
        raise AssertionError('unexpected top-sector support')
    keep=tuple(i for i in range(len(parent['masks'])) if i not in top);g=len(keep)+2
    trace=tuple(parent['trace_weights'][i] for i in keep)+(H,H)
    right=tuple(parent['right_weights'][i] for i in keep)+(0,0)
    groups=[];teacher=[]
    for row in parent['zero_rows']:
        base=sum(int(row[i])<<j for j,i in enumerate(keep))
        parity=sum(row[i] for i in top)%2
        groups.append(tuple(base+(v<<len(keep)) for v in range(4) if v.bit_count()%2==parity))
        teacher.append([row[i] for i in keep]+[0,parity])
    bits,F=features(np.arange(1<<g,dtype=np.uint64),g)
    u=(1+bits.astype(np.int64)@np.asarray(right))%m
    t=(2+bits.astype(np.int64)@np.asarray(trace))%m
    valid=(t-u)*u%m==1
    if any(len(group)!=2 or not np.all(valid[list(group)]) for group in groups):
        raise AssertionError('an ANY representative changed the arithmetic or omitted a fibre')
    teacher_groups=tuple(groups)
    if witness_scope=='arithmetic':
        # The first k coordinates are the unchanged binary right controller.
        # Release EVERY retained low-state meaning, not merely the top parity.
        # Every valid cube row belongs to exactly one actual unit-input fibre.
        if keep[:k]!=tuple(range(k)) or any(right[k:]):
            raise AssertionError('complete arithmetic fibres need the canonical right controller')
        buckets=[[] for _ in range(1<<k)]
        for word in np.flatnonzero(valid):buckets[int(word)&((1<<k)-1)].append(int(word))
        if any(not bucket or not set(old)<=set(bucket) for bucket,old in zip(buckets,teacher_groups)):
            raise AssertionError('complete arithmetic fibres lost a unit or teacher control')
        groups=[tuple(bucket) for bucket in buckets]
    problem=dict(parent,masks=tuple(range(g)),trace_weights=trace,right_weights=right,
        zero_rows=teacher,coefficients=(0,)*(g*(g+1)//2+1))
    assert_counted_geometry(problem,0)
    return dict(problem=problem,bits=bits,F=F.astype(float),integerF=F.astype(np.int64),
        valid=valid,groups=groups,parent=parent,retained_axes=keep,removed_axes=top,
        family=('complete_arithmetic_fibre_two_state_cell' if witness_scope=='arithmetic' else
                'joint_ANY_two_state_half_modulus_cell'),low_rewrite=low_rewrite,
        witness_scope=witness_scope,teacher_groups=teacher_groups)


def run(exponent,output,seconds=60):
    import gurobipy as gp
    if not 1<=seconds<=90:raise ValueError('strict finite ANY-cell time bound required')
    started=time.monotonic();deadline=started+seconds;case=any_sector_case(exponent)
    matrix=case['integerF'];bounds=(~case['valid']).astype(np.int64);groups=case['groups'];g=case['bits'].shape[1]
    best=None;solves=[];numeric_status=None;integer_seed=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('unbounded_continuous_separator_and_ANY_representatives',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.FeasibilityTol=1e-9
            model.Params.MIPFocus=1;model.Params.TimeLimit=max(.01,seconds*.7)
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            choice=model.addVars(len(groups),vtype=gp.GRB.BINARY);variables=q.tolist()
            model.addMConstr(case['F'],q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            for j,group in enumerate(groups):
                for c,row in enumerate(group):
                    model.addGenConstrIndicator(choice[j],c,gp.LinExpr(case['F'][row].tolist(),variables),gp.GRB.EQUAL,0.)
            if exponent==10:
                # A genuine unmodified AND teacher is an exact feasible control.
                q.Start=np.asarray(case['parent']['coefficients'],dtype=float)
                for j,row in enumerate(case['parent']['zero_rows']):
                    word=sum(int(v)<<i for i,v in enumerate(row))
                    choice[j].Start=groups[j].index(word)
            model.setObjective(0);model.optimize();numeric_status=int(model.Status)
            if model.SolCount:
                selected=np.asarray([group[int(round(choice[j].X))] for j,group in enumerate(groups)],dtype=np.int64)
                for trial in common_denominator_candidates(q.X,matrix[selected],maximum=4096,denominator_limit=64):
                    energy=matrix@np.asarray(trial,dtype=np.int64)
                    if np.all(energy>=bounds) and not np.any(energy[selected]):
                        integer_seed=tuple(map(int,trial));break
                if integer_seed is not None:
                    case.update(selected=selected,known_cell_q=integer_seed,force_seeded_master=True)
                    problem=dict(case['problem'],coefficients=integer_seed,zero_rows=case['bits'][selected].tolist())
                    case['problem']=problem;best=compile_leaf(problem)
                    best['verification']=verify_shared_leaf(best);best['metrics']=metrics(best)
                    best['symbolic_unit_audit']=verify_sector_witnesses(problem,best)
                    best['COPY_quality']=copied_quality(best);best['class_product_masks']=[]
                    best['construction']=case['family']
            solves.append(dict(stage='joint_unbounded_continuous_ANY_feasibility',numeric_status=numeric_status,
                numeric_incumbents=int(model.SolCount),integer_full_cube_certificate=integer_seed is not None,
                solver_seconds=float(model.Runtime)))
        if integer_seed is not None and time.monotonic()<deadline:
            leaf,polish,proof=solve_window(case,env,deadline,maximum_gauges=48)
            solves.extend(polish)
            if leaf is not None and tuple(leaf['COPY_quality'])<tuple(best['COPY_quality']):best=leaf
    result=dict(format='cryptoqubo.joint-ANY-high-sector.v1',modulus=1<<exponent,
        best_certificate=best,solves=solves,seconds=time.monotonic()-started,
        sections_represented_by_model=1<<len(groups),search_only_selectors=len(groups),
        actual_shared_variables=g+4,actual_disjoint_wrapper_variables=g+case['problem']['k']+10,
        exact_infeasibility_proved=False,public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        scope='All two-way parity-compatible representatives for fixed low teacher coordinates and two high output states. Numeric MILP infeasibility/time limits do not constitute an exact global impossibility proof; a positive must be an integer full-cube certificate.')
    atomic_json(output,result)
    print(dict(exponent=exponent,numeric_status=numeric_status,integer_verified=best is not None,
               COPY_quality=best['COPY_quality'] if best else None),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--exponent',type=int,choices=(10,11),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=60)
    a=p.parse_args();run(a.exponent,a.output,a.seconds)
