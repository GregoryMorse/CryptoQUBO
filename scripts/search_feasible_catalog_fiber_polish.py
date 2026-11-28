"""Complete-fibre coefficient polish of the already feasible2048 catalog.

The seed independently proves unbounded feasibility before a coefficient
envelope is introduced. Then all16 arithmetic representatives per input may
change, not only the old teacher zeros. Exact Farkas clauses prune only the
bounded REAL cone. Integer cube, unit and COPY audits gate a positive. Offline
SAT selectors are not QUBO auxiliaries. Finite fixed-decoder scope only.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streamed_shared_trace import folded_problem,core_rows
from scripts.search_trace_relation_window import copied_norm_map
from scripts.search_dyadic_sat_lp_any import selection_cnf,recover_farkas_conflict,verify_farkas_conflict,verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.compile_sector_trace_mobius_leaf import compile_leaf,verify_sector_witnesses
from scripts.search_free_orbit_fiber_rechart import copied_quality
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


def geometry(source_problem=None):
    if source_problem is None:problem,selected,source=folded_problem(2048)
    else:
        problem=dict(source_problem);source=None
        selected=tuple(sum(int(v)<<i for i,v in enumerate(row)) for row in problem['zero_rows'])
    g=len(problem['masks']);k=problem['k']
    if g!=15 or k!=6:raise ValueError('explicit finite15-coordinate catalog geometry required')
    if problem['modulus']!=2048 or not problem.get('folded_high_unit') or any(problem['right_weights'][k:]):
        raise ValueError('finite folded2048 right-controller geometry required')
    # Word order is not input order: higher state bits scramble its sort.
    selected=tuple(sorted(selected,key=lambda word:int(word)&((1<<k)-1)))
    bits,F,bounds=core_rows(problem,np.arange(1<<g,dtype=np.uint64))
    matrix=F.astype(np.int64);bounds=bounds.astype(np.int64)
    buckets=[[] for _ in range(1<<k)]
    for word in np.flatnonzero(bounds==0):buckets[int(word)&((1<<k)-1)].append(int(word))
    groups=tuple(tuple(bucket) for bucket in buckets)
    if any(len(group)!=16 or chosen not in group for group,chosen in zip(groups,selected)):
        raise AssertionError('complete catalog arithmetic fibres lost a unit/control')
    seed=np.asarray(problem['coefficients'],dtype=np.int64)
    if np.any(matrix@seed<bounds) or np.any(matrix[list(selected)]@seed):
        raise AssertionError('unbounded feasibility seed is not exact')
    low=(problem['right_offset']+bits[list(selected)].astype(np.int64)@np.asarray(problem['right_weights']))%256
    if set(map(int,low))!={u for u in range(256) if u%4==problem['right_offset']%4}:
        raise AssertionError('controller does not cover the complete low unit coset')
    T,shift=copied_norm_map(g,k,0)
    if max(map(abs,map(int,T@seed+shift)))>3:
        raise AssertionError('known COPY coefficient envelope3 changed')
    return dict(problem=problem,selected=selected,source=source,bits=bits,matrix=matrix,
        bounds=bounds,groups=groups,T=T,shift=shift,seed=seed)


def cone(case,cap=2):
    if cap!=2:raise ValueError('bounded next-frontier cap2 only')
    return (np.vstack((case['matrix'],case['T'],-case['T'])).astype(np.int64),
        np.concatenate((case['bounds'],-cap-case['shift'],-cap+case['shift'])).astype(np.int64))


def verify_report(record):
    case=geometry(record['seed_core_problem']);matrix,bounds=cone(case);semantic=case['matrix']
    variables,base=selection_cnf(case['groups'])
    if geometry_digest(case)!=record['fixed_geometry_sha256']:raise ValueError('geometry hash changed')
    for conflict in record['exact_conflicts']:
        verify_farkas_conflict(matrix,bounds,semantic,conflict)
        if any(row not in variables for row in conflict['zero_rows']):raise ValueError('non-fibre zero equality')
        if conflict['learned_clause']!=[-variables[row] for row in conflict['zero_rows']]:
            raise ValueError('incorrect bounded-cone pruning clause')
    negative=False
    for stage in record['stages']:
        if stage['stage']=='bounded_real_fixed_geometry_RUP':
            verify_rup_proof(base+[r['learned_clause'] for r in record['exact_conflicts']],stage['proof_lines'])
            negative=True
    if record.get('best_certificate'):
        leaf=record['best_certificate'];verify_shared_leaf(leaf)
        if copied_quality(leaf)[1]>2:raise ValueError('unbounded positive mislabeled Q2')
        seed_leaf=compile_leaf(case['problem'])
        for field in ('left_weights','right_weights','left_offset','right_offset'):
            actual,expected=leaf[field],seed_leaf[field]
            if field.endswith('weights'):actual,expected=tuple(actual),tuple(expected)
            if actual!=expected:
                raise ValueError('positive certificate changed its declared decoders')
    return dict(exact_conflicts_replayed=len(record['exact_conflicts']),
        positive_verified=bool(record.get('best_certificate')),bounded_fixed_geometry_negative_verified=negative)


def geometry_digest(case):
    problem=case['problem']
    return hashlib.sha256(json.dumps(dict(trace=problem['trace_weights'],right=problem['right_weights'],
        offsets=(problem['trace_offset'],problem['right_offset']),groups=case['groups']),sort_keys=True).encode()).hexdigest()


def run(output,seconds=90,resume=None):
    import gurobipy as gp
    from pysat.solvers import Solver
    if not 1<=seconds<=120:raise ValueError('strict finite campaign budget required')
    start=time.monotonic();deadline=start+seconds
    previous=json.loads(resume.read_text()) if resume is not None else None
    if previous is not None:verify_report(previous)
    case=geometry(previous['seed_core_problem'] if previous else None)
    semantic=case['matrix'];matrix,bounds=cone(case);groups=case['groups'];problem=case['problem']
    variables,base=selection_cnf(groups);learned=list(previous['exact_conflicts']) if previous else []
    best=None;iterations=0;reason='deadline';stages=[]
    selected=np.asarray(case['selected'],dtype=np.int64)
    source_digest=geometry_digest(case)
    def report():
        return dict(format='cryptoqubo.feasible-catalog-complete-fibre-Q2.v1',modulus=2048,
            status=('verified_Q2_leaf' if best else 'exact_bounded_real_fixed_geometry_UNSAT'
                if reason=='exact_bounded_real_fixed_geometry_UNSAT' else 'unresolved'),stop_reason=reason,
            fixed_geometry_sha256=source_digest,seed_unbounded_integer_feasibility_verified=True,
            resumed_source_sha256=hashlib.sha256(resume.read_bytes()).hexdigest() if resume else None,
            seed_core_problem=problem,
            actual_shared_variables=19,actual_disjoint_COPY_variables=31,auxiliary_bits=0,
            unit_input_groups=64,representatives_per_group=16,coefficient_cap_after_feasibility=2,
            LP_calls=iterations,exact_conflicts=learned,stages=stages,best_certificate=best,
            last_selected_rows=list(map(int,selected)),
            seconds=time.monotonic()-start,public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False,exact_global_infeasibility_proved=False,
            scope='All arithmetic representatives at one known feasible finite catalog radix. No teacher low states pinned. Exact clauses are for the bounded real COPY cone, not unbounded or all-radix infeasibility.')
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('feasible_catalog_complete_fibre_polish',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.FeasibilityTol=1e-9
            model.Params.Method=1;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            q=model.addMVar(semantic.shape[1],lb=-gp.GRB.INFINITY)
            gap=model.addMConstr(semantic.astype(float),q,gp.GRB.GREATER_EQUAL,case['bounds'].astype(float))
            selected=np.asarray(case['selected'],dtype=np.int64)
            eq=model.addMConstr(semantic[selected].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
            model.setObjective(0);model.Params.TimeLimit=min(3.,max(.01,deadline-time.monotonic()));model.optimize()
            if model.Status==gp.GRB.INFEASIBLE:raise AssertionError('LP rejected exact unbounded feasible seed')
            stages.append(dict(stage='unbounded_LP_first',status=int(model.Status),exact_seed_verified=True))
            # Feasibility is now independently settled; only here introduce2.
            norm=model.addMConstr(matrix[len(semantic):].astype(float),q,gp.GRB.GREATER_EQUAL,bounds[len(semantic):].astype(float))
            model.update();gap_vars=gap.tolist()+norm.tolist();eq_vars=eq.tolist();q_vars=q.tolist()
            with Solver(name='g4',bootstrap_with=base+[r['learned_clause'] for r in learned],with_proof=True) as master:
                preferred=previous.get('last_selected_rows',case['selected']) if previous else case['selected']
                if any(row not in variables for row in preferred):raise ValueError('resumed phase is not a valid fibre')
                master.set_phases([var if row in preferred else -var for row,var in variables.items()])
                while time.monotonic()<deadline and iterations<1000:
                    master.conf_budget(10000);state=master.solve_limited()
                    if state is None:continue
                    if state is False:
                        proof=master.get_proof() or []
                        replay=verify_rup_proof(base+[r['learned_clause'] for r in learned],proof)
                        stages.append(dict(stage='bounded_real_fixed_geometry_RUP',proof_lines=proof,replay=replay))
                        reason='exact_bounded_real_fixed_geometry_UNSAT';break
                    positive={v for v in master.get_model() if v>0}
                    chosen=np.asarray([next(row for row in group if variables[row] in positive) for group in groups],dtype=np.int64)
                    for i in np.flatnonzero(chosen!=selected):
                        for j in np.flatnonzero(semantic[selected[i]]!=semantic[chosen[i]]):
                            model.chgCoeff(eq_vars[i],q_vars[j],float(semantic[chosen[i],j]))
                    selected=chosen
                    while time.monotonic()<deadline:
                        model.Params.TimeLimit=min(1.,max(.01,deadline-time.monotonic()));model.optimize()
                        if model.Status!=gp.GRB.TIME_LIMIT or model.SolCount:break
                    iterations+=1
                    if model.Status==gp.GRB.INFEASIBLE:
                        conflict=recover_farkas_conflict(matrix,bounds,semantic,selected,
                            np.asarray(model.getAttr('FarkasDual',gap_vars)),eq.FarkasDual,
                            kernel_support_limit=128,kernel_feature_limit=128)
                        if conflict is None:reason='numeric_infeasibility_without_exact_ray';break
                        conflict['learned_clause']=[-variables[row] for row in conflict['zero_rows']]
                        master.add_clause(conflict['learned_clause']);learned.append(conflict)
                    elif model.SolCount:
                        trials=list(common_denominator_candidates(q.X,semantic[selected],maximum=256,denominator_limit=32))
                        if not any(np.all(matrix@np.asarray(v)>=bounds) for v in trials) and time.monotonic()<deadline:
                            q.VType=gp.GRB.INTEGER;q.Start=np.rint(q.X);model.Params.Method=-1
                            model.Params.TimeLimit=min(5.,max(.01,deadline-time.monotonic()));model.optimize()
                            if model.SolCount and np.max(np.abs(q.X-np.rint(q.X)))<1e-6:
                                trials.append(tuple(map(int,np.rint(q.X))))
                        for trial in trials:
                            values=np.asarray(trial,dtype=np.int64)
                            if np.any(matrix@values<bounds) or np.any(semantic[selected]@values):continue
                            child=dict(problem,coefficients=tuple(map(int,trial)),zero_rows=case['bits'][selected].tolist())
                            leaf=compile_leaf(child);leaf['verification']=verify_shared_leaf(leaf)
                            leaf['metrics']=metrics(leaf);leaf['COPY_quality']=copied_quality(leaf)
                            leaf['symbolic_unit_audit']=verify_sector_witnesses(child,leaf)
                            if leaf['COPY_quality'][1]>2:raise AssertionError('COPY norm map disagrees with full compiled coefficients')
                            leaf['class_product_masks']=[];leaf['construction']='complete_arithmetic_fibre_polish_of_verified_catalog_seed'
                            leaf['class_state_truth_words']=[sum(int(row[i])<<j for j,row in enumerate(child['zero_rows']))
                                for i in range(len(child['masks']))]
                            best=leaf;break
                        reason='verified_Q2_leaf' if best else 'real_feasible_no_integer_certificate';break
                    else:reason='deadline_or_unresolved_LP';break
                    if iterations%25==0:
                        atomic_json(output,report());print(dict(LPs=iterations,exact_conflicts=len(learned)),flush=True)
    result=report();result['independent_replay']=verify_report(result);atomic_json(output,result)
    print({k:result[k] for k in ('status','stop_reason','LP_calls','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--resume',type=Path)
    a=p.parse_args();run(a.output,a.seconds,a.resume)
