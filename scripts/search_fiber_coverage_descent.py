"""Feasibility-first ANY-fiber descent inside the global quadratic cone.

Instead of declaring a guessed teacher to have zero energy, constrain EVERY
Boolean assignment to E>=0 (valid) or E>=1 (invalid). Alternate linear
minimization of the energies of one representative per fiber with choosing
each fiber's minimum-energy representative. Exact alternating steps cannot
increase sum_g min_{w in g} E(w). This is a nonconvex heuristic, NOT a complete
decision procedure: a stall or timeout never proves infeasibility.

The full constraint matrix lives only in the bounded LP backend. Python
constructs sparse chunks, not a dense 2^n-by-O(n^2) feature matrix. Numerical
points are durable proposals; only independent INTEGER cube and coverage
audits can produce a positive. No coefficient cap precedes feasibility.
"""
from __future__ import annotations

import argparse
from pathlib import Path
import json
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.search_routed_copy_inverse_leaf import rows,HalfCubeOracle


def validate_groups(case,groups):
    n=case['width'];groups=tuple(tuple(g) for g in groups)
    if not 1<=n<=17 or not groups or len(groups)>1024 or any(not g for g in groups):
        raise ValueError('finite nonempty fibers and at most17 core coordinates required')
    pool=tuple(w for g in groups for w in g)
    if (len(pool)>4096 or len(set(pool))!=len(pool) or
            any(type(w) is not int or not 0<=w<1 << n for w in pool)):
        raise ValueError('distinct bounded arithmetic representatives required')
    if np.any(rows(case,pool)[2]):raise ValueError('invalid word in arithmetic fiber')
    return groups,pool


def fiber_minima(groups,pool,energies,*,rng=None,tolerance=1e-8):
    """One word per group; random tie choices do not alter exact minima."""
    if len(pool)!=len(energies) or not np.all(np.isfinite(energies)):
        raise ValueError('finite pool energies required')
    index={w:i for i,w in enumerate(pool)};selected=[];minima=[]
    for group in groups:
        values=np.asarray([energies[index[w]] for w in group]);low=float(values.min())
        matches=np.flatnonzero(values<=low+tolerance)
        position=int(matches[0] if rng is None else rng.choice(matches))
        selected.append(group[position]);minima.append(low)
    return tuple(selected),tuple(minima)


def audit_integer_core(case,groups,q,*,deadline=None):
    """Audit all native words, then require an exact zero in every fiber."""
    groups,pool=validate_groups(case,groups)
    if any(type(v) is not int for v in q):raise ValueError('literal integer coefficients required')
    bad,audit=HalfCubeOracle(case).scan(q,exact=True,deadline=deadline)
    if bad is None:return None
    if bad:return None
    zero=set(audit['all_zero_words']);witnesses=[]
    for group in groups:
        choices=zero.intersection(group)
        if not choices:return None
        witnesses.append(min(choices))
    return dict(coefficients=tuple(q),selected_words=tuple(witnesses),
                exact_core_cube_audit=audit,all_fibers_covered=True,
                number_of_fibers=len(groups),shared_or_disjoint_leaf_not_yet_restored=True)


def search(case,groups,*,seconds=60,restarts=4,max_iterations=30,seed=451,checkpoint=None,
           anchor_first_fiber=True):
    """Return independently audited core positives or an explicitly unresolved run."""
    if not 1<=seconds<=180 or not 1<=restarts<=16 or not 1<=max_iterations<=100:
        raise ValueError('finite descent budget required')
    groups,pool=validate_groups(case,groups);n=case['width'];rng=np.random.default_rng(seed)
    _,poolF,_=rows(case,pool);started=time.monotonic();deadline=started+seconds
    record=dict(format='cryptoqubo.any-fiber-global-cone-descent.v1',width=n,
                arithmetic_fibers=len(groups),pool_words=len(pool),global_rows=0,
                sparse_chunk_rows=2048,coefficient_cap_used=False,iterations=[],
                best_coverage_energy=None,best_numeric_point=None,verified_integer_core=None,
                status='unresolved',stop_reason='iteration_budget',global_UNSAT_claimed=False,
                anchor_policy=('enumerate_representatives_of_first_fiber' if anchor_first_fiber else 'none'),
                proposed_anchor_words=groups[0] if anchor_first_fiber else (),
                scope='Heuristic alternating descent with complete Boolean-cube inequalities; '
                      'positive requires exact integer cube audit and every declared fiber covered.')
    def save():
        record['seconds']=time.monotonic()-started
        if checkpoint:checkpoint(record)
    import gurobipy as gp
    from scipy.sparse import csr_matrix
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('ANY_fiber_global_cone_coverage_descent',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.8
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            q=model.addMVar(n*(n+1)//2+1,lb=-gp.GRB.INFINITY)
            # Always initially feasible: E=1 on the entire cube. No zero
            # teacher, bounded coefficient envelope, or Sidon proxy is used.
            for start in range(0,1 << n,2048):
                if time.monotonic()>=deadline:
                    record['stop_reason']='deadline_building_global_rows';save();return record
                words=np.arange(start,min(start+2048,1 << n),dtype=np.uint64)
                _,matrix,bounds=rows(case,words)
                model.addMConstr(csr_matrix(matrix,dtype=float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                record['global_rows']+=len(words)
            model.update();record['global_rows_complete']=record['global_rows']==1 << n
            anchored=None
            anchors=groups[0] if anchor_first_fiber else (None,)
            attempts=[(anchor,restart) for restart in range(restarts) for anchor in anchors]
            for anchor,restart in attempts:
                if anchored is not None:model.remove(anchored);anchored=None
                if anchor is not None:
                    _,anchorF,_=rows(case,(anchor,))
                    anchored=model.addMConstr(anchorF.astype(float),q,gp.GRB.EQUAL,np.zeros(1))
                    # A single declared-valid zero is always feasible (use
                    # its Hamming-distance polynomial). It excludes E=1,
                    # while ALL representatives of this anchor fiber are
                    # explored as separate attempts. Other fibers remain ANY.
                    weights=np.ones(n) if restart==0 else rng.uniform(.25,1.75,n)
                    distance=np.asarray([sum(weights[i]*((w^anchor) >> i & 1) for i in range(n)) for w in pool])
                    chosen,_=fiber_minima(groups,pool,distance,rng=rng)
                else:chosen=tuple(group[int(rng.integers(len(group)))] for group in groups)
                seen=set();previous=None
                for iteration in range(max_iterations):
                    if deadline-time.monotonic()<.05:
                        record['stop_reason']='deadline';save();return record
                    _,Z,_=rows(case,chosen);objective=Z.sum(axis=0,dtype=np.int64)
                    model.setObjective(objective @ q,gp.GRB.MINIMIZE)
                    model.Params.TimeLimit=min(12.,deadline-time.monotonic());model.optimize()
                    step=dict(restart=restart,anchor_word=anchor,iteration=iteration,solver_status=int(model.Status),
                              solver_seconds=float(model.Runtime),optimal=model.Status==gp.GRB.OPTIMAL)
                    record['iterations'].append(step)
                    if not model.SolCount:
                        step['no_numeric_incumbent']=True;save();break
                    point=q.X.copy();energies=poolF.astype(float) @ point
                    selected,minima=fiber_minima(groups,pool,energies,rng=rng)
                    coverage=float(sum(minima));step.update(coverage_energy=coverage,
                        linear_objective=float(objective @ point),minimum_fiber_energy=min(minima),
                        maximum_fiber_energy=max(minima),chosen_words=selected)
                    if previous is not None:
                        step['monotonic_within_numeric_tolerance']=coverage<=previous+1e-6*max(1,abs(previous))
                    if record['best_coverage_energy'] is None or coverage<record['best_coverage_energy']:
                        record.update(best_coverage_energy=coverage,best_numeric_point=tuple(map(float,point)),
                                      best_selected_words=selected)
                    save()
                    if max(map(abs,minima))<=1e-7:
                        # Numerical zero is only a proposal. Recover rational
                        # integer candidates, scan EVERY word, and check ALL
                        # fiber witnesses before returning a core positive.
                        _,zeroF,_=rows(case,selected)
                        for candidate in common_denominator_candidates(point,zeroF,maximum=1000000,denominator_limit=128):
                            if time.monotonic()>=deadline:break
                            verified=audit_integer_core(case,groups,tuple(candidate),deadline=deadline)
                            if verified:
                                record.update(status='verified_integer_core',stop_reason='exact_core_positive',
                                              verified_integer_core=verified);save();return record
                        step['numeric_zero_without_integer_certificate']=True
                    if selected in seen:
                        step['selection_cycle_or_stall']=True;save();break
                    if previous is not None and coverage>=previous-1e-8:
                        step['coverage_plateau']=True;save();break
                    seen.add(chosen);chosen=selected;previous=coverage
    save();return record


def run(source_report,output,digits,*,phase=0,seconds=150,seed=451,anchor_first_fiber=True):
    from scripts.eighth_state_geometry import eighth_code_fibers
    from scripts.search_counted_half_state_merges import contracted_case,complete_arithmetic_fibers,restore_shared
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics
    saved=json.loads(source_report.read_text());base=contracted_case(source=saved['source'])
    case,_=eighth_code_fibers(base,tuple(digits),affine_phase=phase);groups=complete_arithmetic_fibers(case)
    case=dict(case,representative_rule='ANY_complete_arithmetic_fiber')
    def checkpoint(record):
        atomic_json(output,dict(record,source=saved['source'],digits=tuple(digits),phase=phase,
                               target_disjoint_variables=(8+sum(bool(w) for w in case['left_weights'])+
                                                          sum(bool(w) for w in case['right_weights'])),
                               public_catalog_mutated=False,uniform_linear_compiler_proved=False))
    result=search(case,groups,seconds=seconds,seed=seed,checkpoint=checkpoint,
                  anchor_first_fiber=anchor_first_fiber)
    if result['verified_integer_core']:
        leaf=restore_shared(case,result['verified_integer_core']['coefficients'])
        # High-orbit restoration is independently audited, with a separate
        # bounded time allowance and never omitted from any public count.
        try:
            leaf['verification']=verify_shared_leaf(leaf,deadline=time.monotonic()+15)
            leaf['metrics']=metrics(leaf);result['verified_shared_leaf']=leaf
        except TimeoutError:result['restored_verification_unfinished']=True
    checkpoint(result)
    print(dict(status=result['status'],best=result['best_coverage_energy'],
               iterations=len(result['iterations']),seconds=result['seconds'],
               verified_shared_leaf=bool(result.get('verified_shared_leaf'))),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--digits',type=int,nargs='+',required=True)
    p.add_argument('--phase',type=int,default=0);p.add_argument('--seconds',type=float,default=150)
    p.add_argument('--seed',type=int,default=451)
    p.add_argument('--unanchored',action='store_true',help='reproduce the earlier constant-energy plateau experiment')
    a=p.parse_args()
    run(a.source_report,a.output,a.digits,phase=a.phase,seconds=a.seconds,seed=a.seed,
        anchor_first_fiber=not a.unanchored)
