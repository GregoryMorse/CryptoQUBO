#!/usr/bin/env python3
"""Free radix-chart feasibility with sparse LP rows and exact global auditing.

No full 2**width by O(width**2) feature matrix is allocated. Necessary cube
rows are shared across chart attempts. Only exact integer Farkas conflicts
exclude a representative subset; a timeout merely skips a sample. SAT is a
complete integer separator, never just a sampled or real-valued LP point.
"""
from __future__ import annotations

import argparse
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import (
    atomic_json,features,side_residues,thresholds,separate,common_denominator_candidates,score)
from scripts.probe_balanced_prime_power_leaves import zero_field_equalities
from scripts.probe_cell_seeded_chart_benders import sparse_chart_conflict
from scripts.search_lifted_square_energy_descent import verified_leaf_candidate


def decoder_groups(payload,zero_field=False):
    """Enumerate only true representatives; audit complete residue interfaces."""
    p,target = int(payload['modulus']),int(payload.get('target',1))
    left,right = tuple(payload['left_basis']),tuple(payload['right_basis'])
    width = len(left)+len(right)
    if (payload.get('format') != 'cryptoqubo.free-radix-decoder.v1'
        or payload.get('mode','product') != 'product' or payload.get('auxiliary_bits',0)
        or payload.get('left_offset',0) or payload.get('right_offset',0)
        or not 2 <= p <= 512 or not 0 < target < p or width > 20
        or not left or not right or max(len(left),len(right)) > 12
        or any(int(w) != w or not int(w) % p for w in (*left,*right))):
        raise ValueError('unsafe or unsupported full-residue decoder specification')
    x,y = side_residues(left,p),side_residues(right,p)
    if set(map(int,x)) != set(range(p)) or set(map(int,y)) != set(range(p)):
        raise ValueError('both interfaces must cover every residue')
    xl = {v:np.flatnonzero(x == v) for v in range(p)}
    yl = {v:np.flatnonzero(y == v) for v in range(p)}
    groups = {}
    for a in range(p):
        for b in range(p):
            if a*b % p == target:
                groups[a,b] = (xl[a][:,None]+(yl[b][None,:] << len(left))).reshape(-1)
    if not groups or sum(map(len,groups.values())) > 100000:
        raise ValueError('true-representative domain exceeds the finite safety cap')
    if zero_field:
        if sum(left) % p or sum(right) % p:
            raise ValueError('zero-field complement reduction requires zero-sum residue interfaces')
        mask = (1 << width)-1
        for (a,b),words in groups.items():
            paired = groups.get(((-a) % p,(-b) % p))
            if paired is None or not np.array_equal(np.sort(words ^ mask),np.sort(paired)):
                raise ValueError('exact complement-paired semantic census failed')
        groups = {s:g for s,g in groups.items() if s <= ((-s[0]) % p,(-s[1]) % p)}
    return p,target,left,right,x,y,groups


def shared_necessary_rows(groups,width,zero_field,samples=1024):
    """True rows still need nonnegativity even when not selected as witnesses."""
    limit = 1 << (width-1) if zero_field else 1 << width
    words = set(map(int,np.linspace(0,limit-1,min(samples,limit))))
    words.update(int(w) if w < limit else ((1 << width)-1)^int(w)
                 for group in groups.values() for w in group)
    return words


def farkas_support_rows(proof,necessary_words,selected,width):
    """Portable row labels for independent reproduction of every exact cut."""
    rows = []
    for index,weight in proof['weights']:
        if index < len(necessary_words):
            row = dict(kind='cube_inequality',word=int(necessary_words[index]))
        elif index < len(necessary_words)+len(selected):
            row = dict(kind='selected_zero_equality',word=int(selected[index-len(necessary_words)]))
        else:
            field = index-len(necessary_words)-len(selected)
            if not 0 <= field < width:
                raise ValueError('Farkas support names an unmodeled field row')
            row = dict(kind='zero_Ising_field_equality',field=field)
        row.update(row_index=index,multiplier=weight)
        rows.append(row)
    return rows


def probe(payload,seconds=60,seed=0,zero_field=False,iterations=128,row_cap=24000,checkpoint=None,
          exact_circuit_rays=False):
    import gurobipy as gp
    from pysat.solvers import Solver
    from pysat.card import CardEnc,EncType
    from threading import Timer
    started = time.monotonic()
    deadline = started+seconds
    p,target,left,right,x,y,semantic_groups = decoder_groups(payload,zero_field)
    if not 0 < seconds <= 120 or not 1 <= iterations <= 256 or not 1024 <= row_cap <= 24000:
        raise ValueError('finite safe row/iteration/wall budgets required')
    width = len(left)+len(right)
    groups = list(semantic_groups.values())
    domain = sorted(int(w) for group in groups for w in group)
    ids = {w:i+1 for i,w in enumerate(domain)}
    rng = np.random.default_rng(seed)
    preferred = tuple(int(group[np.argmin([int(w).bit_count()+rng.uniform(0,.1) for w in group])])
                      for group in groups)
    active = shared_necessary_rows(semantic_groups,width,zero_field)
    fields = zero_field_equalities(width) if zero_field else None
    report = dict(format='cryptoqubo.compact-square-probe.v1',status='unknown',mode='product',
        modulus=p,target=target,auxiliary_bits=0,left_basis=left,right_basis=right,
        existing_variables=width,certificates=[],history=[],real_points=[],
        semantic_groups=sum(a*b % p == target for a in range(p) for b in range(p)),
        master_groups=len(groups),master_witnesses=len(domain),zero_field_restricted=zero_field,
        complete_feature_matrix_allocated=False,physical_QUBO_auxiliaries_added=0,
        feasibility_before_coefficient_polish=True,exhaustive=False,
        scope='finite true-chart sample with exact necessary-row cuts and a complete streaming cube oracle',
        uniform_recurrence_proved=False)
    with Solver(name='glucose4') as master,gp.Env(empty=True) as env:
        top = len(domain)
        for group in groups:
            choices = [ids[int(w)] for w in group]
            master.add_clause(choices)
            if len(choices) <= 8:
                for a,b in itertools.combinations(choices,2):
                    master.add_clause([-a,-b])
            else:
                cnf = CardEnc.atmost(choices,bound=1,top_id=top,encoding=EncType.seqcounter)
                top = cnf.nv
                master.append_formula(cnf.clauses)
        master.set_phases([ids[w] if w in preferred else -ids[w] for w in domain])
        env.setParam('OutputFlag',0)
        env.start()
        for iteration in range(iterations):
            if time.monotonic() >= deadline:
                report['stop_reason'] = 'finite_wall_limit'
                break
            if len(active) > row_cap:
                report['stop_reason'] = 'finite_row_cap_not_infeasibility'
                break
            if not iteration:
                selected = preferred
            else:
                timer = Timer(max(.01,deadline-time.monotonic()),master.interrupt)
                timer.daemon = True
                timer.start()
                try:
                    answer = master.solve_limited(expect_interrupt=True)
                finally:
                    timer.cancel()
                    timer.join(timeout=1)
                if answer is not True:
                    report['stop_reason'] = ('restricted_master_exhausted' if answer is False else 'SAT_master_timeout')
                    break
                positive = {v for v in master.get_model() if v > 0}
                selected = tuple(int(next(w for w in group if ids[int(w)] in positive)) for group in groups)
            _,zeros = features(selected,width)
            step = dict(iteration=iteration,selected_words=selected,active_rows=len(active),
                        changed_groups_from_initial=sum(a != b for a,b in zip(selected,preferred)),
                        separation_iterations=0)
            full_values = None
            with gp.Model('streaming_free_chart_feasibility',env=env) as model:
                model.Params.OutputFlag = 0
                model.Params.Threads = 1
                model.Params.SoftMemLimit = 3
                model.Params.Method = 1
                model.Params.FeasibilityTol = 1e-9
                model.Params.InfUnbdInfo = 1
                model.Params.DualReductions = 0
                q = model.addMVar(width*(width+1)//2+1,lb=-gp.GRB.INFINITY)
                ordered = sorted(active)
                _,base = features(ordered,width)
                base_rhs = thresholds(ordered,x,y,len(left),p,target)
                row_constraints = [model.addMConstr(base.astype(float),q,gp.GRB.GREATER_EQUAL,base_rhs)]
                zero_eq = model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                field_eq = None if fields is None else model.addMConstr(fields.astype(float),q,gp.GRB.EQUAL,np.zeros(width))
                model.setObjective(0)
                for separation in range(16):
                    if time.monotonic() >= deadline:
                        break
                    model.Params.TimeLimit = min(4,max(.01,deadline-time.monotonic()))
                    model.optimize()
                    step['feasibility_status'] = int(model.Status)
                    if model.Status == gp.GRB.INFEASIBLE:
                        _,base = features(ordered,width)
                        base_rhs = thresholds(ordered,x,y,len(left),p,target)
                        constrained = np.vstack((base,zeros,*(() if fields is None else (fields,))))
                        rhs = np.concatenate((base_rhs,np.zeros(len(selected)+(0 if fields is None else width))))
                        dual = np.concatenate((*[r.FarkasDual for r in row_constraints],zero_eq.FarkasDual,
                                               *(() if field_eq is None else (field_eq.FarkasDual,))))
                        conflict,proof = sparse_chart_conflict(constrained,rhs,len(ordered),dual,selected,
                                                               0 if fields is None else width,
                                                               exact_circuit=exact_circuit_rays)
                        step.update(exact_farkas=proof,conflict_words=conflict)
                        if proof is not None:
                            proof['support_rows'] = farkas_support_rows(proof,ordered,selected,width)
                        if conflict is None:
                            step['cut_scope'] = 'numeric_infeasibility_unresolved_chart_skipped'
                            if 'unresolved_farkas_sample' not in report:
                                support = np.flatnonzero(np.abs(dual) > 1e-12*np.max(np.abs(dual),initial=1))
                                report['unresolved_farkas_sample'] = dict(necessary_words=ordered.copy(),
                                    selected_words=selected,zero_field_restricted=zero_field,
                                    dual_pairs=[[int(i),float(dual[i])] for i in support],
                                    floating_annihilation_error=float(np.max(np.abs(dual @ constrained))),
                                    floating_RHS_sum=float(dual @ rhs))
                        elif not conflict:
                            step['cut_scope'] = 'fixed_necessary_rows_and_fields_exactly_infeasible'
                            report['stop_reason'] = 'restricted_family_exactly_infeasible'
                        else:
                            master.add_clause([-ids[w] for w in conflict])
                            step['cut_scope'] = 'integer_verified_Farkas_subset_of_selected_representatives'
                        break
                    if not model.SolCount:
                        step['cut_scope'] = 'LP_timeout_chart_skipped_not_infeasibility'
                        break
                    values = q.X.copy()
                    if not np.all(np.isfinite(values)) or np.max(np.abs(values)) > 10**6:
                        step['cut_scope'] = 'unsafe_real_coefficient_point_skipped'
                        break
                    bad,audit = separate(values,x,y,p,target,batch=512,chunk=4096,deadline=deadline)
                    step['separation_iterations'] += 1
                    if bad is None:
                        step['cut_scope'] = 'whole_cube_oracle_timeout_not_infeasibility'
                        break
                    if not bad:
                        if np.max(np.abs(zeros @ values)) > 1e-7:
                            step['cut_scope'] = 'selected_zero_numeric_failure'
                            break
                        full_values = values
                        step['full_cube_real_feasible'] = True
                        break
                    fresh = sorted(set(bad)-active)
                    if zero_field:
                        fresh = sorted({min(w,((1 << width)-1)^w) for w in fresh}-active)
                    if not fresh or len(active)+len(fresh) > row_cap:
                        step['cut_scope'] = 'necessary_row_safety_limit_not_infeasibility'
                        break
                    _,new = features(fresh,width)
                    row_constraints.append(model.addMConstr(new.astype(float),q,gp.GRB.GREATER_EQUAL,
                        thresholds(fresh,x,y,len(left),p,target)))
                    ordered.extend(fresh)
                    active.update(fresh)
                if full_values is not None:
                    # A free feasibility point exists before any norm objective.
                    norm = model.addVar(lb=0)
                    model.addConstr(q <= norm)
                    model.addConstr(q >= -norm)
                    model.setObjective(norm,gp.GRB.MINIMIZE)
                    polish_deadline = min(deadline,time.monotonic()+8)
                    while time.monotonic() < polish_deadline:
                        model.Params.TimeLimit = min(2,max(.01,polish_deadline-time.monotonic()))
                        model.optimize()
                        if not model.SolCount:
                            break
                        polished = q.X.copy()
                        if not np.all(np.isfinite(polished)) or np.max(np.abs(polished)) > 10**6:
                            break
                        bad,_audit = separate(polished,x,y,p,target,batch=512,chunk=4096,deadline=polish_deadline)
                        if bad is None:
                            break
                        if not bad and np.max(np.abs(zeros @ polished)) <= 1e-7:
                            full_values = polished
                            break
                        fresh = sorted(set(bad)-active)
                        if zero_field:
                            fresh = sorted({min(w,((1 << width)-1)^w) for w in fresh}-active)
                        if not fresh or len(active)+len(fresh) > row_cap:
                            break
                        _,new = features(fresh,width)
                        model.addMConstr(new.astype(float),q,gp.GRB.GREATER_EQUAL,
                            thresholds(fresh,x,y,len(left),p,target))
                        active.update(fresh)
                    step['continuous_norm'] = float(np.max(np.abs(full_values)))
                    report['real_points'].append(dict(iteration=iteration,selected_words=selected,
                        continuous_coefficients=full_values.tolist(),whole_cube_inequalities_verified=True))
                    report['real_points'] = report['real_points'][-3:]
                    equalities = zeros if fields is None else np.vstack((zeros,fields))
                    for integers in common_denominator_candidates(full_values,equalities,maximum=10000,denominator_limit=256):
                        if time.monotonic() >= deadline:
                            break
                        candidate = verified_leaf_candidate(p,left,right,integers,0,
                            'streamed free-chart LP with exact necessary-row Benders cuts and exhaustive integer audit','product',target)
                        if candidate is not None:
                            report['certificates'].append(candidate)
                            step['integer_score'] = score(integers)
                            break
            # Skip a sample, not a mathematical infeasibility claim. Exact
            # conflicts above retain their stronger subset cuts as well.
            master.add_clause([-ids[w] for w in selected])
            step.update(elapsed_seconds=time.monotonic()-started,final_active_rows=len(active))
            report['history'].append(step)
            if checkpoint is not None:
                checkpoint(report)
            if report['certificates'] or report.get('stop_reason') == 'restricted_family_exactly_infeasible':
                break
    report.update(status='sat' if report['certificates'] else 'unknown',seconds=time.monotonic()-started,
                  final_active_rows=len(active))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--decoder',type=Path,required=True)
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--zero-field',action='store_true')
    parser.add_argument('--iterations',type=int,default=128)
    parser.add_argument('--exact-circuit-rays',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    result = probe(json.loads(args.decoder.read_text()),args.max_seconds,args.seed,args.zero_field,args.iterations,
                   checkpoint=lambda report:atomic_json(args.output,report),exact_circuit_rays=args.exact_circuit_rays)
    result['source'] = str(args.decoder)
    atomic_json(args.output,result)


if __name__ == '__main__':
    main()
