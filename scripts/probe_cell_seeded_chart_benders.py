#!/usr/bin/env python3
"""Near-cell-cover witness seeds -> free quadratic LP -> exact chart cuts.

The SAT master chooses one TRUE raw representative per semantic group. The
LP uses every Boolean-cube inequality, without a coefficient box. A rejected
chart yields a smaller nogood only if an integer Farkas ray is verified.
Feasibility comes before max-norm polishing. Only complete integer-audited
formulas are catalog certificates; neither finite search nor timeout is UNSAT.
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
from scripts.synthesize_grouped_relation_cells import coefficients_for_cell,catalog_source
from scripts.probe_affine_product_state_lift import source_point,zero_interface_gauge
from scripts.search_lifted_square_energy_descent import state_table,verified_leaf_candidate
from scripts.probe_product_joint_feasibility import complement_cube_rows,negation_representative_groups
from scripts.probe_balanced_prime_power_leaves import zero_field_equalities
from scripts.probe_conditioned_parent_quadratic_lift import recover_integer_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates,score,side_residues


def free_decoder_point(payload):
    """A decoder specification is NOT a separator certificate or feasible chart."""
    if payload.get('format') != 'cryptoqubo.free-radix-decoder.v1':
        raise ValueError('explicit unverified decoder format required')
    p,target = int(payload['modulus']),int(payload.get('target',1))
    left,right = tuple(payload['left_basis']),tuple(payload['right_basis'])
    width = len(left)+len(right)
    if (not 2 <= p <= 128 or not 1 <= target < p or not left or not right or width > 16
        or any(int(w) != w or int(w) % p == 0 for w in (*left,*right))
        or payload.get('auxiliary_bits',0) or payload.get('mode','product') != 'product'):
        raise ValueError('unsafe or nonfunctional decoder specification')
    lo,ro = int(payload.get('left_offset',0)),int(payload.get('right_offset',0))
    for basis,offset in ((left,lo),(right,ro)):
        if set(map(int,(side_residues(basis,p)+offset) % p)) != set(range(p)):
            raise ValueError('both decoder interfaces must cover every residue')
    return p,target,left,right,lo,ro,(0,)*(width*(width+1)//2+1)


def install_lp_primal_start(model,q,values,norm=None):
    """Complete primal LP start, installed only after all model modifications."""
    model.update()
    model.Params.Method = 0
    model.Params.LPWarmStart = 2
    q.PStart = np.asarray(values,dtype=float)
    if norm is not None:
        norm.PStart = float(np.max(np.abs(values),initial=0))


def preferred_chart(groups,energy,seed):
    rng = np.random.default_rng(seed)
    result = []
    for group in groups:
        candidates = np.asarray(group)[energy[group] == energy[group].min()]
        result.append(int(candidates[int(rng.integers(len(candidates)))]))
    return tuple(result)


def sparse_chart_conflict(matrix,rhs,inequality_count,dual,selected,extra_equalities=0,*,exact_circuit=False):
    """Ignore floating ray noise only provisionally; exact recovery decides."""
    dual = np.asarray(dual,dtype=float)
    support = np.flatnonzero(np.abs(dual) > 1e-9*np.max(np.abs(dual),initial=1))
    n_ineq = int(np.count_nonzero(support < inequality_count))
    proof = recover_integer_farkas(matrix[support],rhs[support],n_ineq,dual[support])
    if proof is None and exact_circuit:
        from scripts.probe_conditioned_parent_quadratic_lift import reconstruct_circuit_farkas
        proof = reconstruct_circuit_farkas(matrix[support],rhs[support],n_ineq,dual[support])
    if proof is None:
        return None,None
    global_weights = [[int(support[i]),weight] for i,weight in proof['weights']]
    zero_rows = [i-inequality_count for i,w in global_weights
                 if w and inequality_count <= i < inequality_count+len(selected)]
    # Optional field equalities are fixed model constraints, never master
    # choices. A ray involving them still makes this selected subset impossible.
    if any(i >= inequality_count+len(selected)+extra_equalities for i,_w in global_weights):
        raise AssertionError('Farkas support refers to an unmodeled row')
    proof['weights'] = global_weights
    return tuple(selected[i] for i in zero_rows),proof


def probe(cover,source,seconds=60,seed=0,zero_field=False,iterations=64,source_chart_seed=False,
          primal_start=False):
    import gurobipy as gp
    from pysat.solvers import Solver
    from threading import Timer
    started = time.monotonic()
    deadline = started+seconds
    free_decoder = source.get('format') == 'cryptoqubo.free-radix-decoder.v1'
    p,target,left,right,lo,ro,_q = free_decoder_point(source) if free_decoder else source_point(source)
    width = len(left)+len(right)
    terms = cover.get('best_terms') or next((c.get('cell_terms') for c in cover.get('certificates',())
                                           if c.get('status') == 'sat' and c.get('cell_terms')),None)
    if (width > 16 or p > 128 or not 0 < seconds <= 120
        or (not terms and not source_chart_seed and not free_decoder)
        or (free_decoder and source_chart_seed)):
        raise ValueError('cell seed requires nonempty terms, <=16 existing coordinates, modulus<=128 and <=120 seconds')
    if cover['modulus'] != p or cover['variables'] != width:
        raise ValueError('near-cover decoder does not match its source')
    bits,matrix,margins,groups = state_table(p,left,right,0,'product',target,
                                           left_offset=lo,right_offset=ro)
    near_q = (np.sum([coefficients_for_cell(width,t['kind'],t['indices'],t['flips'])
                     for t in terms],axis=0) if terms else np.asarray(_q))
    energy = matrix @ near_q
    if np.any(energy < 0) or any(energy[g].min() != 0 for g in groups):
        raise ValueError('near-cover seed lost an entire true semantic group')
    fields = zero_field_equalities(width) if zero_field else None
    if fields is not None:
        if lo or ro:
            raise ValueError('zero-field reduced chart currently requires zero-offset decoders')
        master_groups = negation_representative_groups(p,left,right,bits,groups)
        cube_rows = complement_cube_rows(margins)
    else:
        master_groups,cube_rows = groups,np.arange(len(matrix))
    domain = sorted(int(word) for group in master_groups for word in group)
    variables = {word:i+1 for i,word in enumerate(domain)}
    pair_count = sum(len(g)*(len(g)-1)//2 for g in master_groups)
    if pair_count > 250000:
        raise ValueError('exact-one master pair-incidence safety cap exceeded')
    if source_chart_seed:
        source_energy = matrix @ np.asarray(_q,dtype=float)
        if (np.any(source_energy < margins-1e-7) or any(abs(float(source_energy[g].min())) > 1e-7 for g in groups)
            or (fields is not None and np.max(np.abs(fields @ np.asarray(_q))) > 1e-7)):
            raise ValueError('source-chart seeding requires an independently complete separator in the chosen field family')
        preferred = preferred_chart(master_groups,source_energy,seed)
    else:
        preferred = preferred_chart(master_groups,energy,seed)
    report = dict(format='cryptoqubo.compact-square-probe.v1',status='unknown',mode='product',
        modulus=p,target=target,auxiliary_bits=0,certificates=[],records=[],history=[],
        scope='finite chart search on all true representatives at this fixed radix; no global optimum claim',
        existing_variables=width,initial_invalid_zero_states=int(np.count_nonzero((energy == 0)&(margins != 0))),
        semantic_groups=len(groups),master_groups=len(master_groups),master_witnesses=len(domain),
        modeled_cube_rows=len(cube_rows),zero_field_restricted=zero_field,
        physical_QUBO_auxiliaries_added=0,feasibility_before_coefficient_polish=True,
        source_chart_seed=source_chart_seed,near_cell_seed_available=bool(terms),
        explicit_primal_start_experiment=primal_start,
        unverified_decoder_search=free_decoder,real_points=[],
        initial_preferred_words=preferred)
    base_matrix = matrix[cube_rows]
    base_rhs = margins[cube_rows]
    with Solver(name='glucose4') as master:
        for group in master_groups:
            choices = [variables[int(word)] for word in group]
            master.add_clause(choices)
            for a,b in itertools.combinations(choices,2):
                master.add_clause([-a,-b])
        master.set_phases([variables[w] if w in preferred else -variables[w] for w in domain])
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag',0)
            env.start()
            for iteration in range(iterations):
                if time.monotonic() >= deadline:
                    break
                if iteration:
                    timer = Timer(max(.01,deadline-time.monotonic()),master.interrupt)
                    timer.daemon = True
                    timer.start()
                    try:
                        answer = master.solve_limited(expect_interrupt=True)
                    finally:
                        timer.cancel()
                        timer.join(timeout=1)
                    if answer is not True:
                        report['stop_reason'] = ('restricted_chart_master_exhausted' if answer is False
                                                 else 'chart_master_timeout')
                        break
                    positive = {i for i in master.get_model() if i > 0}
                    selected = tuple(int(next(w for w in group if variables[int(w)] in positive))
                                     for group in master_groups)
                else:
                    selected = preferred
                zeros = matrix[list(selected)]
                constrained = np.concatenate((base_matrix,zeros,*(() if fields is None else (fields,))))
                rhs = np.concatenate((base_rhs,np.zeros(len(selected)+(0 if fields is None else len(fields)),dtype=np.int64)))
                step = dict(iteration=iteration,selected_words=selected,
                            changed_groups_from_initial=sum(a != b for a,b in zip(selected,preferred)))
                with gp.Model('cell_seeded_chart_free_quadratic',env=env) as model:
                    model.Params.OutputFlag = 0
                    model.Params.Threads = 1
                    model.Params.Method = 1
                    model.Params.SoftMemLimit = 3
                    model.Params.FeasibilityTol = 1e-9
                    model.Params.InfUnbdInfo = 1
                    model.Params.DualReductions = 0
                    model.Params.TimeLimit = min(5,max(.01,deadline-time.monotonic()))
                    q = model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                    inequality = model.addMConstr(base_matrix.astype(float),q,gp.GRB.GREATER_EQUAL,base_rhs)
                    zero_eq = model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
                    field_eq = (None if fields is None else model.addMConstr(fields.astype(float),q,
                                gp.GRB.EQUAL,np.zeros(len(fields))))
                    model.setObjective(0)
                    if primal_start and source_chart_seed and not iteration:
                        install_lp_primal_start(model,q,_q)
                    model.optimize()
                    step['feasibility_status'] = int(model.Status)
                    if model.Status == gp.GRB.INFEASIBLE:
                        if source_chart_seed and not iteration:
                            raise AssertionError('free chart LP rejected the independently verified source polynomial')
                        dual = np.concatenate((inequality.FarkasDual,zero_eq.FarkasDual,
                                                *(() if field_eq is None else (field_eq.FarkasDual,))))
                        conflict,proof = sparse_chart_conflict(constrained,rhs,len(cube_rows),dual,
                                                              selected,0 if fields is None else len(fields))
                        step.update(exact_farkas=proof,conflict_words=conflict)
                        if conflict is None:
                            master.add_clause([-variables[w] for w in selected])
                            step['cut_scope'] = 'unresolved numeric chart skipped; no exact infeasibility claim'
                        elif not conflict:
                            report['stop_reason'] = 'fixed_inequality_and_field_relaxation_exactly_infeasible'
                            report['history'].append(step)
                            break
                        else:
                            master.add_clause([-variables[w] for w in conflict])
                            step['cut_scope'] = 'exact integer-verified conflicting representative subset'
                    elif model.SolCount:
                        feasible_values = q.X.copy()
                        norm = model.addVar(lb=0)
                        model.addConstr(q <= norm)
                        model.addConstr(q >= -norm)
                        model.setObjective(norm,gp.GRB.MINIMIZE)
                        model.Params.TimeLimit = min(8,max(.01,deadline-time.monotonic()))
                        if primal_start:
                            install_lp_primal_start(model,q,feasible_values,norm)
                        model.optimize()
                        if model.SolCount:
                            values = q.X
                            full_energy = matrix @ values
                            residual = float(np.min(full_energy-margins))
                            selected_error = float(np.max(np.abs(full_energy[list(selected)])))
                            step.update(continuous_norm=float(norm.X),full_cube_margin_residual=residual,
                                        selected_zero_residual=selected_error)
                            if residual >= -1e-7 and selected_error <= 1e-7:
                                all_selected = [int(g[np.argmin(full_energy[g])]) for g in groups]
                                if all(abs(float(full_energy[w])) <= 1e-7 for w in all_selected):
                                    report['real_points'].append(dict(iteration=iteration,
                                        selected_words=all_selected,continuous_coefficients=values.tolist(),
                                        continuous_norm=float(norm.X),
                                        whole_cube_margin_residual=residual,
                                        incumbent_zero_chart_compatible=bool(not free_decoder and
                                            np.max(np.abs(matrix[all_selected] @ np.asarray(_q))) <= 1e-7)))
                                    report['real_points'] = sorted(report['real_points'],
                                        key=lambda point:point['continuous_norm'])[:4]
                                    equalities = matrix[all_selected] if fields is None else np.vstack((matrix[all_selected],fields))
                                    for integers in common_denominator_candidates(values,equalities,
                                                                maximum=10000,denominator_limit=256):
                                        integer_energy = matrix @ np.asarray(integers,dtype=np.int64)
                                        if np.any(integer_energy < margins) or any(integer_energy[g].min() != 0 for g in groups):
                                            continue
                                        a,b,cof = left,right,integers
                                        if lo or ro:
                                            a,b,cof,_mask = zero_interface_gauge(p,left,right,lo,ro,integers)
                                        certificate = verified_leaf_candidate(p,a,b,cof,0,
                                            'verified-source/near-cell representative chart with exact Benders cuts and free quadratic LP','product',target)
                                        if certificate is not None:
                                            certificate.update(source_chart_iteration=iteration,
                                                near_cell_seed=bool(terms),source_chart_seed=source_chart_seed,
                                                zero_field_search_restricted=zero_field)
                                            report['certificates'].append(certificate)
                                            step['integer_score'] = score(cof)
                                            break
                                        if time.monotonic() >= deadline:
                                            break
                        # A feasible chart is not an infeasible chart! This
                        # exclusion only asks the finite sampler for another.
                        master.add_clause([-variables[w] for w in selected])
                        step['cut_scope'] = 'already sampled chart; not an infeasibility cut'
                    else:
                        report['stop_reason'] = 'LP_time_or_memory_limit_not_infeasibility'
                        report['history'].append(step)
                        break
                step['elapsed_seconds'] = time.monotonic()-started
                report['history'].append(step)
                if (not free_decoder and report['certificates']
                    and min(score(c['coefficients']) for c in report['certificates']) < score(_q)):
                    report['stop_reason'] = 'verified_formula_improves_source_literal_coefficient_score'
                    break
    report.update(status='sat' if report['certificates'] else 'unknown',seconds=time.monotonic()-started,
                  source_score=None if free_decoder else score(_q))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--cover',type=Path)
    inputs.add_argument('--catalog-modulus',type=int)
    inputs.add_argument('--decoder',type=Path,help='unverified, full-residue radix specification; no known separator required')
    parser.add_argument('--decoder-source',type=Path)
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--iterations',type=int,default=64)
    parser.add_argument('--primal-start',action='store_true',help='opt-in primal-simplex start experiment; default retains dual simplex')
    parser.add_argument('--zero-field',action='store_true')
    parser.add_argument('--source-chart-seed',action='store_true',
                        help='start at the complete verified source chart before exploring alternative representatives')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if not 1 <= args.iterations <= 256:
        parser.error('finite chart count must be between 1 and 256')
    if args.decoder:
        if args.source_chart_seed or args.decoder_source:
            parser.error('unverified decoder mode cannot pretend to have a verified source chart')
        source = json.loads(args.decoder.read_text())
        p,_target,left,right,*_rest = free_decoder_point(source)
        cover = dict(modulus=p,variables=len(left)+len(right))
    elif args.catalog_modulus is not None:
        if not args.source_chart_seed or args.decoder_source:
            parser.error('catalog-only mode requires --source-chart-seed and no alternate decoder source')
        source = catalog_source(args.catalog_modulus)
        cover = dict(modulus=args.catalog_modulus,
                     variables=len(source['left_basis'])+len(source['right_basis']))
    else:
        cover = json.loads(args.cover.read_text())
        source = (json.loads(args.decoder_source.read_text()) if args.decoder_source else
                  catalog_source(cover['modulus']))
    result = probe(cover,source,args.max_seconds,args.seed,args.zero_field,
                   iterations=args.iterations,source_chart_seed=args.source_chart_seed,primal_start=args.primal_start)
    result['source'] = str(args.decoder or args.cover) if args.decoder or args.cover else f'catalog:{args.catalog_modulus}'
    atomic_json(args.output,result)


if __name__ == '__main__':
    main()
