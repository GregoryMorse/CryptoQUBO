#!/usr/bin/env python3
"""LP-first representative exchanges in an already verified modular leaf.

This bounded neighborhood does not search radix labels or claim global
optimality. Reuse the full LP matrix and change one zero equation at a time.
Only LP-feasible charts enter integer mode; every result is audited separately.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.polish_cached_modular_leaf import lifted_qubo_features, lifted_relation_rows
from scripts.polish_streaming_fixed_leaf import atomic_json, side_residues, separate
from sat_qubo.modular_qubo import (ExistentialModularSquareProblem,
    ExistentialModularMultiplicationProblem, verify_existential_modular_multiplication_qubo)


def audit_modular_candidate(source, maximum_total_variables=16):
    original = len(source['left_basis']) + len(source['right_basis'])
    auxiliary = source.get('auxiliary_bits',0)
    total = original + auxiliary
    mode = source.get('mode','product')
    if maximum_total_variables not in (16,18):
        raise ValueError('explicit variable limit must be sixteen or eighteen')
    if (source.get('status') != 'sat' or mode not in ('product','square') or
        not 0 <= auxiliary <= 2 or total > maximum_total_variables or auxiliary and total > 16):
        raise ValueError('a compact SAT modular certificate with <=2 auxiliaries is required')
    if source.get('left_offset',0) or source.get('right_offset',0):
        raise ValueError('affine offsets must not be discarded; this lane supports zero offsets only')
    coefficients = source['coefficients']
    if (len(coefficients) != total*(total+1)//2+1 or
        any(int(value) != value for value in coefficients) or max(map(abs,coefficients)) > 10**9):
        raise ValueError('exact integer coefficients of safe size are required')
    p = source['modulus']
    output_domain = {x*x % p for x in range(p)} if mode == 'square' else set(range(p))
    left = side_residues(source['left_basis'],p)
    right = side_residues(source['right_basis'],p)
    if set(map(int,left)) != set(range(p)) or not output_domain <= set(map(int,right)):
        raise ValueError('incomplete residue interface')
    if not auxiliary:
        bad,audit = separate(tuple(map(int,coefficients)),left,right,p,
            int(source['target']) % p if mode == 'product' else -1,exact=True,mode=mode)
        if bad or audit['status'] != 'verified':
            raise ValueError(f'integer modular audit failed: {audit["status"]}')
        return audit
    problem = (ExistentialModularSquareProblem(p,tuple(source['left_basis']),tuple(source['right_basis']))
               if mode == 'square' else ExistentialModularMultiplicationProblem(p,
               int(source['target']) % p,tuple(source['left_basis']),tuple(source['right_basis'])))
    verified,message,witnesses = verify_existential_modular_multiplication_qubo(
        problem,source['coefficients'],auxiliary,tolerance=0)
    if not verified:
        raise ValueError(f'integer modular audit failed: {message}')
    return {'status':'verified','covered_semantics':len(witnesses),'assignments':1 << total}


def exchange_table(source, maximum_total_variables=16):
    audit_modular_candidate(source, maximum_total_variables)
    original = len(source['left_basis']) + len(source['right_basis'])
    total = original + source.get('auxiliary_bits', 0)
    if total > maximum_total_variables:
        raise ValueError('bounded dense exchange lane exceeds its explicit variable limit')
    words = np.arange(1 << total, dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(total,dtype=np.uint64)) & 1).astype(np.int8)
    # Binary features remain exact and compact; coefficient products promote
    # to int64 in the integer oracle rather than retaining a float matrix.
    matrix = lifted_qubo_features(bits, original).astype(np.int8)
    mode = source.get('mode','product')
    valid, groups = lifted_relation_rows(source['modulus'], source.get('target',-1),
        tuple(source['left_basis']), tuple(source['right_basis']), bits, mode)
    margins = np.ones(len(words),dtype=np.int8)
    margins[valid] = 0
    energy = matrix @ np.asarray(source['coefficients'],dtype=np.int64)
    selected = tuple(int(group[np.flatnonzero(energy[group] == 0)[0]]) for group in groups)
    exchanges = [((int(word)^selected[index]).bit_count(), int(energy[word]), index, int(word))
        for index, group in enumerate(groups) for word in group if int(word) != selected[index]]
    exchanges.sort()
    return matrix, margins, groups, selected, exchanges


def neighborhood_changes(source, groups, selected, exchanges, complement_paired=False):
    """Return valid chart changes; complement pairing is a local restriction."""
    if not complement_paired:
        return [(distance,energy,((group,word),)) for distance,energy,group,word in exchanges]
    p = source['modulus']
    if (source.get('mode','product') != 'product' or source.get('auxiliary_bits',0)
        or sum(source['left_basis']) % p or sum(source['right_basis']) % p):
        raise ValueError('complement pairing requires aux=0 product radices with both sums zero modulo n')
    total = len(source['left_basis']) + len(source['right_basis'])
    mask = (1 << total)-1
    group_for_word = np.full(1 << total,-1,dtype=np.int32)
    for index, group in enumerate(groups):
        group_for_word[group] = index
    energy_for_word = {word:energy for _distance,energy,_group,word in exchanges}
    energy_for_word.update({word:0 for word in selected})
    candidates = {}
    for _distance,_energy,group,word in exchanges:
        mate = mask ^ word
        mate_group = int(group_for_word[mate])
        if mate_group < 0:
            raise AssertionError('simultaneous complement did not preserve modular product validity')
        if mate_group == group:
            continue  # Self-orbits require multiple zeros in one fiber, not this neighborhood.
        changes = tuple(sorted((g,w) for g,w in ((group,word),(mate_group,mate)) if w != selected[g]))
        distance = sum((selected[g]^w).bit_count() for g,w in changes)
        energy = sum(energy_for_word[w] for _g,w in changes)
        candidates[changes] = (distance,energy,changes)
    return sorted(candidates.values())


def violated_rows(matrix, margins, values, active, batch=256, exact=False):
    """Return the global deficit and new globally valid inequalities only."""
    energies = (matrix @ np.asarray(values,dtype=np.int64) if exact
                else matrix @ np.asarray(values,dtype=float))
    deficits = margins - energies
    bad = np.flatnonzero(deficits > (0 if exact else 1e-7))
    new = np.asarray([int(row) for row in bad if int(row) not in active],dtype=np.int64)
    if len(new) > batch:
        new = new[np.argpartition(deficits[new],-batch)[-batch:]]
    return float(np.max(deficits,initial=0)), tuple(map(int,new))


def separated_lp(model, q, matrix, margins, active, deadline, batch=256):
    """Global row-generation LP: subset rejection or full-cube feasible point."""
    import gurobipy as gp
    rounds = 0
    while time.monotonic() < deadline:
        model.Params.TimeLimit = max(0.001,deadline-time.monotonic())
        model.optimize()
        rounds += 1
        status = int(model.Status)
        if status == gp.GRB.INFEASIBLE:
            return {'lp_status':status,'separation_rounds':rounds,
                    'full_cube_feasible':False,'active_rows':len(active)}
        if model.SolCount:
            deficit, rows = violated_rows(matrix,margins,q.X,active,batch)
            if deficit <= 1e-7:
                return {'lp_status':status,'separation_rounds':rounds,
                        'full_cube_feasible':True,'active_rows':len(active)}
            if not rows:
                return {'lp_status':status,'separation_rounds':rounds,
                        'full_cube_feasible':False,'active_rows':len(active),
                        'separation_status':'numerically_inconsistent_active_rows'}
            model.addMConstr(matrix[list(rows)].astype(float),q,gp.GRB.GREATER_EQUAL,margins[list(rows)].astype(float))
            active.update(rows)
        else:
            break
    return {'lp_status':int(model.Status) if rounds else 9,'separation_rounds':rounds,
            'full_cube_feasible':False,'active_rows':len(active),
            'separation_status':'unknown_or_deadline'}


def coefficient_neighborhood_bounds(values, cap, radius):
    values = np.asarray(values,dtype=float)
    if cap <= 0 or radius < 0 or not np.all(np.isfinite(values)):
        raise ValueError('finite centers, positive cap and nonnegative radius required')
    lower = np.maximum(-cap,np.floor(values)-radius)
    upper = np.minimum(cap,np.ceil(values)+radius)
    if np.any(lower > upper):
        raise ValueError('coefficient neighborhood lies outside the cap')
    return lower.astype(np.int64),upper.astype(np.int64)


def integer_chart(matrix, margins, selected, values, cap, timeout, threads, active_rows=None,
                  coefficient_radius=None,extra_equalities=None):
    import gurobipy as gp
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':threads}) as env,gp.Model('fixed_chart_integer_cap',env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = threads
        started = time.monotonic()
        model.Params.SoftMemLimit = 3.0
        model.Params.IntFeasTol = 1e-9
        model.Params.FeasibilityTol = 1e-9
        model.Params.MIPFocus = 1
        model.Params.SolutionLimit = 1
        lower,upper = (-cap,cap) if coefficient_radius is None else coefficient_neighborhood_bounds(
            values,cap,coefficient_radius)
        q = model.addMVar(matrix.shape[1], lb=lower, ub=upper, vtype=gp.GRB.INTEGER)
        active = set(range(len(matrix))) if active_rows is None else set(active_rows)
        model.addMConstr(matrix[list(sorted(active))].astype(float), q, gp.GRB.GREATER_EQUAL, margins[list(sorted(active))].astype(float))
        model.addMConstr(matrix[list(selected)].astype(float), q, gp.GRB.EQUAL, np.zeros(len(selected)))
        if extra_equalities is not None:
            extra = np.asarray(extra_equalities,dtype=float)
            if extra.ndim != 2 or extra.shape[1] != matrix.shape[1] or not np.all(np.isfinite(extra)):
                raise ValueError('additional zero equalities must match the coefficient dimension')
            model.addMConstr(extra,q,gp.GRB.EQUAL,np.zeros(len(extra)))
        q.Start = np.rint(values)
        model.setObjective(0.0)
        while time.monotonic()-started < timeout:
            model.Params.TimeLimit = max(0.001,timeout-(time.monotonic()-started))
            model.optimize()
            if not model.SolCount:
                return None,int(model.Status),active
            candidate = tuple(map(int,np.rint(q.X)))
            deficit,rows = violated_rows(matrix,margins,candidate,active,exact=True)
            if deficit <= 0 and np.all(matrix[list(selected)].astype(np.int64) @ np.asarray(candidate,dtype=np.int64) == 0):
                return candidate,int(model.Status),active
            if not rows:
                break
            model.addMConstr(matrix[list(rows)].astype(float),q,gp.GRB.GREATER_EQUAL,margins[list(rows)].astype(float))
            active.update(rows)
        return None,9,active


def main():
    import gurobipy as gp
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--target-cap',type=int,default=64)
    parser.add_argument('--lp-seconds',type=float,default=0.5)
    parser.add_argument('--integer-seconds',type=float,default=3)
    parser.add_argument('--max-seconds',type=float,default=120)
    parser.add_argument('--maximum-exchanges',type=int,default=300)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--lp-method',type=int,choices=(0,1,2),default=1,
                        help='native LP algorithm; a solver abort is not a feasibility decision')
    parser.add_argument('--minimize-lp-max',action='store_true',
                        help='optimize the continuous norm before fixed-chart integer recovery')
    parser.add_argument('--maximum-retained-lp-points',type=int,default=4)
    parser.add_argument('--complement-paired',action='store_true',
                        help='change a linked complement pair of valid product witnesses together')
    parser.add_argument('--lazy-rows',action='store_true',
                        help='reuse globally valid separated inequalities instead of loading the entire LP upfront')
    parser.add_argument('--maximum-total-variables',type=int,default=16,choices=(16,18),
                        help='explicit opt-in for eighteen aux=0 coordinates; requires lazy rows')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.target_cap,args.lp_seconds,args.integer_seconds,args.max_seconds,
           args.maximum_exchanges,args.threads) <= 0:
        parser.error('all finite budgets and coefficient cap must be positive')
    if args.maximum_retained_lp_points < 0:
        parser.error('retained-point limit must be nonnegative')
    if args.maximum_total_variables > 16 and not args.lazy_rows:
        parser.error('the eighteen-coordinate lane requires lazy row separation')
    from scripts.promote_streaming_leaf import certificate_records
    sources = certificate_records(json.loads(args.input.read_text()))
    source = min(sources,key=lambda row:(len(row['left_basis'])+len(row['right_basis'])+
        row.get('auxiliary_bits',0),max(map(abs,row['coefficients']))))
    matrix, margins, groups, selected, exchanges = exchange_table(source,args.maximum_total_variables)
    changes_list = neighborhood_changes(source,groups,selected,exchanges,args.complement_paired)
    started = time.monotonic()
    report = {'format':'cryptoqubo.chart-exchange-probe.v1', 'modulus':source['modulus'],
              'mode':source.get('mode','product'),'target':source.get('target',-1),
              'status':'running','exhaustive':False,
              'scope':'complement-paired exchange at fixed radix' if args.complement_paired else 'one representative exchange at fixed radix',
              'lazy_rows':args.lazy_rows,
              'maximum_total_variables':args.maximum_total_variables,
              'target_coefficient_cap':args.target_cap,'total_neighbor_charts':len(changes_list),
              'records':[],'certificates':[],'feasible_lp_points':[]}
    atomic_json(args.output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':args.threads}) as env,gp.Model('shared_matrix_chart_exchange_LP',env=env) as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = args.threads
        model.Params.Method = args.lp_method
        model.Params.LPWarmStart = 2
        model.Params.SoftMemLimit = 3.0
        model.Params.FeasibilityTol = 1e-9
        q = model.addMVar(matrix.shape[1],lb=-args.target_cap,ub=args.target_cap)
        if args.lazy_rows:
            energy = matrix @ np.asarray(source['coefficients'],dtype=float)
            invalid = np.flatnonzero(margins == 1)
            active_rows = set(map(int,invalid[np.argsort(energy[invalid])[:64]]))
            active_rows.update(map(int,np.flatnonzero(energy == 0)))
        else:
            active_rows = set(range(len(matrix)))
        initial_rows = list(sorted(active_rows))
        model.addMConstr(matrix[initial_rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[initial_rows].astype(float))
        equalities = [model.addConstr(matrix[row].astype(float) @ q == 0) for row in selected]
        if args.minimize_lp_max:
            maximum = model.addVar(lb=0,ub=args.target_cap)
            model.addConstr(q <= maximum)
            model.addConstr(q >= -maximum)
            model.setObjective(maximum,gp.GRB.MINIMIZE)
        else:
            model.setObjective(0.0)
        for _distance, _energy, changes in changes_list[:args.maximum_exchanges]:
            remaining = args.max_seconds-(time.monotonic()-started)
            if remaining <= 0:
                break
            for group,word in changes:
                model.remove(equalities[group])
                equalities[group] = model.addConstr(matrix[word].astype(float) @ q == 0)
            record = {'changes':[{'group_index':group,'old_word':selected[group],'new_word':word}
                                 for group,word in changes],
                      'lp_status':9}
            if args.lazy_rows:
                record.update(separated_lp(model,q,matrix,margins,active_rows,
                    time.monotonic()+min(args.lp_seconds,remaining)))
            else:
                model.Params.TimeLimit = min(args.lp_seconds,remaining)
                model.optimize()
                record['lp_status'] = int(model.Status)
            if model.SolCount and (not args.lazy_rows or record.get('full_cube_feasible')):
                values = np.asarray(q.X)
                changed = list(selected)
                for group,word in changes:
                    changed[group] = word
                # Do not pass a numerically invalid LP point into integer mode.
                if (np.max(margins-matrix@values) <= 1e-6
                    and np.max(np.abs(matrix[changed]@values)) <= 1e-6):
                    if len(report['feasible_lp_points']) < args.maximum_retained_lp_points:
                        report['feasible_lp_points'].append(dict(changes=record['changes'],
                            selected_words=changed,continuous_coefficients=values.tolist(),
                            continuous_maximum=float(np.max(np.abs(values))),
                            full_cube_feasible=True,lp_status=record['lp_status'],
                            scope='full-cube real point; not an integer catalog certificate'))
                        atomic_json(args.output,report)
                    remaining = args.max_seconds-(time.monotonic()-started)
                    if remaining > 0:
                        coefficients, status, integer_rows = integer_chart(matrix,margins,changed,values,
                            args.target_cap,min(args.integer_seconds,remaining),args.threads,
                            active_rows if args.lazy_rows else None)
                        if args.lazy_rows:
                            new_rows = list(integer_rows-active_rows)
                            if new_rows:
                                model.addMConstr(matrix[new_rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[new_rows].astype(float))
                                active_rows.update(new_rows)
                        record['integer_status'] = status
                        if coefficients is not None:
                            candidate = {k:source[k] for k in ('modulus','left_basis','right_basis')}
                            candidate.update(status='sat',mode=source.get('mode','product'),
                                target=source.get('target',-1),auxiliary_bits=source.get('auxiliary_bits',0),coefficients=coefficients,
                                max_abs_coefficient=max(map(abs,coefficients)),
                                nonzero_coefficients=sum(c!=0 for c in coefficients),
                                coefficient_l1=sum(map(abs,coefficients)),
                                method='LP-filtered single-chart-exchange integer feasibility')
                            try:
                                candidate['verification'] = audit_modular_candidate(candidate,args.maximum_total_variables)
                                report['certificates'].append(candidate)
                                record['status'] = 'sat'
                            except ValueError:
                                record['status'] = 'integer_audit_failed'
            report['records'].append(record)
            atomic_json(args.output,report)
            for group,_word in changes:
                model.remove(equalities[group])
                equalities[group] = model.addConstr(matrix[selected[group]].astype(float) @ q == 0)
            if report['certificates']:
                break
    report['seconds'] = time.monotonic()-started
    report['status'] = 'sat' if report['certificates'] else 'finished_bounded_neighborhood'
    report['all_neighbor_charts_tested'] = len(report['records']) == len(changes_list)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
