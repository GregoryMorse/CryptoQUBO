#!/usr/bin/env python3
"""Reoptimize all square coefficients at a fixed, explicit small state count.

Frozen Q+a*ell repairs retain a useful chart but may hit a restricted wall.
This probe keeps the coordinate budget, not those coefficients or witnesses.
Every LP point is separated over the entire cube; only a fully audited integer
certificate is SAT. Cross-modulus inherited energies are priorities only.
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
    sys.path.insert(0,str(ROOT))

from scripts.polish_cached_modular_leaf import lifted_qubo_features,lifted_relation_rows
from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates, side_residues
from scripts.probe_compact_square_radices import square_table
from scripts.probe_partial_square_affine_lift import recover_lifted_partial_square_separator, verified_candidate
from scripts.probe_square_chart_exchanges import separated_lp, integer_chart
from scripts.promote_streaming_leaf import certificate_records, verified_streaming_entry
from scripts.search_square_energy_descent import coverage_weights, objective_row, objective_constraint_rows


def state_table(p,left,right,auxiliary,mode='square',target=-1,*,left_offset=0,right_offset=0,
                maximum_total_variables=18):
    original = len(left)+len(right)
    original_limit = 16 if maximum_total_variables == 18 else 20
    if (maximum_total_variables not in (18,20) or not 0 <= auxiliary <= 3 or original > original_limit
        or original+auxiliary > maximum_total_variables or mode not in ('square','product')):
        raise ValueError('fixed-state lane defaults to <=16 originals/18 total; explicit opt-in permits <=20 total, <=3 states')
    if (left_offset or right_offset) and (mode != 'product' or auxiliary):
        raise ValueError('this affine lane supports aux-free product relations only')
    if (set(map(int,(side_residues(left,p)+left_offset) % p)) != set(range(p)) or
        not ({x*x % p for x in range(p)} if mode == 'square' else set(range(p)))
        <= set(map(int,(side_residues(right,p)+right_offset) % p))):
        raise ValueError('both square residue interfaces must be complete')
    if mode == 'square':
        _bits,_matrix,original_margins,original_groups = square_table(p,left,right)
    words = np.arange(1 << (original+auxiliary),dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(original+auxiliary,dtype=np.uint64)) & 1).astype(np.int8)
    matrix = lifted_qubo_features(bits,original,dtype=np.int8)
    if mode == 'square':
        margins = np.tile(original_margins,1 << auxiliary)
        groups = [np.concatenate([group+(block << original) for block in range(1 << auxiliary)])
                  for group in original_groups]
    else:
        valid,groups = lifted_relation_rows(p,target,tuple(left),tuple(right),bits,mode,left_offset,right_offset)
        margins = np.ones(len(bits),dtype=np.int8)
        margins[valid] = 0
    return bits,matrix,margins,groups


def verified_leaf_candidate(p,left,right,coefficients,auxiliary,method,mode='square',target=-1,
                            *,left_offset=0,right_offset=0):
    if mode == 'square':
        if left_offset or right_offset:
            raise ValueError('affine square offsets are not supported by this certificate lane')
        return verified_candidate(p,left,right,coefficients,auxiliary,method)
    trial = dict(status='sat',mode=mode,modulus=p,target=target,
        left_basis=left,right_basis=right,auxiliary_bits=auxiliary,coefficients=coefficients,
        max_abs_coefficient=max(map(abs,coefficients)),
        nonzero_coefficients=sum(value != 0 for value in coefficients),
        coefficient_l1=sum(map(abs,coefficients)),method=method)
    try:
        if left_offset or right_offset:
            from scripts.verify_affine_streaming_leaf import verify_affine_leaf
            trial.update(left_offset=left_offset % p,right_offset=right_offset % p)
            trial['verification'] = verify_affine_leaf(trial)
        else:
            trial['verification'] = verified_streaming_entry(trial,allow_small_auxiliary=bool(auxiliary),
                maximum_auxiliary_bits=max(2,auxiliary))[2]
        return trial
    except ValueError:
        return None


def inherited_state_energies(bits,source,left_width,original):
    """Preserve original/auxiliary cache ordering across new radix ports."""
    old_left,old_right = len(source['left_basis']),len(source['right_basis'])
    auxiliary = source.get('auxiliary_bits',0)
    if old_left > left_width or old_right > original-left_width or bits.shape[1] != original+auxiliary:
        raise ValueError('inherited ports do not fit the extended interface')
    inherited = (*range(old_left),*range(left_width,left_width+old_right),
                 *range(original,original+auxiliary))
    matrix = lifted_qubo_features(bits[:,inherited],old_left+old_right).astype(np.int8)
    return matrix @ np.asarray(source['coefficients'],dtype=np.int64)


def adjust_basis(basis,p,append=None,replace=None,append_digits=None):
    if sum(value is not None for value in (append,replace,append_digits)) > 1:
        raise ValueError('a radix side cannot use multiple append/replacement specifications')
    result = list(basis)
    digits = (append,) if append is not None else tuple(append_digits or ())
    if len(digits) > 2 or any(not 0 < digit < p for digit in digits):
        raise ValueError('at most two appended nonzero residue digits are allowed')
    result.extend(digits)
    if replace is not None:
        if not 0 < replace < p:
            raise ValueError('changed radix digit must be a nonzero residue')
        if not result:
            raise ValueError('an existing radix port is required for replacement')
        result[-1] = replace
    return result


def select_minimum_words(groups,energy,rng,original,auxiliary):
    """Break tied minima across state blocks, not always at auxiliary word zero.

    A freshly appended state has zero coefficients. First-argmin selection
    otherwise leaves every selected witness at state zero; the LP objective
    then never sees the new state, and nearest-eight restart candidates can
    preserve that accidental restriction indefinitely.
    """
    chosen = []
    for group in groups:
        minimum = energy[group].min()
        if not auxiliary:
            chosen.append(int(group[np.argmin(energy[group])]))
            continue
        tied = group[energy[group] <= minimum+1e-9]
        states = np.unique(tied >> original)
        state = int(states[int(rng.integers(len(states)))])
        options = tied[tied >> original == state]
        chosen.append(int(options[int(rng.integers(len(options)))]))
    return tuple(chosen)


def restart_alternative(group,selected,energy,rng,original,auxiliary):
    alternatives = [int(word) for word in group if int(word) != selected]
    if not alternatives:
        return selected
    if auxiliary:
        # Choose the state block BEFORE the nearest-representative shortlist.
        states = sorted({word >> original for word in alternatives})
        state = states[int(rng.integers(len(states)))]
        alternatives = [word for word in alternatives if word >> original == state]
    alternatives.sort(key=lambda word:energy[word])
    return alternatives[int(rng.integers(min(8,len(alternatives))))]


def significant_quality_improvement(quality,best):
    """Do not mistake floating LP drift for progress on a flat chart."""
    if best is None or quality[0] < best[0]:
        return True
    if quality[0] != best[0]:
        return False
    return quality[1] < best[1]-1e-7*max(1.0,abs(best[1]))


def plateau_requires_restart(next_selected,selected,seen_count,stalled):
    # Random tied state representatives can change forever at the SAME LP
    # optimum. Exact word-repetition alone is not a convergence diagnostic.
    return next_selected == selected or seen_count > 1 or stalled >= 5


def initial_violation_rows(margins,seed_energy,limit=4096):
    """Warm only genuinely violated, globally valid cube inequalities."""
    deficits = np.asarray(margins)-np.asarray(seed_energy)
    if limit < 1 or deficits.ndim != 1 or not np.all(np.isfinite(deficits)):
        raise ValueError('finite aligned seed energies and a positive row limit required')
    rows = np.flatnonzero(deficits > 1e-7)
    if len(rows) > limit:
        rows = rows[np.argpartition(deficits[rows],-limit)[-limit:]]
    return tuple(map(int,rows))


def search(p,left,right,auxiliary,matrix,margins,groups,seed_energy,*,timeout=60,
           iterations=500,threads=4,seed=0,integer_seconds=0,update=None,seed_coefficients=None,
           mode='square',target=-1,extra_equalities=None,left_offset=0,right_offset=0,
           separation_batch=256):
    import gurobipy as gp
    started = time.monotonic()
    deadline = started+timeout
    semantic_count = len(groups)
    if not 1 <= separation_batch <= 4096:
        raise ValueError('separation batch must lie between one and 4096 rows')
    rng = np.random.default_rng(seed)
    original = len(left)+len(right)
    selected = select_minimum_words(groups,seed_energy,rng,original,auxiliary)
    initial_minima = np.asarray([seed_energy[group].min() for group in groups])
    # An inherited cross-modulus priority is not a valid separator and must not
    # enter the coverage census or be retained as a certified LP point.
    weights = coverage_weights(np.maximum(initial_minima,0))
    history,seen = [],{}
    best_quality = None
    best_point = None
    certificates = []
    if seed_coefficients is not None:
        values = np.asarray(seed_coefficients,dtype=float)
        if (len(values) != matrix.shape[1] or not np.all(np.isfinite(values)) or
            not np.allclose(matrix @ values,seed_energy,rtol=0,atol=1e-7)
            or np.max(margins-seed_energy) > 1e-7
            or (extra_equalities is not None and np.max(np.abs(extra_equalities @ values)) > 1e-7)):
            raise ValueError('retained initial coefficients must separate this entire cube')
        covered = int(np.count_nonzero(np.abs(initial_minima) <= 1e-7))
        best_quality = (-covered,float(np.maximum(initial_minima,0).sum()))
        best_point = dict(original_variables=len(left)+len(right),auxiliary_bits=auxiliary,
            continuous_coefficients=values.tolist(),selected_words=selected,
            fiber_minima=initial_minima.tolist(),approximately_zero_fibers=covered,
            iteration=-1,full_cube_separated=True,
            exact_integer_partial=bool(np.all(values == np.rint(values))))
        if update is not None:
            update(best_point,history,certificates)
    restarts = stalled = 0
    active = set(map(int,np.linspace(0,len(matrix)-1,min(2048,len(matrix)))))
    active.update(initial_violation_rows(margins,seed_energy))
    with gp.Model('fixed_state_square_energy_descent') as model:
        model.Params.OutputFlag = 0
        model.Params.Threads = threads
        model.Params.Method = 1
        model.Params.LPWarmStart = 2
        model.Params.SoftMemLimit = 3
        model.Params.FeasibilityTol = 1e-9
        q = model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
        if extra_equalities is not None:
            model.addMConstr(np.asarray(extra_equalities,dtype=float),q,gp.GRB.EQUAL,
                np.zeros(len(extra_equalities)))
        rows = sorted(active)
        model.addMConstr(matrix[rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[rows].astype(float))
        for iteration in range(iterations):
            if time.monotonic() >= deadline:
                break
            rows = objective_constraint_rows(selected,margins,active)
            if rows:
                model.addMConstr(matrix[list(rows)].astype(float),q,gp.GRB.GREATER_EQUAL,margins[list(rows)].astype(float))
                active.update(rows)
            model.setObjective(objective_row(matrix,selected,weights) @ q,gp.GRB.MINIMIZE)
            separation = separated_lp(model,q,matrix,margins,active,deadline,batch=separation_batch)
            if not separation['full_cube_feasible']:
                history.append(dict(iteration=iteration,**separation))
                break
            values = np.asarray(q.X)
            energy = matrix @ values
            minima = np.asarray([energy[group].min() for group in groups])
            covered = int(np.count_nonzero(np.abs(minima) <= 1e-7))
            next_selected = select_minimum_words(groups,energy,rng,original,auxiliary)
            quality = (-covered,float(np.maximum(minima,0).sum()))
            if significant_quality_improvement(quality,best_quality):
                best_quality = quality
                stalled = 0
                best_point = dict(original_variables=len(left)+len(right),auxiliary_bits=auxiliary,
                    continuous_coefficients=values.tolist(),selected_words=next_selected,
                    fiber_minima=minima.tolist(),approximately_zero_fibers=covered,
                    iteration=iteration,full_cube_separated=True)
            else:
                stalled += 1
            history.append(dict(iteration=iteration,covered_semantics=covered,
                elapsed_seconds=time.monotonic()-started,
                sum_fiber_minima=float(minima.sum()),continuous_maximum=float(np.max(np.abs(values))),
                restarts=restarts,stalled_iterations=stalled,
                selected_auxiliary_states=sorted({word >> original for word in next_selected}),
                **separation))
            if update is not None and (iteration % 5 == 0 or covered == semantic_count):
                update(best_point,history,certificates)
            if covered == semantic_count:
                equalities = matrix[list(next_selected)]
                if extra_equalities is not None:
                    equalities = np.vstack((equalities,extra_equalities))
                for candidate in common_denominator_candidates(values,equalities,
                        denominator_limit=256,maximum=10000):
                    certificate = verified_leaf_candidate(p,left,right,candidate,auxiliary,
                        'free-coefficient collective fixed-state modular energy descent',mode,target,
                        left_offset=left_offset,right_offset=right_offset)
                    if certificate:
                        certificates.append(certificate)
                        break
                    if time.monotonic() >= deadline:
                        break
                if not certificates and integer_seconds > 0:
                    for scale,radius in ((1,1),(1.5,1),(2,1),(2,2)):
                        if time.monotonic() >= deadline:
                            break
                        cap = min(10000,int(np.ceil(scale*np.max(np.abs(values))))+radius)
                        try:
                            coefficients,_status,_rows = integer_chart(matrix,margins,next_selected,
                                scale*values,cap,min(integer_seconds,deadline-time.monotonic()),
                                threads,active,coefficient_radius=radius,extra_equalities=extra_equalities)
                        except ValueError:
                            continue
                        if coefficients is not None:
                            certificate = verified_leaf_candidate(p,left,right,coefficients,auxiliary,
                                'collective fixed-state descent with bounded integer recovery',mode,target,
                                left_offset=left_offset,right_offset=right_offset)
                            if certificate:
                                certificates.append(certificate)
                                break
                if certificates:
                    break
            weights = coverage_weights(minima)
            seen[next_selected] = seen.get(next_selected,0)+1
            if plateau_requires_restart(next_selected,selected,seen[next_selected],stalled):
                restarts += 1
                stalled = 0
                weights *= np.exp(rng.uniform(-3,3,size=semantic_count))
                # Reopen nonzero fibers first without preserving any old hard
                # zero equations. All updated choices remain valid words.
                changed = list(next_selected)
                for group in np.argsort(-minima)[:2+restarts % 3]:
                    changed[group] = restart_alternative(groups[group],changed[group],energy,rng,original,auxiliary)
                next_selected = tuple(changed)
            selected = next_selected
    return dict(status='sat' if certificates else 'unknown',best_lift_point=best_point,
                history=history,iterations=len(history),seconds=time.monotonic()-started),certificates


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--modulus',type=int,help='cross-modulus transfer from a verified certificate only')
    parser.add_argument('--append-input-digit',type=int)
    parser.add_argument('--append-output-digit',type=int)
    parser.add_argument('--append-output-digits',type=int,nargs='+',
                        help='explicit one/two-port output extension; total variable guard remains unchanged')
    parser.add_argument('--replace-input-last-digit',type=int,
                        help='same-width transfer by relabeling an existing final radix port')
    parser.add_argument('--replace-output-last-digit',type=int)
    parser.add_argument('--real-point-seed',action='store_true',
                        help='fully revalidate a real partial seed without requiring an integer partial formula')
    parser.add_argument('--max-seconds',type=float,default=60)
    parser.add_argument('--iterations',type=int,default=500)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--integer-seconds',type=float,default=8)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.max_seconds,args.iterations,args.threads) <= 0 or args.integer_seconds < 0:
        parser.error('positive finite budgets required')
    payload = json.loads(args.input.read_text())
    if args.modulus is None:
        if any(value is not None for value in (args.append_input_digit,args.append_output_digit,
                args.replace_input_last_digit,args.replace_output_last_digit,args.append_output_digits)):
            parser.error('changed ports require an explicit transfer modulus')
        rows = [(row,row.get('best_lift_point') or row.get('best_point')) for row in payload['records']]
        rows = [(row,point) for row,point in rows if point]
        row,point = min(rows,key=lambda pair:-pair[1]['approximately_zero_fibers'])
        p,left,right = payload['modulus'],row['input_basis'],row['output_basis']
        auxiliary = int(point.get('auxiliary_bits',0))
        if args.real_point_seed:
            from scripts.probe_partial_square_chart_completion import real_partial_table
            _bits,matrix,margins,groups,_base,energy = real_partial_table(p,left,right,point)
            seed_coefficients = point['continuous_coefficients']
        else:
            _bits,matrix,margins,groups,base,energy = recover_lifted_partial_square_separator(p,left,right,point)
            seed_coefficients = base
        scope = 'same-modulus free reoptimization at fixed coordinates and state count'
    else:
        source = min(certificate_records(payload),key=lambda row:max(map(abs,row['coefficients'])))
        if source.get('mode') != 'square':
            raise ValueError('only verified square parents may transfer')
        auxiliary = int(source.get('auxiliary_bits',0))
        verified_streaming_entry(source,allow_small_auxiliary=bool(auxiliary),maximum_auxiliary_bits=max(2,auxiliary))
        p = args.modulus
        left = adjust_basis(source['left_basis'],p,args.append_input_digit,args.replace_input_last_digit)
        right = adjust_basis(source['right_basis'],p,args.append_output_digit,args.replace_output_last_digit,
            args.append_output_digits)
        bits,matrix,margins,groups = state_table(p,left,right,auxiliary)
        energy = inherited_state_energies(bits,source,len(left),len(left)+len(right))
        seed_coefficients = None
        scope = 'inherited state ports only; separator re-solved for the new modulus, no transfer theorem'
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=p,status='running',
        source=str(args.input),exhaustive=False,scope=scope,coefficients_unbounded=True,
        records=[],certificates=[])
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=auxiliary)
    report['records'].append(record)
    def update(point,history,certificates):
        record.update(best_lift_point=point,history=history,iterations=len(history))
        report['certificates'] = certificates
        atomic_json(args.output,report)
    atomic_json(args.output,report)
    diagnostic,certificates = search(p,left,right,auxiliary,matrix,margins,groups,energy,
        timeout=args.max_seconds,iterations=args.iterations,threads=args.threads,seed=args.seed,
        integer_seconds=args.integer_seconds,update=update,seed_coefficients=seed_coefficients)
    record.update(diagnostic)
    report.update(status=diagnostic['status'],certificates=certificates)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
