#!/usr/bin/env python3
"""Repair uncovered square fibers with two, or opt-in three, affine states.

Keep an exact partial separator Q and search Q+a*ell, with ell affine.
The a=0 branch preserves all old witnesses. The a=1 branch is constrained
on the entire cube. Only a fully integer-verified complete relation is SAT.
This fixed-partial-Q heuristic does not prove a uniform recurrence.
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

from scripts.complete_partial_square_certificate import recover_partial_square_separator
from scripts.polish_streaming_fixed_leaf import atomic_json, common_denominator_candidates
from scripts.polish_cached_modular_leaf import lifted_qubo_features
from scripts.probe_compact_square_radices import square_table
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.search_square_energy_descent import coverage_weights


def lift_affine_coefficients(base, width, affine, existing_auxiliary_bits=0):
    """Append a state without confusing auxiliary and original coefficient order."""
    auxiliary = existing_auxiliary_bits
    total = width+auxiliary
    if (auxiliary not in (0,1,2) or len(base) != total*(total+1)//2+1
        or len(affine) != total+1):
        raise ValueError('base and affine coefficient counts must match the original/auxiliary widths')
    original_count = width*(width+1)//2
    cross_end = original_count+width*auxiliary
    return (*base[:cross_end], *affine[:width],
            *base[cross_end:cross_end+auxiliary], affine[-1],
            *base[cross_end+auxiliary:-1], *affine[width:total], base[-1])


def fold_affine_coefficients(base, width, affine, existing_auxiliary_bits=0):
    """Fix the new state to one, retaining any old state and its cache order."""
    total = width+existing_auxiliary_bits
    # Validate shapes through the independently tested append operation.
    lift_affine_coefficients(base,width,affine,existing_auxiliary_bits)
    combined = np.asarray(base,dtype=float).copy()
    combined[:width] += affine[:width]
    auxiliary_start = width*(width+1)//2+width*existing_auxiliary_bits
    combined[auxiliary_start:auxiliary_start+existing_auxiliary_bits] += affine[width:total]
    combined[-1] += affine[-1]
    return combined


def recover_lifted_partial_square_separator(p,left,right,point):
    """Fully revalidate a compact partial point; appending has a separate guard."""
    auxiliary = int(point.get('auxiliary_bits',0))
    if auxiliary == 0:
        return recover_partial_square_separator(p,left,right,point)
    width = len(left)+len(right)
    if (auxiliary not in (1,2,3) or width > 15 or width+auxiliary > 18
        or point.get('original_variables',width) != width):
        raise ValueError('a collective audit requires <=15 originals and <=18 total with small states')
    _original_bits,_original_matrix,original_margins,original_groups = square_table(p,left,right)
    if any(not len(group) for group in original_groups):
        raise ValueError('radices omit part of the square relation')
    words = np.arange(1 << (width+auxiliary),dtype=np.uint64)
    bits = ((words[:,None] >> np.arange(width+auxiliary,dtype=np.uint64)) & 1).astype(np.int8)
    matrix = lifted_qubo_features(bits,width).astype(np.int8)
    margins = np.tile(original_margins,1 << auxiliary)
    groups = [np.concatenate([group+(block << width) for block in range(1 << auxiliary)])
              for group in original_groups]
    selected = point['selected_words']
    minima = point['fiber_minima']
    if len(selected) != p or len(minima) != p or any(not 0 <= word < len(words) for word in selected):
        raise ValueError('partial point witness dimensions are invalid')
    zero_rows = [word for word,minimum in zip(selected,minima) if abs(minimum) <= 1e-7]
    for candidate in common_denominator_candidates(point['continuous_coefficients'],
            matrix[zero_rows],denominator_limit=256,maximum=10000):
        if len(candidate) != matrix.shape[1]:
            continue
        energies = matrix @ np.asarray(candidate,dtype=np.int64)
        if np.all(energies >= margins):
            return bits,matrix,margins,groups,candidate,energies
    raise ValueError('no small exact integer lifted partial separator was recovered')


def verified_candidate(p,left,right,coefficients,auxiliary,method):
    trial = dict(status='sat',mode='square',modulus=p,target=-1,
                 left_basis=left,right_basis=right,auxiliary_bits=auxiliary,
                 coefficients=coefficients,max_abs_coefficient=max(map(abs,coefficients)),
                 nonzero_coefficients=sum(value != 0 for value in coefficients),
                 coefficient_l1=sum(map(abs,coefficients)),method=method)
    try:
        trial['verification'] = verified_streaming_entry(
            trial,allow_small_auxiliary=bool(auxiliary),maximum_auxiliary_bits=max(2,auxiliary))[2]
        return trial
    except ValueError:
        return None


def isolate_single_missing_fiber(p,left,right,bits,groups,base,energy,old_auxiliary):
    """One exact Hamming-isolation state; no coefficient solver is needed.

    At the chosen valid word v, c*(d_H(x,v)-1)=-c cancels Q(v)=c.
    Everywhere else this correction is nonnegative. The old-state branch
    preserves every previously covered fiber. This is not a uniform family.
    """
    width = len(left)+len(right)
    total = width+old_auxiliary
    missing = [index for index,group in enumerate(groups) if energy[group].min() > 0]
    if len(missing) != 1 or old_auxiliary not in (0,1,2) or total+1 > 18:
        raise ValueError('single-fiber isolation requires one missing fiber and <=18 total coordinates')
    index = missing[0]
    word = min(map(int,groups[index]),key=lambda value:(energy[value],
        abs(int(energy[value])*(value.bit_count()-1)),value))
    c = int(energy[word])
    affine = tuple(c*(-1 if word >> bit & 1 else 1) for bit in range(total))+(c*(word.bit_count()-1),)
    coefficients = lift_affine_coefficients(base,width,affine,old_auxiliary)
    certificate = verified_candidate(p,left,right,coefficients,old_auxiliary+1,
        'exact partial separator plus one deterministic Hamming-isolation state')
    if certificate is None:
        raise AssertionError('single-fiber isolation failed independent complete integer audit')
    selected = [int(group[np.argmin(energy[group])]) for group in groups]
    selected[index] = word | (1 << total)
    point = dict(original_variables=width,auxiliary_bits=old_auxiliary+1,
        continuous_coefficients=coefficients,selected_words=selected,
        fiber_minima=[0]*len(groups),approximately_zero_fibers=len(groups),
        full_cube_separated=True,exact_integer_partial=True)
    return certificate,point,dict(input_residue=index,word=word,energy=c)


def repair(p,left,right,point,*,timeout=30,iterations=200,threads=4,seed=0,maximum_auxiliary_bits=2):
    import gurobipy as gp
    started = time.monotonic()
    old_auxiliary = int(point.get('auxiliary_bits',0))
    if maximum_auxiliary_bits not in (2,3) or old_auxiliary+1 > maximum_auxiliary_bits:
        raise ValueError('collective repair exceeds its explicit small-state budget')
    bits,_matrix,margins,groups,base,base_energy = recover_lifted_partial_square_separator(p,left,right,point)
    width = len(left)+len(right)
    old_total = width+old_auxiliary
    new_auxiliary = old_auxiliary+1
    missing = [index for index,group in enumerate(groups) if base_energy[group].min() > 0]
    if not missing:
        certificate = verified_candidate(p,left,right,base,old_auxiliary,'already-complete-partial-square-audit')
        return certificate,{'status':'sat','scope':'already complete; no auxiliary introduced',
            'initial_covered_semantics':len(groups),'best_covered_semantics':len(groups),
            'seconds':0,'history':[]}
    if len(missing) == 1:
        certificate,completed,isolation = isolate_single_missing_fiber(
            p,left,right,bits,groups,base,base_energy,old_auxiliary)
        return certificate,dict(status='sat',scope='one deterministic exact isolation state; no coefficient search',
            old_auxiliary_bits=old_auxiliary,maximum_auxiliary_bits=new_auxiliary,
            input_basis=left,output_basis=right,best_lift_point=completed,
            initial_covered_semantics=len(groups)-1,best_covered_semantics=len(groups),
            isolation=isolation,seconds=time.monotonic()-started,history=[])
    affine_matrix = np.column_stack((bits,np.ones(len(bits),dtype=np.int8)))
    model = gp.Model('collective_affine_state_square_repair')
    model.Params.OutputFlag = 0
    model.Params.Threads = threads
    model.Params.Method = 1
    model.Params.SoftMemLimit = 3.0
    model.Params.FeasibilityTol = 1e-9
    beta = model.addMVar(old_total+1,lb=-gp.GRB.INFINITY)
    model.addMConstr(affine_matrix,beta,gp.GRB.GREATER_EQUAL,
                    (margins-base_energy).astype(float))
    selected = tuple(int(groups[index][np.argmin(base_energy[groups[index]])]) for index in missing)
    weights = np.ones(len(missing))
    rng = np.random.default_rng(seed)
    best_covered = len(groups)-len(missing)
    best_quality = None
    best_lift_point = None
    history = []
    certificate = None
    try:
        for iteration in range(iterations):
            remaining = timeout-(time.monotonic()-started)
            if remaining <= 0:
                break
            model.Params.TimeLimit = remaining
            model.setObjective((weights @ affine_matrix[list(selected)]) @ beta)
            model.optimize()
            if not model.SolCount:
                break
            values = np.asarray(beta.X)
            repaired_energy = base_energy + affine_matrix @ values
            if np.max(margins-repaired_energy) > 1e-7:
                break
            minima = np.asarray([repaired_energy[group].min() for group in groups])
            covered = len(groups)-len(missing)+sum(abs(minima[index]) <= 1e-7 for index in missing)
            best_covered = max(best_covered,int(covered))
            fiber_minima = np.minimum(minima,np.asarray([base_energy[group].min() for group in groups]))
            quality = (-int(covered),float(fiber_minima.sum()))
            if best_quality is None or quality < best_quality:
                best_quality = quality
                witnesses = [int(group[np.argmin(base_energy[group])])
                             if base_energy[group].min() <= minima[index] else
                             int(group[np.argmin(repaired_energy[group])]) | (1 << old_total)
                             for index,group in enumerate(groups)]
                best_lift_point = {'original_variables':width,'auxiliary_bits':new_auxiliary,
                    'continuous_coefficients':list(map(float,lift_affine_coefficients(base,width,values,old_auxiliary))),
                    'affine_state_coefficients':list(map(float,values)),
                    'selected_words':witnesses,'fiber_minima':list(map(float,fiber_minima)),
                    'approximately_zero_fibers':int(covered)}
            history.append({'iteration':iteration,'covered_semantics':int(covered),
                            'residual_energy':float(minima[missing].sum()),'solver_status':int(model.Status)})
            if covered == len(groups):
                # Prefer a complete fixed-new-state branch, retaining only old states.
                if np.max(np.abs(minima)) <= 1e-7:
                    combined = fold_affine_coefficients(base,width,values,old_auxiliary)
                    zero_rows = [int(group[np.argmin(repaired_energy[group])]) for group in groups]
                    for candidate in common_denominator_candidates(combined,_matrix[zero_rows],denominator_limit=256):
                        certificate = verified_candidate(p,left,right,candidate,old_auxiliary,
                            'partial-square-affine-linear-repair')
                        if certificate:
                            break
                if certificate is None:
                    words = np.arange(1 << (old_total+1),dtype=np.uint64)
                    lifted_bits = ((words[:,None] >> np.arange(old_total+1,dtype=np.uint64)) & 1).astype(np.int8)
                    lifted = lifted_qubo_features(lifted_bits,width).astype(np.int8)
                    zeros = [int(group[np.argmin(repaired_energy[group])]) | (1 << old_total)
                             if index in missing else int(group[np.argmin(base_energy[group])])
                             for index,group in enumerate(groups)]
                    combined = lift_affine_coefficients(base,width,values,old_auxiliary)
                    for candidate in common_denominator_candidates(combined,lifted[zeros],denominator_limit=256):
                        certificate = verified_candidate(p,left,right,candidate,new_auxiliary,
                            'exact partial separator plus collective affine state')
                        if certificate:
                            break
                if certificate:
                    break
            next_selected = tuple(int(groups[index][np.argmin(repaired_energy[groups[index]])]) for index in missing)
            weights = coverage_weights(minima[missing])
            if next_selected == selected:
                weights *= np.exp(rng.uniform(-3,3,len(missing)))
            selected = next_selected
    finally:
        model.dispose()
    return certificate,{'status':'sat' if certificate else 'unknown',
        'scope':'one appended affine state with fixed integer partial separator',
        'old_auxiliary_bits':old_auxiliary,'maximum_auxiliary_bits':new_auxiliary,
        'input_basis':left,'output_basis':right,'best_lift_point':best_lift_point,
        'initial_covered_semantics':len(groups)-len(missing),'best_covered_semantics':best_covered,
        'seconds':time.monotonic()-started,'history':history}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--seconds-per-point',type=float,default=30)
    parser.add_argument('--maximum-points',type=int,default=3)
    parser.add_argument('--iterations',type=int,default=200)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--maximum-auxiliary-bits',type=int,choices=(2,3),default=2)
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.seconds_per_point,args.maximum_points,args.threads,args.iterations) <= 0:
        parser.error('all finite budgets must be positive')
    source = json.loads(args.input.read_text())
    records = [(row,row.get('best_lift_point') or row.get('best_point')) for row in source['records']]
    records = sorted(((row,point) for row,point in records if point),
        key=lambda pair:-pair[1]['approximately_zero_fibers'])[:args.maximum_points]
    if not records:
        raise ValueError('source contains no retained partial point; no repair experiment ran')
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=source['modulus'],
                  status='running',exhaustive=False,records=[],certificates=[])
    for index,(row,point) in enumerate(records):
        certificate,diagnostic = repair(source['modulus'],row['input_basis'],row['output_basis'],
            point,timeout=args.seconds_per_point,threads=args.threads,seed=index,
            iterations=args.iterations,maximum_auxiliary_bits=args.maximum_auxiliary_bits)
        report['records'].append(diagnostic)
        if certificate:
            report['certificates'].append(certificate)
        atomic_json(args.output,report)
    report['status'] = 'finished_sample'
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
