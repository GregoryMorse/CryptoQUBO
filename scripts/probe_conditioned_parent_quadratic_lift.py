#!/usr/bin/env python3
"""Test arbitrary quadratic extension on a verified parent's exact zero fiber.

Singleton semantic fibers force zeros. Their LP relaxation is a necessary
condition for ANY extension on this fixed inherited chart. A negative result
is called exact only after recovering and checking an integer Farkas ray.
It is never a global radix or auxiliary-count lower bound.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.synthesize_conditioned_balanced_cell_lift import prepare_conditioned_lift
from scripts.synthesize_grouped_relation_cells import coefficients_for_cell
from scripts.polish_streaming_fixed_leaf import (
    atomic_json,features,common_denominator_candidates,side_residues,thresholds)
from scripts.search_lifted_square_energy_descent import verified_leaf_candidate


def forced_zero_rows(valid,groups):
    rows = np.flatnonzero(valid)
    return np.asarray(sorted(int(rows[group[0]]) for group in groups.values() if len(group) == 1),
                      dtype=np.int64)


def verify_integer_farkas(matrix,rhs,inequality_count,weights):
    """GE inequalities use nonpositive multipliers; equalities are free."""
    weights = tuple(map(int,weights))
    if len(weights) != len(matrix) or any(w > 0 for w in weights[:inequality_count]):
        return False
    combined = [sum(w*int(row[column]) for w,row in zip(weights,matrix) if w)
                for column in range(matrix.shape[1])]
    bound = sum(w*int(b) for w,b in zip(weights,rhs))
    return not any(combined) and bound < 0


def recover_integer_farkas(matrix,rhs,inequality_count,ray):
    ray = np.array(ray,dtype=float,copy=True)
    norm = np.max(np.abs(ray),initial=0)
    if not np.isfinite(norm) or norm <= 0:
        return None
    ray /= norm
    candidates = []
    for denominator in range(1,4097):
        candidate = np.rint(ray*denominator).astype(np.int64)
        if (np.any(candidate[:inequality_count] > 0) or not np.any(candidate)
            or np.any(candidate @ matrix) or int(candidate @ rhs) >= 0):
            continue
        candidates.append(tuple(map(int,candidate)))
        break
    if not candidates:
        for limit in (128,1024,65536,1000000):
            rationals = [Fraction(float(v)).limit_denominator(limit) for v in ray]
            scale = math.lcm(*(v.denominator for v in rationals))
            if scale.bit_length() > 512:
                continue
            candidate = tuple(v.numerator*(scale//v.denominator) for v in rationals)
            if verify_integer_farkas(matrix,rhs,inequality_count,candidate):
                candidates.append(candidate)
                break
    if not candidates:
        return None
    divisor = math.gcd(*candidates[0])
    weights = tuple(w//divisor for w in candidates[0])
    if not verify_integer_farkas(matrix,rhs,inequality_count,weights):
        raise AssertionError('recovered Farkas ray failed independent integer verification')
    return dict(weights=[[i,w] for i,w in enumerate(weights) if w],
                exact_right_hand_sum=sum(w*int(b) for w,b in zip(weights,rhs)),
                every_coefficient_annihilated_exactly=True,
                greater_equal_multipliers_nonpositive=True,
                method='integer Farkas contradiction with free quadratic coefficients')


def reconstruct_circuit_farkas(matrix,rhs,inequality_count,ray):
    """Exact small-support kernel repair, not a rounded floating certificate.

    A simplex circuit can have a denominator far beyond the rounding window.
    Reconstruct its rational nullspace from the integer rows themselves. For
    higher nullity, fitting the ray only proposes a vector; integer signs,
    every annihilation equation and the negative RHS still gate acceptance.
    """
    from fractions import Fraction
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import QQ
    matrix = np.asarray(matrix,dtype=np.int64)
    ray = np.asarray(ray,dtype=float)
    if (len(matrix) > 225 or matrix.shape[1] > 211 or ray.shape != (len(matrix),)
        or not np.all(np.isfinite(ray)) or not len(matrix)):
        return None
    scale = np.max(np.abs(ray),initial=0)
    if not scale or np.max(np.abs((ray/scale) @ matrix),initial=0) > 1e-6:
        return None
    basis = DomainMatrix.from_Matrix(sp.Matrix(matrix.T.tolist())).convert_to(QQ).nullspace(
        divide_last=True).to_Matrix()
    if not 1 <= basis.rows <= 8:
        return None
    rows = []
    for row in basis.tolist():
        height = max(map(abs,row))
        rows.append([v/height for v in row])
    proposals = []
    if len(rows) == 1:
        proposals = [rows[0],[-v for v in rows[0]]]
    else:
        floating = np.asarray([[float(v) for v in row] for row in rows])
        fit = np.linalg.lstsq(floating.T,ray/scale,rcond=None)[0]
        for limit in (16,128,1024,65536):
            weights = [Fraction(float(v)).limit_denominator(limit) for v in fit]
            proposals.append([sum(sp.Rational(w.numerator,w.denominator)*row[j]
                for w,row in zip(weights,rows)) for j in range(len(matrix))])
    for proposal in proposals:
        denominator = math.lcm(*[int(sp.denom(v)) for v in proposal])
        integers = tuple(int(v*denominator) for v in proposal)
        divisor = math.gcd(*integers)
        if not divisor:
            continue
        integers = tuple(v//divisor for v in integers)
        if verify_integer_farkas(matrix,rhs,inequality_count,integers):
            return dict(weights=[[i,w] for i,w in enumerate(integers) if w],
                exact_right_hand_sum=sum(w*int(b) for w,b in zip(integers,rhs)),
                every_coefficient_annihilated_exactly=True,
                greater_equal_multipliers_nonpositive=True,
                exact_kernel_dimension=basis.rows,
                method='exact integer-row circuit-kernel reconstruction of a floating Farkas support')
    return None


def minimum_parent_multiplier(parent_q,child_q,basis,p):
    """Exact streaming bound: P>=1 outside its zero fiber, P=0 inside."""
    width = 2*len(basis)
    if width > 20 or max(map(abs,(*parent_q,*child_q))) > 10**6:
        raise ValueError('unsafe streaming lift dimensions or coefficients')
    values = side_residues(basis,p)
    multiplier = 0
    for start in range(0,1 << width,4096):
        words = np.arange(start,min(start+4096,1 << width),dtype=np.uint64)
        _,matrix = features(words,width)
        parent = matrix @ np.asarray(parent_q,dtype=np.int64)
        child = matrix @ np.asarray(child_q,dtype=np.int64)
        needed = thresholds(words,values,values,len(basis),p,1)-child
        if np.any(parent < 0) or np.any(needed[parent == 0] > 0):
            raise ValueError('conditional certificate or nonnegative parent assumption failed')
        positive = parent > 0
        if np.any(positive):
            multiplier = max(multiplier,int(np.max(
                (needed[positive]+parent[positive]-1)//parent[positive])))
    return multiplier


def probe(payload,base,exponent,seconds=15,drop_parent_cells=()):
    import gurobipy as gp
    started = time.monotonic()
    p,basis,terms,words,valid,_masks,groups,metadata = prepare_conditioned_lift(
        payload,base,exponent,drop_parent_cells,allow_quadratic_parent=True)
    _,matrix = features(words,2*len(basis))
    forced = forced_zero_rows(valid,groups)
    constraints = np.concatenate((matrix,matrix[forced]))
    rhs = np.concatenate(((~valid).astype(np.int64),np.zeros(len(forced),dtype=np.int64)))
    report = dict(format='cryptoqubo.compact-square-probe.v1',status='unknown',mode='product',
        modulus=p,target=1,auxiliary_bits=0,certificates=[],conditioned_parent_domain=metadata,
        scope='fixed balanced radix and complete zero fiber of this verified inherited chart',
        quadratic_coefficients=len(matrix[0]),forced_singleton_zero_rows=forced.tolist(),
        singleton_semantic_groups=len(forced),uniform_recurrence_proved=False)
    if metadata['missing_semantics']:
        report['status'] = 'restricted_parent_chart_lost_semantics'
        return report
    model = gp.Model('conditional_parent_quadratic_relaxation')
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.SoftMemLimit = 3.0
    model.Params.Method = 1
    model.Params.FeasibilityTol = 1e-9
    model.Params.InfUnbdInfo = 1
    model.Params.DualReductions = 0
    model.Params.TimeLimit = seconds
    q = model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
    inequalities = model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,rhs[:len(words)])
    equalities = model.addMConstr(matrix[forced].astype(float),q,gp.GRB.EQUAL,rhs[len(words):])
    model.setObjective(0)
    model.optimize()
    report.update(solver_status=int(model.Status),lp_seconds=time.monotonic()-started)
    if model.Status == gp.GRB.INFEASIBLE:
        ray = np.concatenate((inequalities.FarkasDual,equalities.FarkasDual))
        proof = recover_integer_farkas(constraints,rhs,len(words),ray)
        report.update(status='exact_inherited_chart_quadratic_infeasible' if proof else
                      'solver_reported_inherited_chart_relaxation_infeasible',farkas_certificate=proof,
                      constraint_boolean_words=[int(w) for w in words]+[int(words[i]) for i in forced])
    elif model.SolCount:
        values = q.X
        energy = matrix @ values
        compact_rows = np.flatnonzero(valid)
        covered = int(sum(np.min(energy[compact_rows[group]]) <= 1e-7 for group in groups.values()))
        report.update(status='conditional_relaxation_feasible',covered_semantics_at_lp_point=covered,
                      required_semantics=len(groups),floating_minimum_residual=float(np.min(energy-rhs[:len(words)])))
        if covered == len(groups):
            selected = [int(compact_rows[group[np.argmin(energy[compact_rows[group]])]])
                        for group in map(np.asarray,groups.values())]
            for integers in common_denominator_candidates(values,matrix[selected],maximum=10**6,
                                                          denominator_limit=256):
                exact = matrix @ np.asarray(integers,dtype=np.int64)
                if np.any(exact < rhs[:len(words)]) or any(np.min(exact[compact_rows[group]]) != 0
                                                         for group in groups.values()):
                    continue
                parent_q = np.asarray(metadata['inherited_parent_coefficients'],dtype=np.int64)
                multiplier = minimum_parent_multiplier(parent_q,integers,basis,p)
                combined = parent_q*multiplier+np.asarray(integers,dtype=np.int64)
                certificate = verified_leaf_candidate(p,basis,basis,tuple(map(int,combined)),0,
                    'conditional free-quadratic LP plus verified nonnegative parent lift','product',1)
                if certificate is not None:
                    certificate.update(parent_multiplier=multiplier,conditional_quadratic=integers,
                                       conditional_parent_modulus=metadata['parent_modulus'])
                    report.update(status='sat',certificates=[certificate])
                    break
    model.dispose()
    report['seconds'] = time.monotonic()-started
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent',type=Path,required=True)
    parser.add_argument('--base',type=int,default=3)
    parser.add_argument('--exponent',type=int,default=5)
    parser.add_argument('--max-seconds',type=float,default=15)
    parser.add_argument('--drop-parent-cell',type=int,action='append',default=[])
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if not 0 < args.max_seconds <= 60:
        parser.error('LP diagnostic requires a finite wall budget <=60 seconds')
    result = probe(json.loads(args.parent.read_text()),args.base,args.exponent,args.max_seconds,
                   args.drop_parent_cell)
    result['source'] = str(args.parent)
    atomic_json(args.output,result)


if __name__ == '__main__':
    main()
