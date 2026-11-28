#!/usr/bin/env python3
"""One-shot joint representative/coefficient feasibility for a fixed radix.

All Boolean-cube inequalities are present from the start. Native indicator
selectors choose a zero per semantic fiber while coefficients stay REAL.
Only subsequently recovered, independently checked integer formulas are SAT
catalog certificates. A finite coefficient box makes UNSAT scope explicit.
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
from scripts.probe_affine_product_state_lift import source_point,zero_interface_gauge
from scripts.search_lifted_square_energy_descent import state_table,verified_leaf_candidate
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.probe_square_chart_exchanges import integer_chart
from scripts.probe_balanced_prime_power_leaves import zero_field_equalities


def negation_representative_groups(p,left,right,bits,groups):
    """Choose one of each +/- semantic pair when all-bit complement is valid.

    This reduction is used ONLY with zero Ising fields and zero decoder sums.
    The omitted group is obtained by complementing originals AND state bits.
    """
    if sum(left) % p or sum(right) % p:
        raise ValueError('negation reduction requires zero-sum residue decoders')
    width = len(left)
    by_x = {int(bits[int(group[0]),:width] @ np.asarray(left,dtype=np.int64)) % p:group
            for group in groups}
    if len(by_x) != len(groups) or any((-x) % p not in by_x for x in by_x):
        raise ValueError('semantic groups do not form complete negation pairs')
    mask = (1 << bits.shape[1])-1
    for x,group in by_x.items():
        if not np.array_equal(np.sort(group ^ mask),np.sort(by_x[(-x) % p])):
            raise ValueError('all-bit complement failed the complete group census')
    return [group for x,group in sorted(by_x.items()) if x <= (-x) % p]


def real_incumbent_diagnostics(matrix,margins,groups,values,selected,fields=None):
    """Keep numerical failures auditable; these numbers never certify SAT."""
    values = np.asarray(values,dtype=float)
    energy = matrix @ values
    residual = energy-np.asarray(margins)
    minima = np.asarray([energy[group].min() for group in groups])
    return dict(max_abs_coefficient=float(np.max(np.abs(values))),
        worst_cube_margin_residual=float(residual.min()),
        violated_cube_rows=int(np.count_nonzero(residual < -1e-6)),
        max_selected_zero_residual=float(np.max(np.abs(energy[list(selected)]))),
        max_fiber_zero_residual=float(np.max(np.abs(minima))),
        approximately_zero_fibers=int(np.count_nonzero(np.abs(minima) <= 1e-6)),
        field_residual=0.0 if fields is None else float(np.max(np.abs(fields @ values))),
        fiber_minima=minima.tolist())


def complement_cube_rows(margins):
    """Half the cube is sufficient ONLY with enforced zero Ising fields.

    This checks that the target inequality is invariant under all-bit
    complement. The polynomial invariance comes from the model's separate
    field equalities; callers must enforce them, not just this census.
    """
    margins = np.asarray(margins)
    size = len(margins)
    if size < 2 or size & (size-1) or margins.ndim != 1 or not np.array_equal(margins,margins[::-1]):
        raise ValueError('complement cube reduction requires a symmetric power-of-two margin table')
    return np.arange(size//2,dtype=np.int64)


def joint_probe(payload,*,seconds=90,threads=4,coefficient_box=10000,auxiliary=0,zero_field=False,
                strict_numerics=True):
    import gurobipy as gp
    started = time.monotonic()
    deadline = started+seconds
    p,target,left,right,lo,ro,source_q = source_point(payload)
    original = len(left)+len(right)
    if p > 128 or original > 16 or auxiliary not in (0,1,2) or original+auxiliary > 18:
        raise ValueError('dense joint probe requires modulus <=128, <=16 originals and <=18 total')
    _bits,old_matrix,margins,_groups = state_table(p,left,right,0,'product',target,
        left_offset=lo,right_offset=ro)
    old_q = np.asarray(source_q,dtype=float)
    if (not np.all(np.isfinite(old_q)) or np.max(np.abs(old_q)) > 10**6
        or np.any(old_matrix @ old_q < margins-1e-7)):
        raise ValueError('priority source failed full-cube real separation')
    left,right,gauged,mask = zero_interface_gauge(p,left,right,lo,ro,source_q)
    bits,matrix,margins,groups = state_table(p,left,right,auxiliary,'product',target)
    padded = np.asarray([*gauged[:-1],*([0]*(matrix.shape[1]-len(gauged))),gauged[-1]],dtype=float)
    fields = zero_field_equalities(original+auxiliary,original) if zero_field else None
    joint_groups = negation_representative_groups(p,left,right,bits,groups) if zero_field else groups
    cube_rows = complement_cube_rows(margins) if fields is not None else np.arange(len(matrix),dtype=np.int64)
    report = dict(format='cryptoqubo.compact-square-probe.v1',mode='product',modulus=p,target=target,
        status='unknown',exhaustive=False,certificates=[],records=[],
        scope='all representative charts at fixed radices, real coefficients in a finite box',
        continuous_coefficient_box=coefficient_box,source_complement_mask=mask,
        all_cube_constraints=int(len(matrix)),semantic_fibers=len(groups),
        modeled_cube_constraints=len(cube_rows),complement_cube_reduced=fields is not None,
        witness_selector_count=sum(map(len,joint_groups)),selected_semantic_fibers=len(joint_groups),
        zero_field_restricted=zero_field,auxiliary_bits=auxiliary,strict_numerics=strict_numerics)
    point = None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0)
        env.start()
        with gp.Model('joint_product_representative_feasibility',env=env) as model:
            model.Params.Threads = threads
            model.Params.SoftMemLimit = 3
            model.Params.FeasibilityTol = 1e-9
            if strict_numerics:
                model.Params.IntFeasTol = 1e-9
                model.Params.IntegralityFocus = 1
                model.Params.NumericFocus = 2
            model.Params.TimeLimit = max(.1,seconds-25)
            q = model.addMVar(matrix.shape[1],lb=-coefficient_box,ub=coefficient_box)
            q.Start = np.clip(padded,-coefficient_box,coefficient_box)
            model.addMConstr(matrix[cube_rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[cube_rows].astype(float))
            if fields is not None:
                model.addMConstr(fields.astype(float),q,gp.GRB.EQUAL,np.zeros(len(fields)))
            seed_energy = matrix @ padded
            selections = []
            for index,group in enumerate(joint_groups):
                selectors = model.addVars(len(group),vtype=gp.GRB.BINARY,name=f'w{index}')
                model.addConstr(gp.quicksum(selectors.values()) == 1)
                preferred = int(np.argmin(seed_energy[group]))
                for local,word in enumerate(group):
                    model.addGenConstrIndicator(selectors[local],True,
                        matrix[int(word)].astype(float) @ q == 0)
                    selectors[local].Start = int(local == preferred)
                selections.append(selectors)
            model.setObjective(0)
            model.optimize()
            report['joint_status'] = int(model.Status)
            report['joint_seconds'] = time.monotonic()-started
            if model.Status == gp.GRB.MEM_LIMIT:
                report['stop_reason'] = 'solver_soft_memory_limit'
            elif model.Status == gp.GRB.TIME_LIMIT:
                report['stop_reason'] = 'solver_time_limit'
            if model.SolCount:
                values = np.asarray(q.X)
                energy = matrix @ values
                selector_values = np.asarray([selectors[i].X for group,selectors in zip(joint_groups,selections)
                                             for i in range(len(group))])
                report['max_selector_integrality_residual'] = float(np.max(
                    np.abs(selector_values-np.rint(selector_values))))
                report['selected_selector_values'] = [float(max(selectors[i].X for i in range(len(group))))
                                                      for group,selectors in zip(joint_groups,selections)]
                selected = tuple(int(group[np.argmax([selectors[i].X for i in range(len(group))])])
                                 for group,selectors in zip(joint_groups,selections))
                diagnostics = real_incumbent_diagnostics(matrix,margins,groups,values,selected,fields)
                report['joint_incumbent_diagnostics'] = diagnostics
                # Retain even rejected candidates, and try an ordinary LP with
                # their selected chart. Indicator tolerance is not a proof of
                # feasibility OR infeasibility of that chart.
                report['unverified_joint_point'] = dict(continuous_coefficients=values.tolist(),
                    selected_words=selected)
                point = values,selected
            elif model.Status == gp.GRB.INFEASIBLE:
                report['status'] = 'fixed_radix_real_box_infeasible'
                return report
        if point is None:
            return report
        values,selected = point
        # Polish the discovered zero chart only AFTER real joint feasibility.
        with gp.Model('joint_product_fixed_chart_norm',env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = threads
            model.Params.SoftMemLimit = 3
            model.Params.FeasibilityTol = 1e-9
            model.Params.TimeLimit = min(10,max(.1,deadline-time.monotonic()-12))
            q = model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            norm = model.addVar(lb=0)
            model.addConstr(q <= norm)
            model.addConstr(q >= -norm)
            model.addMConstr(matrix[cube_rows].astype(float),q,gp.GRB.GREATER_EQUAL,margins[cube_rows].astype(float))
            model.addMConstr(matrix[list(selected)].astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
            if fields is not None:
                model.addMConstr(fields.astype(float),q,gp.GRB.EQUAL,np.zeros(len(fields)))
            model.setObjective(norm)
            model.optimize()
            report['norm_status'] = int(model.Status)
            if model.SolCount:
                values = np.asarray(q.X)
    energy = matrix @ values
    selected_all = tuple(int(group[np.argmin(energy[group])]) for group in groups)
    if np.any(energy < margins-1e-6) or any(abs(float(energy[group].min())) > 1e-6 for group in groups):
        report['status'] = 'numerical_norm_incumbent_rejected'
        report['norm_incumbent_diagnostics'] = real_incumbent_diagnostics(
            matrix,margins,groups,values,selected,fields)
        report['seconds'] = time.monotonic()-started
        return report
    record = dict(input_basis=left,output_basis=right,auxiliary_bits=auxiliary,
        best_lift_point=dict(original_variables=original,auxiliary_bits=auxiliary,
            continuous_coefficients=values.tolist(),selected_words=selected_all,
            fiber_minima=[float(energy[group].min()) for group in groups],
            approximately_zero_fibers=len(groups),full_cube_separated=True))
    report['records'].append(record)
    equalities = matrix[list(selected)] if fields is None else np.vstack((matrix[list(selected)],fields))
    for candidate in common_denominator_candidates(values,equalities,
            denominator_limit=1024,maximum=1000000):
        certificate = verified_leaf_candidate(p,left,right,candidate,auxiliary,
            'joint real representative feasibility followed by exact integer recovery','product',target)
        if certificate:
            report.update(status='sat',certificates=[certificate])
            break
        if time.monotonic() >= deadline:
            break
    # A large exact denominator is a certificate, not a reason to skip a
    # cheap low-height integer-neighborhood attempt around the real optimum.
    for scale,radius in ((1,1),(1.5,1),(2,2)):
        remaining = deadline-time.monotonic()
        if remaining <= 0:
            break
        cap = min(10000,int(np.ceil(scale*np.max(np.abs(values))))+radius)
        coefficients,_status,_rows = integer_chart(matrix,margins,selected,scale*values,
            cap,min(8,remaining),threads,set(selected),coefficient_radius=radius,extra_equalities=fields)
        if coefficients is not None:
            certificate = verified_leaf_candidate(p,left,right,coefficients,auxiliary,
                'joint real representative feasibility with bounded integer neighborhood recovery','product',target)
            if certificate:
                report['certificates'].append(certificate)
                report['status'] = 'sat'
                break
    if not report['certificates']:
        report['status'] = 'real_complete_integer_recovery_unknown'
    report['seconds'] = time.monotonic()-started
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--max-seconds',type=float,default=90)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--coefficient-box',type=int,default=10000)
    parser.add_argument('--auxiliary-bits',type=int,choices=(0,1,2),default=0)
    parser.add_argument('--zero-field',action='store_true',help='zero Ising fields and verified +/- semantic-pair reduction')
    parser.add_argument('--strict-numerics',action='store_true',default=True,
                        help='tighter indicator integrality tolerance and numeric focus (default)')
    parser.add_argument('--relaxed-numerics-for-audit',action='store_false',dest='strict_numerics',
                        help='diagnostic reproduction only; every incumbent still receives an independent audit')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if args.max_seconds <= 25 or not np.isfinite(args.max_seconds) or args.threads < 1 or not 1 <= args.coefficient_box <= 10000:
        parser.error('finite wall budget >25 seconds, positive threads and coefficient box <=10000 required')
    report = joint_probe(json.loads(args.input.read_text()),seconds=args.max_seconds,
        threads=args.threads,coefficient_box=args.coefficient_box,auxiliary=args.auxiliary_bits,
        zero_field=args.zero_field,strict_numerics=args.strict_numerics)
    report['source'] = str(args.input)
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
