#!/usr/bin/env python3
"""Free all coefficients in a nearly complete small-state square chart.

Search representatives in <=2, or opt-in four, uncovered fibers. Keep the covered chart
as a seed, not the old quadratic coefficients. Every continuous point needs
an integer recovery and a full independent audit before becoming a leaf.
"""
from __future__ import annotations

import argparse
import collections
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.probe_partial_square_affine_lift import recover_lifted_partial_square_separator,verified_candidate
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates
from scripts.probe_square_chart_exchanges import separated_lp,integer_chart


def missing_chart_domains(groups,energy,maximum_choices=8,zero_tolerance=0):
    if (maximum_choices < 1 or any(not len(group) for group in groups)
        or not np.isfinite(zero_tolerance) or zero_tolerance < 0):
        raise ValueError('positive choice limit and complete semantic groups required')
    selected = tuple(int(group[np.argmin(energy[group])]) for group in groups)
    missing = tuple(index for index,word in enumerate(selected) if energy[word] > zero_tolerance)
    domains = [tuple(sorted(map(int,groups[index]),key=lambda word:(energy[word],word.bit_count(),word))
                     [:maximum_choices]) for index in missing]
    return selected,missing,domains


def missing_domain_sampling_summary(groups,missing,domains,root_limit):
    """Distinguish all representatives from the actually queued root sample."""
    if root_limit < 1 or len(missing) != len(domains):
        raise ValueError('positive root limit and aligned missing domains required')
    all_count = int(np.prod([len(groups[index]) for index in missing]))
    candidate_count = int(np.prod([len(domain) for domain in domains]))
    sampled_count = min(candidate_count,root_limit)
    return dict(full_missing_representative_count=all_count,
        candidate_chart_count=candidate_count,sampled_root_chart_count=sampled_count,
        missing_domains_exhaustive=all(len(domain) == len(groups[index])
            for index,domain in zip(missing,domains)),
        root_chart_sampling_complete=sampled_count == candidate_count)


def real_partial_table(p,left,right,point):
    """Fully audit an LP seed without pretending it is an integer certificate."""
    from scripts.search_lifted_square_energy_descent import state_table
    auxiliary = int(point.get('auxiliary_bits',0))
    bits,matrix,margins,groups = state_table(p,left,right,auxiliary)
    values = np.asarray(point['continuous_coefficients'],dtype=float)
    raw = point['selected_words']
    if (values.shape != (matrix.shape[1],) or not np.all(np.isfinite(values)) or
        len(raw) != p or any(int(word) != word for word in raw)):
        raise ValueError('finite real partial coefficients and semantic witnesses required')
    if any(int(word) not in group for word,group in zip(raw,groups)):
        raise ValueError('partial real witnesses must belong to their semantic fibers')
    energy = matrix @ values
    if np.max(margins-energy) > 1e-7:
        raise ValueError('partial real point failed complete-cube separation')
    return bits,matrix,margins,groups,None,energy


def covered_witness_alternatives(group, selected, energy, limit=8,zero_tolerance=0):
    """Sample both old zeros and positive-energy representatives of a fiber.

    Restricting to the old zeros would silently preserve the old chart family.
    These are search priorities, never a completeness or infeasibility claim.
    """
    if limit < 1 or zero_tolerance < 0 or not np.isfinite(zero_tolerance):
        raise ValueError('a positive replacement limit is required')
    alternatives = sorted((int(word) for word in group if int(word) != selected),
        key=lambda word:(energy[word],(word^selected).bit_count(),word))
    zeros = [word for word in alternatives if abs(energy[word]) <= zero_tolerance]
    positive = [word for word in alternatives if energy[word] > zero_tolerance]
    zero_count = min(len(zeros),max(1,limit//2)) if positive else limit
    chosen = zeros[:zero_count]+positive[:limit-zero_count]
    chosen += [word for word in alternatives if word not in chosen][:limit-len(chosen)]
    return tuple(chosen)


def blocking_covered_fibers(dual_values, excluded, limit=6):
    """Rank only covered zero equations actually used by an LP Farkas ray."""
    excluded = set(excluded)
    return tuple(index for index,value in sorted(enumerate(dual_values),
        key=lambda pair:(-abs(pair[1]),pair[0]))
        if index not in excluded and np.isfinite(value) and abs(value) > 1e-9)[:limit]


def main():
    import gurobipy as gp
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--max-seconds',type=float,default=120)
    parser.add_argument('--lp-seconds',type=float,default=1.5)
    parser.add_argument('--maximum-choices',type=int,default=8)
    parser.add_argument('--maximum-charts',type=int,default=64)
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--covered-exchange-depth',type=int,choices=(0,1,2),default=0,
                        help='Farkas-guided changes to covered witnesses; zero preserves the original lane')
    parser.add_argument('--blocker-limit',type=int,default=6)
    parser.add_argument('--covered-choices',type=int,default=8)
    parser.add_argument('--root-charts',type=int,default=64,
                        help='maximum sampled missing-fiber root charts before covered exchanges')
    parser.add_argument('--maximum-missing-fibers',type=int,choices=(2,4),default=2,
                        help='explicit opt-in for a four-fiber targeted completion')
    parser.add_argument('--real-point-seed',action='store_true',
                        help='revalidate a real partial point without requiring an integer partial seed')
    parser.add_argument('--integer-seconds',type=float,default=0,
                        help='optional fixed-chart integer coefficient-neighborhood polishing')
    parser.add_argument('--output',type=Path,required=True)
    args = parser.parse_args()
    if min(args.max_seconds,args.lp_seconds,args.maximum_choices,args.maximum_charts,args.threads,
           args.blocker_limit,args.covered_choices,args.root_charts) <= 0:
        parser.error('all finite budgets must be positive')
    if args.integer_seconds < 0 or not np.isfinite(args.integer_seconds):
        parser.error('integer recovery budget must be finite and nonnegative')
    source = json.loads(args.input.read_text())
    rows = [(row,row.get('best_lift_point') or row.get('best_point')) for row in source['records']]
    rows = [(row,point) for row,point in rows if point]
    if not rows:
        raise ValueError('a retained fully separated partial point is required')
    row,point = min(rows,key=lambda pair:-pair[1]['approximately_zero_fibers'])
    started = time.monotonic()
    deadline = started+args.max_seconds
    left,right,p = row['input_basis'],row['output_basis'],source['modulus']
    auxiliary = int(point.get('auxiliary_bits',0))
    _bits,matrix,margins,groups,base,energy = (real_partial_table(p,left,right,point)
        if args.real_point_seed else recover_lifted_partial_square_separator(p,left,right,point))
    tolerance = 1e-7 if args.real_point_seed else 0
    selected,missing,domains = missing_chart_domains(groups,energy,args.maximum_choices,tolerance)
    if len(missing) > args.maximum_missing_fibers:
        raise ValueError(f'this targeted completion supports <={args.maximum_missing_fibers} missing fibers, found {len(missing)}')
    report = dict(format='cryptoqubo.compact-square-probe.v1',modulus=p,status='running',exhaustive=False,
                  scope=('Farkas-guided sampled covered-witness exchanges and uncovered representatives; all coefficients free'
                         if args.covered_exchange_depth else
                         'fixed covered chart, sampled uncovered representatives, all coefficients free'),
                  input_basis=left,output_basis=right,auxiliary_bits=auxiliary,
                  initial_covered_semantics=p-len(missing),missing_input_residues=missing,
                  candidate_chart_count=int(np.prod([len(domain) for domain in domains])),
                  covered_exchange_depth=args.covered_exchange_depth,
                  integer_partial_seed=not args.real_point_seed,coefficient_cap=10000,
                  records=[],certificates=[])
    report.update(missing_domain_sampling_summary(groups,missing,domains,args.root_charts))
    atomic_json(args.output,report)
    if not missing:
        candidates = ((base,) if base is not None else common_denominator_candidates(
            point['continuous_coefficients'],matrix[list(selected)],denominator_limit=256,maximum=10000))
        for candidate in candidates:
            certificate = verified_candidate(p,left,right,candidate,auxiliary,'already complete partial chart with exact integer recovery')
            if certificate:
                report['certificates'].append(certificate)
                break
    else:
        with gp.Model('targeted_partial_square_chart_completion') as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = args.threads
            model.Params.Method = 1
            model.Params.LPWarmStart = 2
            model.Params.SoftMemLimit = 3.0
            model.Params.FeasibilityTol = 1e-9
            if args.covered_exchange_depth:
                model.Params.InfUnbdInfo = 1
                model.Params.DualReductions = 0
            q = model.addMVar(matrix.shape[1],lb=-10000,ub=10000)
            maximum = model.addVar(lb=0,ub=10000)
            model.addConstr(q <= maximum)
            model.addConstr(q >= -maximum)
            model.setObjective(maximum,gp.GRB.MINIMIZE)
            active = set(map(int,np.flatnonzero(np.abs(energy) <= tolerance)))
            invalid = np.flatnonzero(margins == 1)
            active.update(map(int,invalid[np.argsort(energy[invalid])[:64]]))
            active.update(map(int,np.linspace(0,len(matrix)-1,min(2048,len(matrix)))))
            initial = sorted(active)
            model.addMConstr(matrix[initial].astype(float),q,gp.GRB.GREATER_EQUAL,margins[initial].astype(float))
            equations = [model.addConstr(matrix[word].astype(float) @ q == 0) for word in selected]
            queue = collections.deque((tuple(choices),(),0)
                for choices in itertools.islice(itertools.product(*domains),args.root_charts))
            previous = list(selected)
            seen = set()
            while queue:
                if len(report['records']) >= args.maximum_charts or time.monotonic() >= deadline:
                    break
                choices,covered_changes,depth = queue.popleft()
                changed = list(selected)
                for group,word in zip(missing,choices):
                    changed[group] = word
                for group,word in covered_changes:
                    changed[group] = word
                key = tuple(changed)
                if key in seen:
                    continue
                seen.add(key)
                for group,(before,word) in enumerate(zip(previous,changed)):
                    if before != word:
                        model.remove(equations[group])
                        equations[group] = model.addConstr(matrix[word].astype(float) @ q == 0)
                previous = changed
                record = dict(missing_words=choices,covered_changes=covered_changes,exchange_depth=depth)
                record.update(separated_lp(model,q,matrix,margins,active,
                    min(deadline,time.monotonic()+args.lp_seconds)))
                if record.get('lp_status') == gp.GRB.INFEASIBLE and depth < args.covered_exchange_depth:
                    try:
                        duals = [float(equation.FarkasDual) for equation in equations]
                    except gp.GurobiError:
                        duals = []
                    blockers = blocking_covered_fibers(duals,
                        (*missing,*(group for group,_word in covered_changes)),args.blocker_limit)
                    record['blocking_covered_fibers'] = blockers
                    children = []
                    for group in blockers:
                        for word in covered_witness_alternatives(groups[group],selected[group],energy,args.covered_choices,tolerance):
                            changes = tuple(sorted((*covered_changes,(group,word))))
                            children.append((choices,changes,depth+1))
                    # Explore a root's guided repairs before moving to another root.
                    queue.extendleft(reversed(children))
                if record.get('full_cube_feasible'):
                    values = np.asarray(q.X)
                    if np.max(np.abs(matrix[changed] @ values)) <= 1e-6:
                        record['continuous_maximum'] = float(np.max(np.abs(values)))
                        record['continuous_coefficients'] = values.tolist()
                        for candidate in common_denominator_candidates(values,matrix[changed],
                                denominator_limit=256,maximum=10000):
                            certificate = verified_candidate(p,left,right,candidate,auxiliary,
                                'targeted missing-fiber chart completion with all coefficients free')
                            if certificate:
                                report['certificates'].append(certificate)
                                record['status'] = 'sat'
                                break
                            if time.monotonic() >= deadline:
                                break
                        if args.integer_seconds > 0:
                            for scale,radius in ((1,1),(1.5,1),(1.5,2),(2,1),(2,2)):
                                if time.monotonic() >= deadline:
                                    break
                                cap = int(np.ceil(scale*np.max(np.abs(values))))+radius
                                incumbent_cap = min((c['max_abs_coefficient'] for c in report['certificates']),default=10000)
                                cap = min(cap,incumbent_cap-1)
                                try:
                                    coefficients,status,integer_rows = integer_chart(matrix,margins,changed,scale*values,
                                        cap,min(args.integer_seconds,deadline-time.monotonic()),args.threads,
                                        active,coefficient_radius=radius)
                                except ValueError:
                                    continue
                                new_rows = list(integer_rows-active)
                                if new_rows:
                                    model.addMConstr(matrix[new_rows].astype(float),q,gp.GRB.GREATER_EQUAL,
                                        margins[new_rows].astype(float))
                                    active.update(new_rows)
                                record.setdefault('integer_neighborhoods',[]).append(dict(scale=scale,radius=radius,status=status,cap=cap))
                                if coefficients is not None:
                                    certificate = verified_candidate(p,left,right,coefficients,auxiliary,
                                        'free-coefficient square chart plus small LP-centered integer neighborhood')
                                    if certificate:
                                        report['certificates'].append(certificate)
                                        record['status'] = 'sat'
                                        break
                report['records'].append(record)
                atomic_json(args.output,report)
                if report['certificates']:
                    break
    report.update(status='sat' if report['certificates'] else 'unknown',seconds=time.monotonic()-started)
    report['charts_checked'] = len(report['records'])
    report['search_complete_within_sample'] = not queue if missing else True
    atomic_json(args.output,report)


if __name__ == '__main__':
    main()
