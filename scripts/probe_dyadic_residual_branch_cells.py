#!/usr/bin/env python3
"""Localize the free-parent residual and test small, composable branch cells.

Branch SAT is not full-leaf SAT: selecting between quadratic branch energies
can introduce cubic terms.  A complete joined quadratic separator is required
before a result can enter any modular catalog.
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
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json, features
from scripts.search_free_parent_semantic_cell import (
    dyadic_case, energy_grid, force_only_semantically_implied_majorities,
)
from scripts.search_functional_two_state_parity import geometry, solve_rows, check_rows
from sat_qubo.dyadic_terminal_fold_qubo import folded_bits
from sat_qubo.modular_cache import _zero_auxiliary_vector


def residual_census(snapshot):
    data = json.loads(Path(snapshot).read_text(encoding='utf-8'))
    case = force_only_semantically_implied_majorities(dyadic_case(data['replacement']))
    result = data['result']
    values = result['best_continuous_coefficients']
    energies = energy_grid(case, np.asarray(values, dtype=float))
    active = case['active_domain']
    violation = float(np.max((case['threshold'] - energies)[active]))
    minima = np.where(case['valid'], energies, np.inf).min(axis=1)
    unit_classes = 1 + 2*case['raw_bits'][:, 0] + 4*case['raw_bits'][:, 1]
    groups = []
    for unit_class in (1, 3, 5, 7):
        for next_bit in (None, 0, 1):
            mask = unit_classes == unit_class
            if next_bit is not None:
                mask &= case['raw_bits'][:, 2] == next_bit
            groups.append(dict(unit_mod8=unit_class, raw2=next_bit,
                rows=int(mask.sum()), covered=int(np.sum(minima[mask] < 1e-7)),
                energy_sum=float(minima[mask].sum()),
                maximum_minimum_energy=float(minima[mask].max())))
    return dict(source=str(snapshot), numeric_only=True, integer_certificate=False,
        active_cone_maximum_violation=violation,
        covered=int(np.sum(minima < 1e-7)), total=len(minima), groups=groups,
        missing_raw_words=tuple(map(int, np.flatnonzero(minima >= 1e-7))))


def branch_case(kind):
    """Derive labels from the exact old truth table, never a guessed pattern."""
    if kind == 'easy':
        raw = np.asarray(list(itertools.product((0, 1), repeat=3)), dtype=np.int64)
        labels = raw.sum(axis=1) % 2
        case = geometry(raw, labels, 'first_bit')
        case['domain'] = tuple([0] * case['matrix'].shape[1])
        case['hint'] = raw.sum(axis=1)//2
        case['raw_width'] = 3
    elif kind == 'hard_c1':
        # a=1,b=0,c=1: H=h XOR 1 XOR(d OR f).
        raw = np.asarray(list(itertools.product((0, 1), repeat=3)), dtype=np.int64)
        labels = raw[:, 2] ^ (1-(raw[:, 0] | raw[:, 1]))
        for (d, f, h), label in zip(raw, labels):
            for e, g in itertools.product((0, 1), repeat=2):
                old = folded_bits((1, 0, 1, int(d), e, int(f), g, int(h)))
                if label != (old[17] ^ old[18] ^ old[19]):
                    raise AssertionError('c1 branch identity is false')
        case = geometry(raw, labels, 'first_bit')
        case['domain'] = tuple([0] * case['matrix'].shape[1])
        case['hint'] = raw[:, 2] * (1-(raw[:, 0] | raw[:, 1]))
        case['raw_width'] = 3
    elif kind == 'hard_c0':
        # a=1,b=0,c=0. Retain the already present D=d*e.
        raw = np.asarray(list(itertools.product((0, 1), repeat=5)), dtype=np.int64)
        d, e, f, g, h = raw.T
        mux = np.where(d, e, f)
        labels = h ^ g ^ mux
        for (dd, ee, ff, gg, hh), label in zip(raw, labels):
            old = folded_bits((1, 0, 0, int(dd), int(ee), int(ff), int(gg), int(hh)))
            if label != (old[17] ^ old[18] ^ old[19]):
                raise AssertionError('c0 branch identity is false')
        parents = np.column_stack((raw, d*e))
        case = geometry(parents, labels, 'first_bit')
        linear = [0]*case['n']; linear[5] = 3
        case['domain'] = tuple(_zero_auxiliary_vector(0, linear,
            {(0, 1): 1, (0, 5): -2, (1, 5): -2}))
        case['hint'] = ((h + g + mux) >= 2).astype(np.int64)
        case['raw_width'] = 5
    else:
        raise ValueError('unknown branch')
    case['kind'] = kind
    # The second output is a complement gauge; provide a consistent hint.
    case['hint'] = case['hint'] ^ case['hint'][0]
    return case


def repair_and_audit(case, bare):
    if not check_rows(case, bare, np.asarray(case['selection'])):
        raise ValueError('functional certificate failed')
    words = np.arange(1 << case['n'], dtype=np.uint64)
    _, matrix = features(words, case['n'])
    p = matrix @ np.asarray(case['domain'], dtype=np.int64)
    energy = matrix @ np.asarray(bare, dtype=np.int64)
    if np.any(p < 0):
        raise AssertionError('domain is not nonnegative')
    correct = np.isin(words & ((1 << case['d'])-1), case['base_words'])
    if not np.array_equal(p == 0, correct):
        raise AssertionError('domain does not match parent rows')
    outside = p > 0
    weight = max(0, int(np.max((p[outside]-energy[outside])//p[outside]))) if np.any(outside) else 0
    q = tuple(int(a)+weight*b for a,b in zip(bare, case['domain']))
    energies = matrix @ np.asarray(q, dtype=np.int64)
    labels = {int(w): int(label) for w,label in zip(case['base_words'], case['labels'])}
    valid = np.asarray([correct[i] and int((w >> case['d']) & 1) == labels[int(w & ((1 << case['d'])-1))]
        for i,w in enumerate(map(int, words))])
    if np.any(energies < 0) or np.any(energies[~valid] < 1):
        raise AssertionError('integer whole-cube branch audit failed')
    zero_words = words[energies == 0]
    covered = set(map(int, zero_words & ((1 << case['d'])-1)))
    if covered != set(map(int, case['base_words'])):
        raise AssertionError('branch misses a parent fiber')
    return dict(coefficients=q, assignments=len(words), invalid_gap=int(energies[~valid].min()),
        covered_parent_rows=len(covered), domain_weight=weight, zero_words=tuple(map(int,zero_words)),
        maxQ=max(map(abs,q[:-1])), nnz=sum(v != 0 for v in q[:-1]),
        integer_whole_cube_verified=True)


def run(output, snapshot=None, branch=None, seconds=30, seed=0):
    report = dict(format='cryptoqubo.dyadic-residual-branch-cells.v1',
        public_catalog_mutated=False, full_inverse_leaf_constructed=False,
        uniform_linear_leaf_family_proved=False)
    if snapshot:
        report['residual'] = residual_census(snapshot)
    if branch:
        import gurobipy as gp
        case = branch_case(branch)
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
            result = solve_rows(case, env, seconds, seed, case['hint'])
        report['branch'] = branch; report['result'] = result
        if result['status'] == 'integer_functional_sat':
            case['selection'] = result['selection']
            report['verified_branch'] = repair_and_audit(case, result['coefficients'])
        # Numeric infeasibility is not an independently exact UNSAT certificate.
        report['status'] = 'verified_branch_only' if 'verified_branch' in report else 'unknown'
    atomic_json(output, report)
    print({k: report.get(k) for k in ('status','branch','full_inverse_leaf_constructed')}, flush=True)
    if 'residual' in report:
        print(report['residual']['groups'], flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--snapshot', type=Path)
    parser.add_argument('--branch', choices=('easy','hard_c1','hard_c0'))
    parser.add_argument('--seconds', type=float, default=30)
    parser.add_argument('--seed', type=int, default=0)
    args = parser.parse_args()
    run(args.output,args.snapshot,args.branch,args.seconds,args.seed)
