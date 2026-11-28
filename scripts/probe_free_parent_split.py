#!/usr/bin/env python3
"""Free semantic representatives AFTER a constructive radix feasibility proof.

The parent-copy construction proves that the split decoder has an integer
separator. This small full-cube model then asks a different question: can any
complete semantic transversal have a separator within a requested coefficient
box? Binary selectors are internal MILP decisions, never physical QUBO bits.
No inherited representative is pinned. Negative solver results are scoped to
the given decoder and box, and are not called exact infeasibility certificates.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json, features, side_residues, score
from scripts.probe_parent_weight_split import split_seed
from scripts.promote_streaming_leaf import verified_streaming_entry


def relation_groups(modulus, left_basis, right_basis):
    """Partition ALL valid words by their decoded unit-pair semantics."""
    width = len(left_basis) + len(right_basis)
    if not 3 <= modulus <= 43 or width > 12:
        raise ValueError('finite whole-cube model requires modulus3..43 and <=12 bits')
    left = side_residues(left_basis, modulus)
    right = side_residues(right_basis, modulus)
    if set(map(int, left)) != set(range(modulus)) or set(map(int, right)) != set(range(modulus)):
        raise ValueError('both radix interfaces must cover every residue')
    groups = {}
    required = np.ones(1 << width, dtype=np.int8)
    for rword, b in enumerate(right):
        for lword, a in enumerate(left):
            if int(a) * int(b) % modulus == 1:
                word = lword | rword << len(left_basis)
                groups.setdefault((int(a), int(b)), []).append(word)
                required[word] = 0
    expected = {(a, pow(a, -1, modulus)) for a in range(modulus) if math.gcd(a, modulus) == 1}
    if set(groups) != expected:
        raise AssertionError('missing unit-pair group')
    return required, groups


def upper_energy_bounds(matrix, cap):
    """Exact safe big-M: the coefficient box bounds every Boolean row energy."""
    if not 1 <= cap <= 8 or np.any((matrix != 0) & (matrix != 1)):
        raise ValueError('bounded positive Boolean features required')
    return cap * matrix.sum(axis=1, dtype=np.int64)


def probe(modulus, entry, split, *, cap=2, seconds=30):
    import gurobipy as gp

    started = time.monotonic()
    deadline = started + seconds
    seed = split_seed(modulus, entry, split)
    _key, _entry, audit = verified_streaming_entry(seed)
    left, right = seed['left_basis'], seed['right_basis']
    width = len(left) + len(right)
    required, groups = relation_groups(modulus, left, right)
    words = np.arange(1 << width, dtype=np.uint64)
    _bits, matrix = features(words, width)
    valid_words = np.flatnonzero(required == 0)
    bounds = upper_energy_bounds(matrix[valid_words], cap)
    row_positions = {int(word): index for index, word in enumerate(valid_words)}
    report = dict(
        format='cryptoqubo.compact-square-probe.v1', mode='product', status='unknown',
        modulus=modulus, target=1, left_basis=left, right_basis=right,
        auxiliary_bits=0, existing_variables=width, certificates=[],
        split_parent_ports=sorted(split), coefficient_cap=cap,
        constructive_feasibility_before_coefficient_polish=True,
        seed_independently_integer_audited=True, seed_score=score(seed['coefficients']),
        seed_covered_semantics=audit['covered_semantics'],
        semantic_groups=len(groups), valid_word_selectors=len(valid_words),
        selectors_are_solver_only_not_physical_auxiliaries=True,
        inherited_representatives_pinned=False, exhaustive_boolean_constraints=True,
        global_radix_infeasibility_claimed=False, exact_unsat_certificate=False,
        uniform_recurrence_proved=False,
        scope='all semantic representatives at this finite decoder and integer coefficient box only',
    )
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.start()
        with gp.Model(env=env) as model:
            model.Params.OutputFlag = 0
            model.Params.Threads = 1
            model.Params.SoftMemLimit = 1
            model.Params.Method = 1
            model.Params.TimeLimit = min(5, max(.01, deadline - time.monotonic()))
            q = model.addMVar(matrix.shape[1], lb=-cap, ub=cap, name='q')
            selectors = model.addMVar(len(valid_words), lb=0, ub=1, name='representative')
            model.addMConstr(matrix, q, gp.GRB.GREATER_EQUAL, required.astype(float))
            # All row energies are already >=0. selector=1 therefore enforces
            # exact zero, and selector=0 adds no restriction beyond the box.
            model.addConstr(matrix[valid_words] @ q <= bounds * (1 - selectors))
            for semantic, group in sorted(groups.items()):
                positions = [row_positions[word] for word in group]
                model.addConstr(selectors[positions].sum() >= 1, name=f'cover_{semantic}')
            model.setObjective(0)
            model.optimize()
            report['free_chart_lp_status'] = int(model.Status)
            report['lp_feasible'] = bool(model.SolCount)
            if model.Status != gp.GRB.INFEASIBLE and time.monotonic() < deadline:
                q.VType = gp.GRB.INTEGER
                selectors.VType = gp.GRB.BINARY
                model.Params.MIPFocus = 1
                model.Params.Symmetry = 2
                model.Params.SolutionLimit = 1
                model.Params.TimeLimit = max(.01, deadline - time.monotonic())
                # A valid small-box seed is useful for the positive control.
                # Never offer an out-of-box parent as a misleading MIP start.
                if max(map(abs, seed['coefficients'])) <= cap:
                    q.Start = seed['coefficients']
                    chosen = set(seed['selected_words'])
                    selectors.Start = [int(int(word) in chosen) for word in valid_words]
                model.optimize()
                report['integer_solver_status'] = int(model.Status)
                report['branch_nodes'] = float(model.NodeCount)
                if model.SolCount:
                    coefficients = tuple(map(int, np.rint(q.X)))
                    energies = matrix.astype(np.int64) @ np.asarray(coefficients, dtype=np.int64)
                    if (np.any(energies < required) or
                            any(not np.any(energies[group] == 0) for group in groups.values()) or
                            max(map(abs, coefficients)) > cap):
                        raise AssertionError('floating MILP incumbent failed exact integer audit')
                    selected = [min(word for word in group if energies[word] == 0)
                                for _semantic, group in sorted(groups.items())]
                    candidate = dict(seed, coefficients=coefficients, selected_words=selected,
                        inherited_representatives_pinned=False,
                        max_abs_coefficient=score(coefficients)[0],
                        nonzero_coefficients=score(coefficients)[1],
                        coefficient_l1=score(coefficients)[2])
                    _key, _entry, exact_audit = verified_streaming_entry(candidate)
                    report.update(status='sat', integer_audit=exact_audit)
                    report['certificates'].append(candidate)
    report['seconds'] = time.monotonic() - started
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus', type=int, default=23)
    parser.add_argument('--split', type=int, nargs='+', required=True)
    parser.add_argument('--cap', type=int, default=2)
    parser.add_argument('--max-seconds', type=float, default=30)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.cap <= 8 or not 1 <= args.max_seconds <= 60:
        parser.error('finite cap1..8 and wall1..60 seconds required')
    entry = load_modular_cache()[args.modulus, 1, False]
    result = probe(args.modulus, entry, args.split, cap=args.cap, seconds=args.max_seconds)
    atomic_json(args.output, result)
    if result['certificates']:
        atomic_json(args.output.with_suffix('.certificate.json'), result['certificates'][0])


if __name__ == '__main__':
    main()
