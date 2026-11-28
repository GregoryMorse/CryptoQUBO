"""Exact bounded-integer core CNF and streamed independently checked DRUP.

SAT variables are proof machinery, not new QUBO variables. An exclusion
concerns only the specified base plus bounded signed dictionary mass.
"""
from pathlib import Path
from math import gcd
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.lattice_mass_dual import integer_bounds
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.search_retained_geometry_height import timed_solve
from scripts.audit_retained_geometry_height import replay_proof
from scripts.proof_streaming import export_solver_proof
from scripts.certify_conditional_global_gap import write_cnf
from scripts.audit_short_semantic_lattice_repairs import load_exact
from scripts.polish_streaming_fixed_leaf import atomic_json


def build(A, slack, upper, limit, covers=()):
    A, slack, upper = (np.asarray(v, dtype=np.int64) for v in (A, slack, upper))
    if A.ndim != 2 or slack.shape != (len(A),) or upper.shape != (A.shape[1],) or A.shape[1] > 64 or len(A) > 20000 or not 1 <= limit <= 8:
        raise ValueError('small exact bounded integer proof core required')
    groups = []
    count = 0
    for bound in upper:
        if not 1 <= bound <= limit:
            raise ValueError('positive bounded core domains required')
        group = list(range(count + 1, count + 1 + int(bound).bit_length()))
        groups.append(group)
        count += len(group)
    cnf = WeightedCNF(count, maximum_variables=200000)

    def at_most(coefficients, bound):
        literals, weights = [], []
        for coefficient, group in zip(coefficients, groups):
            for bit, literal in enumerate(group):
                value = int(coefficient) * (1 << bit)
                if value:
                    literals.append(literal if value > 0 else -literal)
                    weights.append(abs(value))
                    if value < 0:
                        bound -= value
        cnf.weighted_at_most(literals, weights, int(bound))

    for i, bound in enumerate(upper):
        coefficients = [0] * len(upper)
        coefficients[i] = 1
        at_most(coefficients, int(bound))
    at_most([1] * len(upper), limit)
    for cover in covers:
        coefficients = [0] * len(upper)
        for j in cover['indices']:
            coefficients[j] = 1
        at_most(coefficients, cover['upper'])
    unique = {}
    for row, s in zip(A, slack):
        divisor = 0
        for v in row:
            divisor = gcd(divisor, int(v))
        bound = -int(s)
        if not divisor:
            if bound > 0:
                cnf.clauses.append([])
            continue
        values = tuple(int(v) // divisor for v in row)
        bound = -((-bound) // divisor)
        # With nonnegative variables and total mass<=limit this row is free.
        if bound <= limit * min(0, min(values)):
            continue
        unique[values] = max(bound, unique.get(values, bound))
    for row, bound in sorted(unique.items()):
        at_most([-v for v in row], -bound)
    return cnf, groups, len(unique)


def prove(A, slack, upper, limit, covers, output, seconds=15):
    from pysat.solvers import Solver
    began = time.monotonic()
    cnf, groups, row_count = build(A, slack, upper, limit, covers)
    result = dict(status='bounded_integer_core_SAT_unresolved_NOT_proof',
                  active_integer_variables=len(upper), mass_limit=limit, distinct_nontrivial_rows=row_count,
                  CNF_variables=cnf.top, CNF_clauses=len(cnf.clauses), CNF_sha256=write_cnf(cnf, output.with_suffix('.cnf')),
                  global_QUBO_infeasibility_NOT_claimed=True)
    atomic_json(output, result)
    with Solver(name='g4', bootstrap_with=cnf.clauses, with_proof=True) as solver:
        state = timed_solve(solver, seconds)
        if state is True:
            model = {abs(v): v > 0 for v in solver.get_model()}
            values = np.asarray([sum(int(model.get(v, False)) << j for j, v in enumerate(group)) for group in groups])
            if (np.any(values > upper) or values.sum() > limit or np.any(A @ values + slack < 0)
                    or any(values[c['indices']].sum() > c['upper'] for c in covers)):
                raise ValueError('SAT core assignment failed exact original integer replay')
            result.update(status='exact_bounded_integer_core_SAT_point', integer_values=values.tolist())
        elif state is False:
            try:
                exported = export_solver_proof(solver, output.with_suffix('.drup'), terminal_empty=True,
                                               maximum_lines=100000, maximum_bytes=16 << 20)
            except ValueError:
                exported = export_solver_proof(solver, output.with_suffix('.drup'), terminal_empty=False,
                                               maximum_lines=100000, maximum_bytes=16 << 20)
            result.update(status='core_solver_UNSAT_REQUIRES_complete_RUP', proof_export=exported)
            if not exported['export_limit_reached']:
                with output.with_suffix('.drup').open() as stream:
                    result['RUP'] = replay_proof(cnf.clauses, stream, cnf.top)
                result['status'] = 'bounded_integer_core_UNSAT_independent_RUP_verified'
    result['seconds'] = time.monotonic() - began
    atomic_json(output, result)
    return result


def lazy_prove(A, slack, upper, limit, covers, output, initial_rows=(), seconds=40):
    began = time.monotonic()
    selected = set(map(int, initial_rows))
    result = dict(status='lazy_bounded_integer_core_unresolved_NOT_proof', trace=[])
    for iteration in range(16):
        remaining = seconds - (time.monotonic() - began)
        if remaining < .1:
            break
        rows = sorted(selected)
        path = output.with_name(output.stem + f'.cut{iteration}.json')
        case = prove(A[rows], slack[rows], upper, limit, covers, path, seconds=min(5, remaining))
        item = dict(iteration=iteration, original_rows=rows, report=path.name, status=case['status'])
        result['trace'].append(item)
        if case['status'] == 'bounded_integer_core_UNSAT_independent_RUP_verified':
            result.update(status=case['status'], certificate_report=path.name,
                          certificate_report_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                          selected_original_rows=rows, RUP=case['RUP'],
                          active_integer_variables=len(upper), CNF_variables=case['CNF_variables'],
                          CNF_clauses=case['CNF_clauses'])
            break
        if case['status'] != 'exact_bounded_integer_core_SAT_point':
            break
        values = np.asarray(case['integer_values'], dtype=np.int64)
        bad = np.flatnonzero(A @ values + slack < 0)
        if not len(bad):
            result.update(status='exact_bounded_integer_core_SAT_point', integer_values=values.tolist(),
                          all_original_rows_replayed=True)
            break
        fresh = [int(j) for j in bad if int(j) not in selected][:12]
        if not fresh:
            raise ValueError('lazy SAT point violates only already encoded rows')
        item['violated_original_rows_added'] = fresh
        selected.update(fresh)
        atomic_json(output, result)
    result.update(seconds=time.monotonic() - began, all_selected_rows_are_original_necessary_constraints=True)
    atomic_json(output, result)
    return result


def run(mass, source, kernel, saturation, cached, lattice, decoder, output):
    m = json.loads(mass.read_text())
    if output.exists() or m['source_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest():
        raise ValueError('fresh exact core proof required')
    d, D, q, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    pruning = integer_bounds(R, slack, m['exact_mass_lower_certificate'], 6)
    upper = np.asarray(pruning['variable_upper_bounds'], dtype=np.int64)
    active = np.flatnonzero(upper)
    A = R[:, active % len(D)] * np.where(active < len(D), 1, -1)
    lookup = {int(j): i for i, j in enumerate(active)}
    covers = [dict(indices=[lookup[j] for j in c['indices']], upper=c['upper']) for c in pruning['cover_cuts']]
    initial = [row for row, weight in m['exact_mass_lower_certificate']['weights'] if weight]
    result = lazy_prove(A, slack, upper[active], 6, covers, output, initial_rows=initial)
    result.update(source_mass_sha256=hashlib.sha256(mass.read_bytes()).hexdigest(),
                  source_short_scan_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  exact_certificate_pruned_columns=active.tolist(), scope='This base polynomial and explicit direction dictionary at signed integer mass<=6, with retained arithmetic facets and physical coefficient cap64. NOT arbitrary separators or other charts.',
                  catalog_mutated=False)
    atomic_json(output, result)
    print(result['status'], len(active), result.get('CNF_variables'), result.get('CNF_clauses'),
          len(result['trace']), result['seconds'], flush=True)


def control(output):
    good = prove(2 * np.eye(2, dtype=np.int64), np.array([-1, -1]), np.array([1, 1]), 1, [], output.with_suffix('.unsat.json'), 5)
    bad = prove(np.array([[1]], dtype=np.int64), np.array([-1]), np.array([1]), 1, [], output.with_suffix('.sat.json'), 5)
    if good['status'] != 'bounded_integer_core_UNSAT_independent_RUP_verified' or bad['status'] != 'exact_bounded_integer_core_SAT_point':
        raise ValueError('exact core CNF positive and negative controls failed')
    lazy = lazy_prove(2 * np.eye(2, dtype=np.int64), np.array([-1, -1]), np.array([1, 1]), 1,
                      [], output.with_suffix('.lazy.json'), seconds=10)
    if lazy['status'] != 'bounded_integer_core_UNSAT_independent_RUP_verified' or len(lazy['trace']) < 2:
        raise ValueError('lazy row addition did not preserve all original integer assignments')
    atomic_json(output, dict(status='bounded_integer_core_CNF_SAT_UNSAT_RUP_controls_passed', unsat=good, sat=bad, lazy=lazy))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('mass', 'source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=name == 'output')
    parser.add_argument('--control', action='store_true')
    args = parser.parse_args()
    if args.control:
        control(args.output)
    else:
        run(args.mass, args.source, args.kernel, args.saturation, args.cached, args.lattice, args.decoder, args.output)
