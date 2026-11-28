"""Rebuild geometry CNF and replay its DRUP proof with independent Minisat UP.

Exact source tensors are separately reconstructed from literal care/teacher
data. Sparse equation elimination is checked by an independent GF(2) span
calculation. No solving is used to verify proof additions.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.search_retained_geometry_height import (
    build_geometry, build_joint_geometry, xor_rows, reduce_xor_rows, derive_height_cut, add_height_cut)
from scripts.audit_joint_retained_problems import source_case, audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def span(values):
    basis = {}
    for v in values:
        while v:
            p = v.bit_length() - 1
            if p not in basis: basis[p] = v; break
            v ^= basis[p]
    for p in sorted(basis):
        for q in basis:
            if q > p and basis[q] >> p & 1: basis[q] ^= basis[p]
    return tuple(sorted(basis.items()))


def replay_proof(clauses, lines, maximum_variable):
    from pysat.solvers import Solver
    additions = 0; deletions = 0; empty = False
    with Solver(name='m22', bootstrap_with=clauses) as checker:
        for line in lines:
            words = line.strip().split()
            if not words or words[0] == 'c': continue
            if words[0] == 'd': deletions += 1; continue
            values = list(map(int, words))
            if (not values or values[-1] != 0 or 0 in values[:-1]
                    or any(abs(v) > maximum_variable for v in values[:-1])):
                raise ValueError('malformed or out-of-scope proof clause')
            clause = values[:-1]
            consistent, _ = checker.propagate(assumptions=[-v for v in clause])
            if consistent: raise ValueError('independent RUP check rejected a proof addition')
            checker.add_clause(clause); additions += 1; empty |= not clause
    if not empty: raise ValueError('proof does not derive the empty clause')
    return dict(additions=additions, ignored_deletions=deletions, derived_empty_clause=True,
                backend='Minisat22 unit propagation only; no solve calls')


def run(base, source, report, output):
    started = time.monotonic(); saved = json.loads(report.read_text())
    if saved['source_problem_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest():
        raise ValueError('immutable model changed')
    model_audit = audit(source, source_case(base))
    with np.load(source, allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k != 'metadata'}
        meta = json.loads(str(f['metadata']))
    rows = xor_rows(arrays['quadratic'], arrays['linear'], arrays['target'], meta['quadratic_dimension'])
    outputs = saved.get('new_count_cells', 1)
    if outputs > 1:
        from math import comb
        width = comb(arrays['inverse_numerator'].shape[1] - 1, 2) + len(arrays['retained_coefficient_axes'])
        rows = [(sum(row << (i * width) for i in range(outputs)), rhs) for row, rhs in rows]
    reduced = reduce_xor_rows(rows)
    if span((r << 1) | b for r, b in rows) != span((r << 1) | b for r, b in reduced):
        raise ValueError('sparse equation reduction changed the full augmented row space')
    cnf, odds, gammas, parities, info = build_joint_geometry(arrays, meta, outputs=outputs,
        reduce=saved['geometry']['equivalent_sparse_elimination'])
    if info != saved['geometry']: raise ValueError('geometry encoding accounting changed')
    C = arrays['C_numerator']
    for cut in saved['exact_height_cuts']:
        replay = derive_height_cut(C, cut['rejected_minor_parities'], cut['farkas_support'], cut['farkas_weights'])
        if replay != {k: v for k, v in cut.items() if k != 'rejected_minor_parities'}:
            raise ValueError('saved height inequality changed')
        for out in range(outputs): add_height_cut(cnf, parities[out], cut)
    for item in saved['provisional_geometry_blockers']:
        bits = [*item['odd_coefficients'], *item['retained_bit1']]
        for out in range(outputs):
            cnf.clauses.append([-v if b else v for v, b in zip(odds[out] + gammas[out], bits)])
    file = report.with_suffix('.cnf'); expected = [f'p cnf {cnf.top} {len(cnf.clauses)}',
        *(' '.join(map(str, c)) + ' 0' for c in cnf.clauses)]
    if file.read_text().splitlines() != expected or hashlib.sha256(file.read_bytes()).hexdigest() != saved['final_CNF_sha256']:
        raise ValueError('exported proof premise CNF differs from the reconstructed geometry')
    replay = None
    if saved['status'] in ('solver_reported_geometry_height_UNSAT_REQUIRES_proof_replay',
                          'solver_reported_joint_geometry_UNSAT_REQUIRES_proof_replay'):
        if saved['provisional_geometry_blockers']: raise ValueError('provisional blockers cannot support exact UNSAT')
        proof = report.with_suffix('.drup')
        if hashlib.sha256(proof.read_bytes()).hexdigest() != saved['proof_sha256']: raise ValueError('proof changed')
        replay = replay_proof(cnf.clauses, proof.read_text().splitlines(), cnf.top)
    result = dict(format='cryptoqubo.independent-retained-geometry-height-audit.v1',
        status='independently_verified_UNSAT_specific_retained_count_family' if replay else 'geometry_height_premises_rebuilt_NOT_UNSAT',
        model=model_audit, report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),
        sparse_equation_reduction_full_augmented_row_space_verified=True,
        all_true_integer_counts_preserved_by_geometry=True, exact_height_cuts_replayed=len(saved['exact_height_cuts']),
        provisional_blockers=len(saved['provisional_geometry_blockers']), RUP=replay,
        new_count_cells=outputs,
        scope='Specified number of independent adjacent0..3counts,any integer forms in the original parent and all literal retained teacher coordinates,any original-parent-affine phase. Counts may be chosen jointly and their sum need only recover the carry. Not other teachers,coupled0..7cells,radices,whole leaves,or an all-width lower bound.',
        public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False,
        seconds=time.monotonic() - started)
    atomic_json(output, result); print({k: result[k] for k in ('status', 'seconds')}, flush=True)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('base', 'source', 'report', 'output'): p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args(); run(a.base, a.source, a.report, a.output)
