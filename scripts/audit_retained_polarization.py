"""Exact dual certificates for a bounded two-count difference grammar.

For each difference d, store a Boolean linear functional annihilating every
column of the differential system but taking value1on its RHS. Verification
uses only Python-integer XOR/popcount, not any solver or numerical rank.
"""
from pathlib import Path
from itertools import combinations
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.audit_joint_retained_problems import source_case, audit
from scripts.probe_retained_polarization import candidate_differences
from scripts.polish_streaming_fixed_leaf import atomic_json


def separator(columns, rhs):
    basis = {}
    for value in columns:
        while value:
            p = value.bit_length() - 1
            if p not in basis: basis[p] = value; break
            value ^= basis[p]
    value = rhs
    for p in sorted(basis, reverse=True):
        if value >> p & 1: value ^= basis[p]
    if not value: return None
    witness = 1 << (value.bit_length() - 1)
    for p in sorted(basis):
        if (witness & basis[p]).bit_count() & 1: witness ^= 1 << p
    if any((witness & c).bit_count() & 1 for c in columns) or not ((witness & rhs).bit_count() & 1):
        raise ValueError('linear-system exclusion witness failed exact annihilation')
    return witness


def run(base, source, roots, report, output):
    started = time.monotonic(); saved = json.loads(report.read_text())
    if saved['statistics'].get('feasible_difference_systems', 0) or saved['status'] != 'bounded_difference_grammar_complete_NOT_general_count_infeasibility':
        raise ValueError('complete empty difference-grammar result expected')
    if saved['source_problem_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest(): raise ValueError('model changed')
    audit(source, source_case(base))
    with np.load(source, allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k != 'metadata'}; meta = json.loads(str(f['metadata']))
    differences, grammar = candidate_differences(arrays, meta, roots)
    if grammar != saved['grammar'] or len(differences) != saved['statistics']['difference_queries']: raise ValueError('difference grammar changed')
    unpack = lambda row: sum(int(v) << (64 * j) for j, v in enumerate(row))
    n = arrays['inverse_numerator'].shape[0] - 1; Q = [[0] * n for _ in range(n)]
    for (i, j), row in zip(combinations(range(n), 2), arrays['quadratic']): Q[i][j] = Q[j][i] = unpack(row)
    linear = [unpack(row) for row in arrays['linear']]; target = unpack(arrays['target']); witnesses = []
    for d in differences:
        indices = [j for j in range(n) if d >> j & 1]
        derivative = []
        for i in range(n):
            value = 0
            for j in indices: value ^= Q[i][j]
            derivative.append(value)
        rhs = target
        for i, j in combinations(indices, 2): rhs ^= Q[i][j]
        w = separator([*derivative, *linear], rhs)
        if w is None: raise ValueError('a claimed infeasible differential is actually feasible')
        witnesses.append(w)
    archive = output.with_suffix('.npz'); chunks = (meta['quadratic_dimension'] + 63) // 64
    np.savez_compressed(archive, differences=np.asarray(differences, dtype=np.uint64),
        dual_words=np.asarray([[(w >> (64 * j)) & ((1 << 64) - 1) for j in range(chunks)] for w in witnesses], dtype=np.uint64),
        metadata=np.asarray(json.dumps(dict(source_problem_sha256=saved['source_problem_sha256'], grammar=grammar))))
    result = dict(format='cryptoqubo.independent-polarization-grammar-audit.v1',
        status='all_bounded_difference_systems_excluded_by_exact_GF2_dual_witnesses',
        differences=len(differences), every_differential_column_annihilated=True, every_target_separated=True,
        full_count_family_infeasibility_NOT_claimed=True, report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),
        witness_archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(), seconds=time.monotonic() - started,
        public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False)
    atomic_json(output, result); print(result, flush=True); return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('base', 'source', 'roots', 'report', 'output'): p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args(); run(a.base, a.source, a.roots, a.report, a.output)
