"""Exact modular compatibility of forced dual slacks and unit-cost outliers."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.lattice_mass_dual import integer_bounds
from scripts.audit_short_semantic_lattice_repairs import load_exact
from scripts.polish_streaming_fixed_leaf import atomic_json


def left_relations(matrix, prime):
    if prime not in (2, 3, 5, 7, 11):
        raise ValueError('explicit small prime field required')
    A = np.asarray(matrix, dtype=np.int64) % prime
    basis = {}
    dependencies = []
    for index, original in enumerate(A):
        row = original.copy()
        combo = np.zeros(len(A), dtype=np.int64)
        combo[index] = 1
        while np.any(row):
            pivot = int(np.flatnonzero(row)[0])
            if pivot not in basis:
                inverse = pow(int(row[pivot]), -1, prime)
                basis[pivot] = (row * inverse % prime, combo * inverse % prime)
                break
            other, relation = basis[pivot]
            factor = int(row[pivot])
            row = (row - factor * other) % prime
            combo = (combo - factor * relation) % prime
        else:
            if np.any(combo @ A % prime):
                raise ValueError('finite-field dependency failed exact replay')
            dependencies.append(combo.tolist())
    return dependencies


def run(mass, source, kernel, saturation, cached, lattice, decoder, output):
    m = json.loads(mass.read_text())
    if output.exists() or m['source_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest():
        raise ValueError('fresh exact dual-slack probe required')
    d, D, q, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    proof = m['exact_mass_lower_certificate']
    bounds = integer_bounds(R, slack, proof, 6)
    B = bounds['residual_budget']
    fixed = [row for row, value in proof['weights'] if value > B]
    active = np.flatnonzero(bounds['variable_upper_bounds'])
    costs = bounds['reduced_cost_numerators']
    outliers = [j for j, v in enumerate(costs) if v == proof['denominator']]
    A = R[fixed][:, active % len(D)] * np.where(active < len(D), 1, -1)
    rhs = -slack[fixed]
    shifts = R[fixed][:, np.asarray(outliers) % len(D)] * np.where(np.asarray(outliers) < len(D), 1, -1)
    targets = rhs[:, None] - shifts
    surviving = np.ones(len(outliers), dtype=bool)
    records = []
    for prime in (2, 3, 5, 7, 11):
        relations = left_relations(A, prime)
        image = np.asarray(relations, dtype=np.int64).reshape(-1, len(fixed))
        residues = image @ targets % prime
        mask = np.all(residues == 0, axis=0)
        surviving &= mask
        records.append(dict(prime=prime, left_dependencies=relations,
                            base_rhs_residues=(image @ rhs % prime).tolist(),
                            outlier_rhs_residues=residues.tolist(), survivors_at_this_prime=int(mask.sum())))
    result = dict(status='exact_dual_slack_outlier_syndromes_replayed',
                  source_mass_sha256=hashlib.sha256(mass.read_bytes()).hexdigest(),
                  source_short_scan_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  residual_budget=B, fixed_zero_slack_original_rows=fixed,
                  core_active_columns=active.tolist(), forced_equation_matrix=A.tolist(),
                  base_rhs=rhs.tolist(), outlier_signed_columns=outliers,
                  records=records, compatible_outlier_signed_columns=[j for j, keep in zip(outliers, surviving) if keep],
                  scope='Necessary modular compatibility only for one exact-unit-reduced-cost outlier plus mass<=6 in the original 30-column core. NOT feasibility, all seven-move patterns, or other charts.',
                  no_new_leaf_or_uniform_compiler_proved=True, catalog_mutated=False)
    atomic_json(output, result)
    print(result['status'], len(fixed), len(active), len(outliers), int(surviving.sum()),
          [(r['prime'], len(r['left_dependencies']), r['survivors_at_this_prime']) for r in records], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('mass', 'source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.mass, args.source, args.kernel, args.saturation, args.cached, args.lattice, args.decoder, args.output)
