"""Audit the exact eight-row residual against canonical inverse derivatives.

No solver negatives or free binary-digit assumptions. All coordinate
recognition, library membership, and derivative identities use full care.
"""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.dyadic_inverse_derivative import (
    inverse_after_step, odd_square_mod64, negative_odd_square_bit5,
    row_signature_degrees,
)
from compiler.current_care_technology import pack
from compiler.inverse_chart_cell_transport import align
from compiler.integer_count_range import prepare
from compiler.count_cell_mixed_cover import count_distances
from compiler.zero_chart_dyadic_lift import chart
from scripts.current_cell_source import EXPECTED
from scripts.probe_current_parity_majority_macros import load_source
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf, verify_shared_leaf_certificate,
    inverse_leaf_fingerprint, SHARED_CATALOG,
)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-pinned derivative audit required')
    started = time.monotonic()
    parent = compile_shared_inverse_leaf(16384)
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, physical, carry = chart(parent)
    n = parent['variables']; m = parent['modulus']; r = m.bit_length()-1
    B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B); A = problem['A']; N = problem['numerator']; D = problem['denominator']
    residues = [(parent[side+'_offset']+B @ np.asarray(parent[side+'_weights'], dtype=np.int64)) % m
                for side in ('left', 'right')]
    x, y = residues
    if any(int(a)*int(b) % m != 1 for a, b in zip(x, y)):
        raise ValueError('parent decoder inverse identity failed')
    base = ROOT/'research_results/compact_campaign_20261001'
    residual = json.loads((base/'round2212/obstructions.json').read_bytes())
    transported = json.loads((base/'round2204/transport.json').read_bytes())
    if (residual['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or transported['target_parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('residual or transported palette belongs to a different chart')
    indices = residual['exact_residual_library_signature']['row_indices']
    pairs = [(int(x[i]), int(y[i])) for i in indices]
    if pairs != list(map(tuple, residual['exact_residual_library_signature']['inverse_unit_pairs'])):
        raise ValueError('eight-row signature decoder replay failed')
    full = (1 << len(B))-1; affine = BinarySpan((full, *physical))
    count_labels = {}
    for record in transported['counts']['accepted']:
        f = record['form']; label = affine.reduce(pack((A @ np.asarray(f, dtype=np.int64))//2))[0]
        if label:
            count_labels.setdefault(label, f)
    count_space = BinarySpan(tuple(count_labels))
    basis = tuple(count_space.basis[p][0] for p in sorted(count_space.basis))
    coordinates = BinarySpan(basis); generators = [coordinates.reduce(v)[1] for v in count_labels]
    distances, _ = count_distances(generators, len(basis))
    quadratic = BinarySpan(tuple(affine.reduce(physical[i] & physical[j])[0]
                                 for i, j in combinations(range(n), 2)))
    def classify(values):
        values = np.asarray(values, dtype=np.int64)
        if values.shape != (len(B),) or np.any((values != 0) & (values != 1)):
            raise ValueError('complete Boolean semantic column required')
        coefficients = N @ values[problem['minor_rows']]
        f = None
        if not np.any(coefficients % D):
            candidate = coefficients//D
            if np.array_equal(A @ candidate, values):
                f = list(map(int, candidate))
        column = pack(values); label = affine.reduce(column)[0]
        rem, coordinate = coordinates.reduce(label)
        left = affine.reduce(carry ^ column)[0]; rem_left, coordinate_left = coordinates.reduce(left)
        return dict(integer_affine_form=f, physical_affine_over_GF2=not bool(label),
            in_parent_quadratic_care_span=not bool(quadratic.reduce(label)[0]),
            in_known_count_span=not bool(rem),
            minimum_known_count_cost=(int(distances[coordinate]) if not rem else None),
            carry_XOR_function_in_known_count_span=not bool(rem_left),
            carry_XOR_function_minimum_known_count_cost=(int(distances[coordinate_left]) if not rem_left else None),
            residual_signature_parity=int(values[indices].sum()) & 1)
    source = load_source(32768)
    permutation = align(source['parent'], source['B'], parent, B)
    source_words = [int(source['words'][permutation[i]]) for i in indices]
    derivative_pairs = []; lookup = {b: a for a, b in pairs}
    for a, b in pairs:
        other = (b+512) % m
        if b & 512 or other not in lookup:
            continue
        expected = inverse_after_step(a, 9, r)
        if expected != lookup[other]:
            raise ValueError('residual pair violates the exact inverse derivative')
        derivative_pairs.append(dict(base=[a, b], shifted=[lookup[other], other],
                                     negative_square_bit5=negative_odd_square_bit5(a)))
    if len(derivative_pairs) != 4:
        raise ValueError('expected complete four-pair signature not recovered')
    all_square_identities = all(odd_square_mod64(int(a)) == int(a)*int(a) % 64 for a in x)
    derivative_controls = []
    for exponent in (r, r+1):
        mod = 1 << exponent
        for s in range((exponent+1)//2, exponent):
            if any(inverse_after_step(int(a), s, exponent) != pow((int(b)+(1 << s)) % mod, -1, mod)
                   for b in y for a in (pow(int(b), -1, mod),)):
                raise ValueError('full parent/next precision derivative control failed')
            derivative_controls.append(dict(exponent=exponent, step_bit=s, rows=len(B)))
    digit_records = []
    for side, values in zip(('x', 'y'), residues):
        for bit in range(1, r):
            digit_records.append(dict(name=f'{side}{bit}', **classify((values >> bit) & 1)))
    majority = sum((x >> bit) & 1 for bit in (1, 2, 3)) >= 2
    y9 = (y >> 9) & 1; x4 = (x >> 4) & 1
    candidates = {
        'MAJ_x1_x2_x3': majority.astype(np.int64),
        'negative_x_square_bit5': 1 ^ x4 ^ majority.astype(np.int64),
        'y9_AND_x4': y9*x4,
        'y9_AND_MAJ_x1_x2_x3': y9*majority,
        'y9_AND_negative_x_square_bit5': y9*(1 ^ x4 ^ majority.astype(np.int64)),
    }
    report = dict(status='exact_residual_inverse_derivative_audit_complete',
        source_catalog_sha256=EXPECTED, parent_fingerprint=inverse_leaf_fingerprint(parent),
        complete_parent_rows=len(B), parent_variables=n, count_labels=len(count_labels),
        count_syndrome_rank=len(basis), inverse_derivative_controls=derivative_controls,
        all_odd_square_mod64_identities_verified=all_square_identities,
        residual_pairs=derivative_pairs,
        primary_chart_signature_degrees=row_signature_degrees([int(words[i]) for i in indices], n),
        source_chart_signature_degrees=row_signature_degrees(source_words, source['n']),
        canonical_digits=digit_records,
        semantic_candidates=[dict(name=name, **classify(values)) for name, values in candidates.items()],
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Exact local derivative identities and full-care semantic membership. '
              'No binary digit is assumed free; no new leaf or all-width cell recurrence is claimed.',
        seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('DERIVATIVE_AUDIT', len(derivative_pairs), 'pairs',
          'free_digits', sum(v['integer_affine_form'] is not None for v in digit_records),
          'bridges', sum(v['carry_XOR_function_in_known_count_span'] for v in report['semantic_candidates']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); run(args.output.resolve())
