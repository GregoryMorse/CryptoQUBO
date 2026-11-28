"""Independent dense arithmetic replay of short-direction exclusion covers."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.audit_full_native_coefficients import design
from scripts.audit_semantic_integer_search import literal_labels, literal_witness
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify_cover(rows, slack, proof):
    A = np.asarray(rows, dtype=np.int64)
    s = np.asarray(slack, dtype=np.int64)
    image = np.column_stack((A, -A))
    count = len(image.T)
    if proof['signed_directions'] != count or proof['zero_move_feasible'] != bool(np.all(s >= 0)):
        raise ValueError('wrong direction count or base feasibility')
    singles = []
    for i, row in enumerate(proof['single_exclusion_rows']):
        if row is None:
            if np.any(s + image[:, i] < 0):
                raise ValueError('claimed single repair violates a facet')
            singles.append(i)
        elif not 0 <= row < len(s) or s[row] + image[row, i] >= 0:
            raise ValueError('single exclusion row does not exclude')
    if len(proof['single_exclusion_rows']) != count or singles != proof['single_repairs']:
        raise ValueError('incomplete single-direction coverage')
    completed = len(proof['left_exclusion_rows']) - int(bool(proof.get('solution_limit_reached')))
    if proof['complete'] and completed != count:
        raise ValueError('incomplete pair-exclusion cover')
    pairs = []
    for left, used in enumerate(proof['left_exclusion_rows'][:completed]):
        survive = np.ones(count - left, dtype=bool)
        for row in used:
            if type(row) is not int or not 0 <= row < len(s):
                raise ValueError('invalid exclusion-cover row')
            survive &= s[row] + image[row, left] + image[row, left:] >= 0
        pairs.extend([left, left + int(j)] for j in np.flatnonzero(survive))
    if pairs != [pair for pair in proof['pair_repairs'] if pair[0] < completed]:
        raise ValueError('dense exact cover replay disagrees with pair solutions')
    for i, j in pairs:
        if np.any(s + image[:, i] + image[:, j] < 0):
            raise ValueError('claimed surviving pair violates an omitted facet')
    return dict(single_directions_replayed=count, pair_left_covers_replayed=completed,
                pairs_in_replayed_prefix=len(pairs), all_pairs_covered=completed == count)


def load_exact(source, kernel, saturation, cached, lattice, decoder):
    paths = dict(kernel=kernel, saturation=saturation, cached=cached, lattice=lattice, decoder=decoder)
    d = json.loads(source.read_text())
    for key, path in paths.items():
        if d['source_sha256'][key] != hashlib.sha256(path.read_bytes()).hexdigest():
            raise ValueError('short-direction audit source changed')
    k, s, c, l, dec = (json.loads(paths[key].read_text()) for key in paths)
    q = np.asarray(l['candidates'][0]['coefficients'], dtype=np.int64)
    unique = set()
    for row in [*c['native_basis'], *s['full_integer_basis']]:
        first = next((v for v in row if v), 0)
        if first:
            unique.add(tuple(row if first > 0 else [-v for v in row]))
    D = np.asarray(sorted(unique), dtype=np.int64)
    sha = lambda a: hashlib.sha256(np.asarray(a, dtype='<i8').tobytes()).hexdigest()
    if sha(D) != d['directions_sha256'] or q.tolist() != d['base_coefficients']:
        raise ValueError('direction union or base differs from independent construction')
    zeros = k['complete_good_zero_words']
    if np.any(design(zeros, 40) @ D.T) or np.any(design(zeros, 40) @ q):
        raise ValueError('directions do not preserve all required zeros')
    words = d['initial_known_words']
    rhs = literal_labels(words, dec['decoder'], 40)
    if rhs.tolist() != d['initial_known_thresholds']:
        raise ValueError('initial arithmetic labels differ')
    F = design(words, 40)
    R = np.vstack((F @ D.T, -D[:, :-1].T, D[:, :-1].T))
    cap = d['coefficient_cap']
    slack = np.r_[F @ q - rhs, cap - q[:-1], cap + q[:-1]]
    if sha(R) != d['rows_sha256'] or sha(slack) != d['slack_sha256']:
        raise ValueError('exact arithmetic facets or uncapped-constant envelope differ')
    return d, D, q, R, slack, dec['decoder'], zeros


def run(source, kernel, saturation, cached, lattice, decoder, output):
    began = time.monotonic()
    if output.exists():
        raise ValueError('fresh audit required')
    d, D, q, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    proof = verify_cover(R, slack, d['enumeration'])
    if d['status'] == 'no_one_or_two_unit_direction_repair_on_retained_facets':
        if not proof['all_pairs_covered'] or d['enumeration']['zero_move_feasible'] or d['enumeration']['single_repairs'] or d['enumeration']['pair_repairs']:
            raise ValueError('absence claim is not covered by the exact finite certificate')
    for record in d['candidates']:
        expected = q.copy()
        for index in record['moves']:
            expected += D[index % len(D)] * (1 if index < len(D) else -1)
        Q = np.asarray(record['coefficients'], dtype=np.int64)
        if not np.array_equal(Q, expected) or int(np.max(np.abs(Q[:-1]))) != record['maxQ']:
            raise ValueError('candidate is not the stated native repair')
        for witness in [*record.get('radius_two_counterexamples', []),
                        *([record['newly_known_rejection']] if record.get('newly_known_rejection') else []),
                        *([record['semantic_radius_three_probe']['counterexample']] if record.get('semantic_radius_three_probe', {}).get('counterexample') else []),
                        *([record['whole_cube_oracle']['counterexample']] if record.get('whole_cube_oracle', {}).get('counterexample') else [])]:
            literal_witness(Q, witness['word'], 40, dec, witness)
    result = dict(status='short_direction_finite_exclusion_covers_independently_replayed',
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), proof=proof,
                  no_producer_bitset_or_facet_builder_used=True, finite_family_only=True,
                  global_QUBO_infeasibility_NOT_claimed=True, catalog_mutated=False, seconds=time.monotonic() - began)
    atomic_json(output, result)
    print(result['status'], proof, result['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.source, args.kernel, args.saturation, args.cached, args.lattice, args.decoder, args.output)
