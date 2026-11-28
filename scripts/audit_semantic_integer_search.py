"""Independent literal replay of integer points and arithmetic witnesses.

No optimizer, producer flip-energy routine, or producer decoder classifier
is used. The optional complete radius-two audit is still NOT a global proof.
"""
from pathlib import Path
from itertools import combinations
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
from scripts.polish_streaming_fixed_leaf import atomic_json


def literal_labels(words, decoder, n):
    m = decoder['modulus']
    L = decoder['left_weights']
    R = decoder['right_weights']
    if not 2 <= m <= 2**20 or not n <= len(L) == len(R) <= n + 3:
        raise ValueError('bounded decoder required')
    B = ((np.asarray(words, dtype=np.uint64)[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    left = (decoder['left_offset'] + B @ np.asarray(L[:n], dtype=np.int64)) % m
    right = (decoder['right_offset'] + B @ np.asarray(R[:n], dtype=np.int64)) % m
    allowed = np.ones(len(B), dtype=bool)
    for high in range(1 << (len(L) - n)):
        a = (left + sum(v * (high >> i & 1) for i, v in enumerate(L[n:]))) % m
        b = (right + sum(v * (high >> i & 1) for i, v in enumerate(R[n:]))) % m
        allowed &= a * b % m == decoder.get('target', 1)
    return (~allowed).astype(np.int64)


def literal_witness(q, word, n, decoder, expected):
    energy = int((design([word], n) @ q)[0])
    rhs = int(literal_labels([word], decoder, n)[0])
    if (expected['word'] != word or expected['energy'] != energy
            or expected['threshold'] != rhs or not energy < rhs):
        raise ValueError('recorded semantic counterexample failed independent replay')
    return dict(word=word, energy=energy, threshold=rhs)


def run(source, kernel, decoder_path, output, radius_two=False):
    began = time.monotonic()
    d, k, decoder = (json.loads(p.read_text()) for p in (source, kernel, decoder_path))
    if (output.exists() or d['source_sha256']['kernel'] != hashlib.sha256(kernel.read_bytes()).hexdigest()
            or d['source_sha256']['decoder'] != hashlib.sha256(decoder_path.read_bytes()).hexdigest()):
        raise ValueError('fresh source-bound arithmetic integer audit required')
    n = d['core_variables']
    decoder = decoder['decoder']
    zeros = k['complete_good_zero_words']
    if np.any(literal_labels(zeros, decoder, n)):
        raise ValueError('required completeness zeros are invalid arithmetic')
    Z = design(zeros, n)
    records = d.get('candidates', d.get('records', []))
    witnesses = []
    point_checks = 0
    r2checks = 0
    for record in records:
        q = np.asarray(record['coefficients'], dtype=np.int64)
        if (q.shape != (n * (n + 1) // 2 + 1,) or np.any(Z @ q)
                or int(np.max(np.abs(q))) != record['maxQ'] or np.max(np.abs(q)) > 128):
            raise ValueError('integer point lost native cap or exact required zero equations')
        point_checks += 1
        for expected in [*record.get('radius_two_counterexamples', []),
                         *([record['already_known_rejection']] if record.get('already_known_rejection') else [])]:
            witnesses.append(literal_witness(q, expected['word'], n, decoder, expected))
        oracle = record.get('whole_cube_oracle', {})
        shell = record.get('semantic_radius_three_probe', {})
        if shell.get('counterexample'):
            expected = shell['counterexample']
            witnesses.append(literal_witness(q, expected['word'], n, decoder, expected))
        expected = oracle.get('counterexample')
        if expected:
            witnesses.append(literal_witness(q, expected['word'], n, decoder, expected))
        for word in oracle.get('allowed_extra_zeros', []):
            if int((design([word], n) @ q)[0]) != 0 or literal_labels([word], decoder, n)[0]:
                raise ValueError('an allowed extra zero is not actually valid')
        if radius_two and record.get('complete_semantic_radius_two_exact'):
            masks = [0, *(1 << i for i in range(n)), *((1 << i) | (1 << j) for i, j in combinations(range(n), 2))]
            for start in range(0, len(zeros), 8):
                words = [word ^ mask for word in zeros[start:start + 8] for mask in masks]
                energy = design(words, n) @ q
                if np.any(energy < literal_labels(words, decoder, n)):
                    raise ValueError('literal complete radius-two semantic audit failed')
                r2checks += len(words)
    result = dict(status='semantic_integer_points_and_witnesses_independently_replayed',
                  source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
                  decoder_sha256=hashlib.sha256(decoder_path.read_bytes()).hexdigest(),
                  point_zero_checks=point_checks, literal_counterexamples=witnesses,
                  complete_radius_two_literal_checks=r2checks,
                  no_optimizer_producer_energy_or_decoder_used=True,
                  global_feasibility_NOT_proved=True, catalog_mutated=False,
                  seconds=time.monotonic() - began)
    atomic_json(output, result)
    print(result['status'], point_checks, len(witnesses), r2checks, result['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'kernel', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--radius-two', action='store_true')
    args = parser.parse_args()
    run(args.source, args.kernel, args.decoder, args.output, args.radius_two)
