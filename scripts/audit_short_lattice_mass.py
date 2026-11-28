"""Exact dual and native-point audit without the direction-mass optimizer."""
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
from compiler.lattice_mass_dual import verify, integer_bounds
from scripts.audit_short_semantic_lattice_repairs import load_exact
from scripts.audit_full_native_coefficients import design
from scripts.audit_semantic_integer_search import literal_labels, literal_witness
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(result, source, kernel, saturation, cached, lattice, decoder, output):
    began = time.monotonic()
    r = json.loads(result.read_text())
    if output.exists() or r['source_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest():
        raise ValueError('fresh source-bound direction-mass audit required')
    d, D, q, R, slack, dec, zeros = load_exact(source, kernel, saturation, cached, lattice, decoder)
    if 'exact_mass_lower_certificate' not in r:
        raise ValueError('no exact lower certificate was produced')
    lower = verify(R, slack, r['exact_mass_lower_certificate'])
    pruning = [integer_bounds(R, slack, r['exact_mass_lower_certificate'], limit) for limit in (6, 7, 8)]
    checks = 0
    witnesses = []
    if r.get('integer_multiplicities'):
        y = np.asarray(r['integer_multiplicities'])
        if (not np.issubdtype(y.dtype, np.integer) or y.shape != (2 * len(D),)
                or np.any(y < 0) or y.sum() != r['integer_mass'] or y.sum() > r['tested_integer_mass_limit']):
            raise ValueError('integer mass certificate is not the stated bounded combination')
        delta = y[:len(D)] - y[len(D):]
        Q = q + delta @ D
        if (np.any(slack + R @ delta < 0) or Q.tolist() != r['coefficients']
                or np.max(np.abs(Q[:-1])) != r['maxQ'] or np.any(design(zeros, 40) @ Q)):
            raise ValueError('integer repair failed native retained facets or exact zero equations')
        for witness in [*r.get('radius_two_counterexamples', []),
                        *([r['semantic_radius_three_probe']['counterexample']] if r.get('semantic_radius_three_probe', {}).get('counterexample') else []),
                        *([r['whole_cube_oracle']['counterexample']] if r.get('whole_cube_oracle', {}).get('counterexample') else [])]:
            witnesses.append(literal_witness(Q, witness['word'], 40, dec, witness))
        if r.get('complete_semantic_radius_two_exact'):
            masks = [0, *(1 << i for i in range(40)), *((1 << i) | (1 << j) for i, j in combinations(range(40), 2))]
            for start in range(0, len(zeros), 8):
                words = [w ^ mask for w in zeros[start:start + 8] for mask in masks]
                if np.any(design(words, 40) @ Q < literal_labels(words, dec, 40)):
                    raise ValueError('native repair failed complete literal semantic radius-two audit')
                checks += len(words)
    report = dict(status='direction_mass_dual_and_native_claims_independently_replayed',
                  source_result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                  source_short_scan_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                  exact_dual=lower, literal_counterexamples=witnesses,
                  exact_pruning=pruning,
                  complete_literal_radius_two_checks=checks,
                  optimizer_NOT_used=True, global_feasibility_NOT_proved=True,
                  catalog_mutated=False, seconds=time.monotonic() - began)
    atomic_json(output, report)
    print(report['status'], lower, [(p['mass_limit'], p.get('remaining_variables')) for p in pruning],
          len(witnesses), checks, report['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('result', 'source', 'kernel', 'saturation', 'cached', 'lattice', 'decoder', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    run(args.result, args.source, args.kernel, args.saturation, args.cached, args.lattice, args.decoder, args.output)
