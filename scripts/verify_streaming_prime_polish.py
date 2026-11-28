"""Independent unchanged-radix catalog audit of a streaming-polisher gain."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.integer_qubo_rechart import permute_qubo_coordinates
from scripts.verify_metric_prime_gain import gray_audit, residues
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json, physical_score


def run(candidate, catalog, output):
    raw = candidate.read_bytes(); data = json.loads(raw)
    if (output.exists() or data['format'] != 'cryptoqubo.streaming-fixed-transversal.v1'
            or data['status'] != 'sat' or not data.get('improved') or not data.get('score_excludes_constant')
            or data['target'] != 1 or data['auxiliary_bits']):
        raise ValueError('fresh actual streaming-polisher improvement required')
    p = data['modulus']
    old = load_modular_cache(catalog)[p, 1, False]
    L, R = list(old[2]), list(old[3]); n = len(L)+len(R)
    if (p not in (71, 73, 79) or old[4] or old[7]
            or L != data['left_basis'] or R != data['right_basis']
            or tuple(data['baseline_score']) != physical_score(old[6])):
        raise ValueError('unchanged reviewed prime ports and baseline required')
    if residues(L, p) != set(range(p)) or residues(R, p) != set(range(p)):
        raise ValueError('incomplete residue interface')
    q = data['coefficients']
    if any(type(v) is not int for v in q) or tuple(data['score']) != physical_score(q):
        raise ValueError('literal integer polynomial and correct physical objective required')
    before = gray_audit(list(old[6]), L, R, p)
    checked = gray_audit(q, L, R, p)
    reverse = dict(modulus=p, width=n, left_offset=0, right_offset=0,
                   left_weights=tuple(reversed(L+[0]*len(R))),
                   right_weights=tuple(reversed([0]*len(L)+R)))
    bad, second = HalfCubeOracle(reverse).scan(permute_qubo_coordinates(q, tuple(reversed(range(n)))), exact=True)
    flip = lambda word: sum((word >> i & 1) << (n-1-i) for i in range(n))
    if bad or second['status'] != 'verified' or set(map(flip, checked['all_zero_words'])) != set(second['all_zero_words']):
        raise ValueError('independent reversed-coordinate audit disagrees')
    minterms = [(w & ((1 << len(L))-1), w >> len(L), 0) for w in checked['all_zero_words']]
    entry = (len(L), len(R), L, R, (), minterms, q, [])
    if cache_entry_score(entry) >= cache_entry_score(old):
        raise ValueError('candidate does not improve the current publication comparator')
    report = dict(format='cryptoqubo.independent-metric-prime-gain.v1',
                  status='integer_prime_metric_gain_independently_verified',
                  candidate_origin='streaming polisher with repaired deadlines and physical coefficient objective; NOT lattice-metric discovery',
                  modulus=p, k=1, variables=n, auxiliary_bits=0, left_offset=0, right_offset=0,
                  candidate_sha256=hashlib.sha256(raw).hexdigest(), source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
                  original_entry=canonical_entry(old), legacy_entry=canonical_entry(entry),
                  source_Gray_integer_audit=before, candidate_Gray_integer_audit=checked,
                  reversed_half_cube_integer_audit=second, both_full_residue_interfaces_recomputed=True,
                  every_actual_raw_zero_rebuilt=True, old_score=cache_entry_score(old), new_score=cache_entry_score(entry),
                  producer_feature_evaluator_NOT_used=True, public_catalog_mutated=False,
                  uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    print(p, report['old_score'], report['new_score'], 'three independent complete integer cube checks passed', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('candidate', 'catalog', 'output'):
        p.add_argument('--'+name, type=Path, required=True)
    a = p.parse_args(); run(a.candidate, a.catalog, a.output)
