"""Finite partial-alias/Q2 search; publish nothing without independent replay."""
from pathlib import Path
import argparse
import hashlib
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.partial_alias_gauges import refinements, best_capped_gauge
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import metrics, verify_shared_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source, output, modulus):
    if output.exists() or modulus not in (27, 81, 1024, 2048):
        raise ValueError('fresh reviewed strict-Q2 copy refinement required')
    began = time.monotonic(); entry = load_modular_cache(source)[modulus, 1, False]
    report = dict(format='cryptoqubo.partial-copy-alias-coefficient-cap.v1',
        source_catalog_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        modulus=modulus, raw_coefficient_cap=2, records=[], production_catalog_mutated=False,
        no_global_minimality_or_uniform_compiler_claim=True,
        scope='partitions of source forced-copy classes and Boolean complement gauges only')
    winner = None
    if modulus in (27, 81):
        full_quotient = next(refinements(modulus, entry, 0))
        variable_first = best_capped_gauge(full_quotient, cap=8)
        if variable_first['candidate'] is None:
            raise ValueError('reviewed finite variable-first quotient could not be gauged')
        leaf = variable_first['candidate']
        leaf['verification'] = verify_shared_leaf(leaf); leaf['metrics'] = metrics(leaf)
        report.update(variable_first_candidate=leaf,
            variable_first_gauge_rank=list(variable_first['best_rank']),
            variable_first_gauges_enumerated=variable_first['masks_enumerated'])
    for extra in range(3):
        for index, leaf in enumerate(refinements(modulus, entry, extra)):
            if leaf['variables'] > 21:
                continue
            if leaf['auxiliary_bits']:
                report['records'].append(dict(extra=extra, index=index, hidden_auxiliary_rejected=True)); continue
            result = best_capped_gauge(leaf)
            record = dict(extra=extra, index=index, variables=leaf['variables'],
                          **{k: v for k, v in result.items() if k != 'candidate'})
            report['records'].append(record)
            candidate = result['candidate']
            if candidate is not None:
                rank = (candidate['variables'], *result['best_rank'][:3])
                if winner is None or rank < winner[0]:
                    winner = rank, candidate
            report['seconds'] = time.monotonic() - began
            atomic_json(output, report)
        if winner:
            break
    if winner:
        rank, leaf = winner
        audit = verify_shared_leaf(leaf)
        leaf['verification'] = audit; leaf['metrics'] = metrics(leaf)
        report.update(candidate=leaf, candidate_rank=list(rank),
            status='finite_alias_and_gauge_Q2_candidate_complete_cube_verified_NEEDS_independent_replay')
    else:
        report['status'] = 'no_Q2_candidate_in_completed_copy_refinement_family_NOT_general_infeasibility'
    report['seconds'] = time.monotonic() - began; atomic_json(output, report)
    print(modulus, report['status'], report.get('candidate_rank'), report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    p.add_argument('--modulus', type=int, required=True)
    a = p.parse_args(); run(a.source, a.output, a.modulus)
