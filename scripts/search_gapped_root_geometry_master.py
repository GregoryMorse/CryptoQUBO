"""Residue-first all-subset gapped-root exchange on the current parent."""
from pathlib import Path
import argparse
import copy
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.gapped_count_geometry import solve as geometry, subset_cnf as geometry_cnf
from compiler.gray_count_range import solve as height, subset_cnf as height_cnf
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart
from scripts.synthesize_arbitrary_gray_count_exchange import proposal
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def run(output, *, modulus=32768):
    if output.exists() or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796':
        raise ValueError('fresh current source-bound residue-first query required')
    started = time.monotonic()
    if modulus not in (16384, 32768):
        raise ValueError('reviewed16384 or32768 general-count source required')
    leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, _, _ = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare(B)
    old = np.column_stack([problem['A']@np.asarray(f, dtype=np.int64)//2 for f in payload['forms']])
    expected_shape = (8192, 7) if modulus == 32768 else (4096, 5)
    if old.shape != expected_shape:
        raise ValueError('actual full parent chart or reviewed state count changed')
    report = dict(status='gapped_root_geometry_master_running', source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf), parent_fingerprint=inverse_leaf_fingerprint(parent),
        modulus=modulus, complete_parent_rows=len(B), parent_variables=n,
        geometric_unknowns=problem['C'].shape[1]+old.shape[1],
        selected_old_subsets_per_gap=2**old.shape[1]-old.shape[1]-1,
        declared_output_gaps=list(range(2, 8)), cases=[], proposal=None,
        uses_existing_validated_ResidueBDD=True, physical_phase_eliminated=True,
        integer_height_deferred_until_geometric_witness=True, catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    atomic_json(output, report)
    for gap in range(2, 8):
        excluded = []
        case = dict(gap=gap, attempts=[], closed_with_only_exact_geometry_and_height_proofs=False)
        for attempt in range(4):
            geometric = geometry(problem, old, gap, seconds=8, excluded_remainders=excluded)
            row = dict(geometry=geometric)
            if geometric['remainder_minor'] is None:
                if geometric['status'].startswith('exact_'):
                    clauses, variables = geometry_cnf(problem, old, gap,
                        geometric['encoded_row_indices_in_order'], excluded_remainders=excluded)
                    if len(clauses) != geometric['CNF_clauses'] or variables != geometric['CNF_variables']:
                        raise ValueError('gapped geometry proof CNF does not reconstruct')
                    row['fresh_geometry_RUP_replay'] = replay_rup(clauses, geometric['proof_lines'], variables)
                    case['closed_with_only_exact_geometry_and_height_proofs'] = True
                case['attempts'].append(row)
                break
            selected, remainder = geometric['selected'], geometric['remainder_minor']
            target = old[:, selected].sum(axis=1) % 2
            fitted = height(problem, target, seconds=3, output_gap=gap, fixed_remainder_minor=remainder)
            row['height'] = fitted
            if fitted['form'] is not None:
                report['proposal'] = proposal(parent, payload, selected, fitted, words)
            elif fitted['status'] == 'exact_THIS_gapped_single_count_excluded':
                clauses, variables = height_cnf(problem, target, fitted['encoded_row_indices_in_order'],
                    output_gap=gap, fixed_remainder_minor=remainder)
                if len(clauses) != fitted['CNF_clauses'] or variables != fitted['CNF_variables']:
                    raise ValueError('conditional height proof CNF does not reconstruct')
                row['fresh_height_RUP_replay'] = replay_rup(clauses, fitted['proof_lines'], variables)
                excluded.append(remainder)
            case['attempts'].append(row)
            if report['proposal'] is not None or fitted['status'] != 'exact_THIS_gapped_single_count_excluded':
                break
        report['cases'].append(case)
        atomic_json(output, report)
        print('GAPPED_ROOT_GEOMETRY', gap,
            [(r['geometry']['status'], r.get('height', {}).get('status')) for r in case['attempts']],
            'closed', case['closed_with_only_exact_geometry_and_height_proofs'], flush=True)
        if report['proposal'] is not None:
            break
    report.update(status='finite_gapped_root_geometry_master_finished', seconds=time.monotonic()-started,
        all_declared_gaps_tested=len(report['cases']) == 6)
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--modulus', type=int, default=32768)
    args = p.parse_args()
    run(args.output, modulus=args.modulus)
