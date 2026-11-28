"""Two-output count search with highest minor bits deferred to range fitting."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.projected_gray_geometry import solve as geometry, subset_cnf as geometry_cnf
from compiler.gray_count_range import solve as height, subset_cnf as height_cnf
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart
from scripts.synthesize_arbitrary_gray_count_exchange import proposal
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def checkpoint_name(path):
    return path.resolve().relative_to(ROOT).as_posix()


def run(output, modulus, *, resume=None):
    if (output.exists() or modulus not in (16384, 32768)
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh exact source-bound projected Gray master required')
    started = time.monotonic()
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
    expected = (8192, 7) if modulus == 32768 else (4096, 5)
    if old.shape != expected:
        raise ValueError('reviewed actual complete chart and old-state bank required')
    k = old.shape[1]
    report = dict(status='projected_Gray_count_master_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), complete_parent_rows=len(B),
        independent_geometric_unknowns=2*problem['C'].shape[1]+k,
        removed_high_minor_unknowns=problem['C'].shape[1],
        selected_old_subsets=2**k-1-k-k*(k-1)//2,
        all_affine_phases_allowed=True, coefficient_cap_imposed=False,
        attempts=[], proposal=None, closed_with_only_exact_geometry_and_height_proofs=False,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    excluded = []
    resumed_geometry = None
    if resume is not None:
        allowed = ROOT/'research_results/compact_campaign_20261001/round2104'/('gray'+str(modulus)+'.json')
        prior = json.loads(resume.read_bytes())
        if (resume.resolve() != allowed.resolve() or prior['status'] != 'finite_projected_Gray_count_master_finished'
                or prior['modulus'] != modulus or len(prior['attempts']) != 1 or prior['proposal'] is not None
                or prior['source_catalog_sha256'] != report['source_catalog_sha256']
                or prior['source_fingerprint'] != report['source_fingerprint']
                or prior['parent_fingerprint'] != report['parent_fingerprint']):
            raise ValueError('exact matching terminal2104source checkpoint required')
        resumed_geometry = prior['attempts'][0]['geometry']
        report.update(resume_checkpoint=checkpoint_name(resume), resume_checkpoint_sha256=sha(resume))
    atomic_json(output, report)
    for attempt in range(6):
        geometric = geometry(problem, old, seconds=45 if resume is not None else 16,
            excluded_low_minors=excluded, resume=resumed_geometry if attempt == 0 else None)
        row = dict(geometry=geometric)
        if geometric['low_minor'] is None:
            if geometric['status'].startswith('exact_'):
                clauses, variables = geometry_cnf(problem, old,
                    geometric['encoded_row_indices_in_order'], excluded_low_minors=excluded)
                if len(clauses) != geometric['CNF_clauses'] or variables != geometric['CNF_variables']:
                    raise ValueError('projected geometry proof CNF does not reconstruct')
                row['fresh_geometry_RUP_replay'] = replay_rup(clauses, geometric['proof_lines'], variables)
                report['closed_with_only_exact_geometry_and_height_proofs'] = True
            report['attempts'].append(row)
            break
        selected, low = geometric['selected'], geometric['low_minor']
        target = old[:, selected].sum(axis=1) % 2
        fitted = height(problem, target, seconds=3, fixed_low_minor=low)
        row['height'] = fitted
        if fitted['form'] is not None:
            report['proposal'] = proposal(parent, payload, selected, fitted, words)
        elif fitted['status'] == 'exact_THIS_two_output_Gray_count_excluded':
            clauses, variables = height_cnf(problem, target,
                fitted['encoded_row_indices_in_order'], fixed_low_minor=low)
            if len(clauses) != fitted['CNF_clauses'] or variables != fitted['CNF_variables']:
                raise ValueError('conditional Gray height proof CNF does not reconstruct')
            row['fresh_height_RUP_replay'] = replay_rup(clauses, fitted['proof_lines'], variables)
            excluded.append(low)
        report['attempts'].append(row)
        atomic_json(output, report)
        print('PROJECTED_GRAY', modulus, attempt, geometric['status'], fitted['status'], flush=True)
        if report['proposal'] is not None or fitted['status'] != 'exact_THIS_two_output_Gray_count_excluded':
            break
    report.update(status='finite_projected_Gray_count_master_finished', seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('PROJECTED_GRAY_FINAL', modulus,
        [(r['geometry']['status'], r.get('height', {}).get('status')) for r in report['attempts']],
        'proposal', report['proposal'] is not None, 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--resume', type=Path)
    a = p.parse_args()
    run(a.output, a.modulus, resume=a.resume)
