"""Source-pinned exact centered bridge-minor checks on the actual frontier."""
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
from compiler.integer_count_range import prepare
from compiler.bridge_minor_range import solve, subset_cnf
from compiler.bridge_band_oracle import verify_cut
from compiler.zero_chart_dyadic_lift import chart
from scripts.scan_non_dyadic_count_packets import propose
from scripts.certify_affine_root_enumeration import replay_rup
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def run(output, modulus, mode, encoding='bdd'):
    if (output.exists() or modulus not in (16384, 32768) or mode not in ('fixed', 'joint')
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh pinned exact bridge-minor campaign required')
    controls = output.parent/'controls.xml'
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(controls).getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 13
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all thirteen exact and licensed controls must pass before this research search')
    start = time.monotonic()
    leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, _, _ = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(parent['variables'], dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    counts = [A @ np.asarray(f, dtype=np.int64) for f in payload['forms']]
    if any(np.any((v < 0) | (v > 3)) for v in counts):
        raise ValueError('old frontier root is not an exact ordinary count')
    old = np.column_stack([v//2 for v in counts])
    original = ROOT/f'research_results/compact_campaign_20261001/round2112/bridge{modulus}.json'
    saved = json.loads(original.read_bytes())
    if (saved['source_catalog_sha256'] != sha(SHARED_CATALOG)
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)
            or saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('saved LP phase is not from this exact leaf and raw parent')
    for cut in saved['cuts']:
        verify_cut(2*B-1, cut['certificate'])
    survivor = saved['survivor']
    phase, selected = survivor['phase'], survivor['selected']
    if (len(phase) != A.shape[1] or any(type(v) is not int or v not in (0, 1) for v in phase)
            or len(selected) < 3 or len(selected) != len(set(selected))
            or any(type(j) is not int or not 0 <= j < old.shape[1] for j in selected)):
        raise ValueError('aligned saved full phase and productive subset required')
    truth = (old[:, selected].sum(axis=1) + A @ np.asarray(phase, dtype=np.int64)) % 2
    w = np.asarray(survivor['oracle']['weights'])
    projection = (2*B-1) @ w
    anchor = survivor['oracle']['anchor']
    if (truth[anchor] or projection[anchor] < 4-1e-7
            or np.any(np.abs(projection) > 6+1e-7)
            or np.any(np.abs(projection[truth == 1]) > 2+1e-7)):
        raise ValueError('saved LP point no longer passes its limited necessary constraints')
    # Use invalid outside rows only as a deterministic seed. All encoded rows
    # are exact source constraints, independent of the floating LP values.
    bad = np.flatnonzero((truth == 0) & (np.abs(projection) < 4-1e-7))
    seed = list(map(int, bad[np.linspace(0, len(bad)-1, min(24, len(bad)), dtype=int)])) if len(bad) else []
    problem = prepare(B)
    if mode == 'joint':
        prior_path = output.parent/f'fixed{modulus}.json'
        prior = json.loads(prior_path.read_bytes())
        if (prior['source_catalog_sha256'] != sha(SHARED_CATALOG)
                or prior['source_fingerprint'] != inverse_leaf_fingerprint(leaf)
                or prior['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
                or prior['mode'] != 'fixed'):
            raise ValueError('source-bound fixed-model row seed required')
        seed = list(dict.fromkeys(prior['result']['encoded_row_indices_in_order']))[:96]
        options = dict(old=old, seconds=60)
    else:
        options = dict(fixed_target=truth, seconds=30)
    report = dict(status='exact_bridge_minor_running', modulus=modulus, mode=mode, encoding=encoding,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), complete_parent_rows=len(B),
        source_LP_checkpoint=str(original.relative_to(ROOT)), source_LP_checkpoint_sha256=sha(original),
        LP_survivor_selected=selected, LP_survivor_phase=phase, LP_outside_violations=len(bad),
        all_existing_exact_LP_cuts_independently_replayed=len(saved['cuts']),
        minor_denominator=problem['denominator'], catalog_mutated=False, proposal=None)
    atomic_json(output, report)
    result = solve(problem, initial_rows=seed, encoding=encoding, **options)
    report['result'] = result
    if result.get('independent_RUP'):
        clauses, variables = subset_cnf(problem, result['encoded_row_indices_in_order'], encoding=encoding,
                                       **{k: v for k, v in options.items() if k != 'seconds'})
        if len(clauses) != result['CNF_clauses'] or variables != result['CNF_variables']:
            raise ValueError('reported exclusion CNF did not independently reconstruct')
        report['fresh_rebuilt_CNF_RUP'] = replay_rup(clauses, result['proof_lines'], variables)
    if result['form'] is not None:
        chosen = result['selected'] if mode == 'joint' else selected
        chosen_phase = result['phase'] if mode == 'joint' else phase
        report['proposal'] = propose(parent, payload, chosen, result['form'], (2, 3), chosen_phase, words)
        report['status'] = 'exact_prototype_NEEDS_NEW_ambiguous_count_certificate_before_publication'
    else:
        report['status'] = result['status']
    report['seconds'] = time.monotonic()-start
    atomic_json(output, report)
    print('BRIDGE_MINOR', modulus, mode, report['status'], 'rows', len(result['encoded_row_indices_in_order']),
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--mode', choices=('fixed', 'joint'), required=True)
    p.add_argument('--encoding', choices=('bdd', 'binary'), default='bdd')
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    run(a.output.resolve(), a.modulus, a.mode, a.encoding)
