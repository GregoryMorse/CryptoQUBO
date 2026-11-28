"""Cheap source-bound two-point discriminator on saved real-band survivors."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.bridge_pair_oracle import BridgePairOracle, verify_pair_cut, verify_forced_cut, cut_clause
from compiler.bridge_band_oracle import verify_cut
from compiler.zero_chart_dyadic_lift import chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)


def run(output, modulus, *, checkpoint=None, propagate=False):
    if (output.exists() or modulus not in (16384, 32768)
            or sha(SHARED_CATALOG) != 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh source-pinned frontier pair query required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 7
            or any(int(s.get(k, 0)) for s in suites for k in ('errors', 'failures', 'skipped'))):
        raise ValueError('all exact and licensed discriminator controls must pass')
    started = time.monotonic()
    leaf = compile_shared_inverse_leaf(modulus)
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, _, _ = chart(parent)
    words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(parent['variables'], dtype=np.uint64)) & 1).astype(np.int64)
    Z = 2*B-1
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    counts = [A @ np.asarray(f, dtype=np.int64) for f in payload['forms']]
    if any(np.any((v < 0) | (v > 3)) for v in counts):
        raise ValueError('source frontier has a nonordinary old count')
    old = np.column_stack([v//2 for v in counts])
    original = (checkpoint or ROOT/f'research_results/compact_campaign_20261001/round2112/bridge{modulus}.json').resolve()
    saved = json.loads(original.read_bytes())
    if (saved['source_catalog_sha256'] != sha(SHARED_CATALOG)
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)
            or saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('saved LP point has a different leaf or raw parent')
    for cut in saved['cuts']:
        cut_clause(Z, list(range(1,len(Z)+1)), dict(kind=cut.get('kind','single'),certificate=cut['certificate']))
    survivor = saved['survivor']
    phase, selected = survivor['phase'], survivor['selected']
    if (len(phase) != A.shape[1] or any(type(v) is not int or v not in (0, 1) for v in phase)
            or len(selected) < 3 or len(selected) != len(set(selected))
            or any(type(j) is not int or not 0 <= j < old.shape[1] for j in selected)):
        raise ValueError('exact aligned physical phase and old selectors required')
    truth = (A @ np.asarray(phase, dtype=np.int64) + old[:, selected].sum(axis=1)) % 2
    anchor = survivor['oracle']['anchor']
    projection = Z @ np.asarray(survivor['oracle']['weights'])
    if (truth[anchor] or projection[anchor] < 4-1e-7 or np.any(np.abs(projection) > 6+1e-7)
            or np.any(np.abs(projection[truth == 1]) > 2+1e-7)):
        raise ValueError('saved point no longer satisfies its necessary anchor LP')
    bad = np.flatnonzero((truth == 0) & (np.abs(projection) < 4-1e-7))
    lookup = {int(word): i for i, word in enumerate(words)}
    complement = np.asarray([lookup[int(word)^((1 << parent['variables'])-1)] for word in words])
    if np.any(truth != truth[complement]):
        raise ValueError('centered bridge labels must be complement-even')
    bad = np.asarray([i for i in bad if i != anchor and i < complement[i]
                      and i != complement[anchor]], dtype=np.int64)
    candidates = []
    if len(bad):
        spread = bad[np.linspace(0, len(bad)-1, min(8, len(bad)), dtype=int)]
        deepest = bad[np.argsort(np.abs(projection[bad]), kind='stable')[:8]]
        candidates = list(dict.fromkeys(map(int, np.r_[spread, deepest])))
    report = dict(status='pair_discriminator_running', modulus=modulus,
        source_catalog_sha256=sha(SHARED_CATALOG), source_fingerprint=inverse_leaf_fingerprint(leaf),
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_checkpoint=str(original.relative_to(ROOT)),
        source_checkpoint_sha256=sha(original), complete_parent_rows=len(B), source_phase=phase,
        source_selected=selected, anchor=anchor, candidate_other_rows=candidates, attempts=[],
        all_existing_exact_LP_cuts_replayed=len(saved['cuts']), exact_cut=None,
        scope='Two-outside-point necessary real-band tests on ONE saved label table of this fixed parent; not all phases or all multi-output cells.',
        coefficient_cap_imposed=False, catalog_mutated=False, new_compact_leaf=False)
    report['forced_propagation_enabled']=propagate
    atomic_json(output, report)
    import gurobipy as gp
    search_started = time.monotonic()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        oracle = BridgePairOracle(env, Z)
        try:
            if propagate:
                forced={}
                for attempt in survivor.get('pair_attempts',[]):
                    for branch in attempt['branches']:
                        if branch['status']=='exact_real_branch_excluded':
                            proof=branch['certificate']
                            if proof['other']in forced and proof['other_sign']!=forced[proof['other']]['other_sign']:
                                raise ValueError('both orientations were excluded in a supposedly unresolved source phase')
                            forced[proof['other']]=proof
                report['forced_source_branches_reused']=len(forced)
                if forced:
                    joint=oracle.query_forced(truth,anchor,list(forced.values()),seconds=1)
                    report['forced_joint_query']=joint
                    if joint['certificate']is not None:
                        report['exact_cut']=joint['certificate'];report['exact_cut_kind']='forced'
                        report['fresh_independent_integer_replay']=verify_forced_cut(Z,joint['certificate'])
                        report['status']='saved_LP_survivor_excluded_by_EXACT_joint_forced_directions'
            for other in ([]if report['exact_cut']is not None else candidates):
                if time.monotonic()-search_started >= 30:
                    break
                result = oracle.query(truth, anchor, other, seconds=.5)
                report['attempts'].append(result)
                if result['certificate'] is not None:
                    proof = result['certificate']
                    if truth[proof['anchor']] or truth[proof['other']] or any(truth[i] != 1 for i in proof['inside_rows']):
                        raise ValueError('pair cut does not reject its actual source labels')
                    report['fresh_independent_integer_replay'] = verify_pair_cut(Z, proof)
                    report['exact_cut'] = proof
                    report['exact_cut_kind']='pair'
                    report['status'] = 'saved_LP_survivor_excluded_for_ANY_real_centered_bridge'
                    break
                atomic_json(output, report)
        finally:
            oracle.close()
    if report['exact_cut'] is None:
        report['status'] = 'no_exact_pair_cut_in_THIS_bounded_probe_NOT_feasibility_or_infeasibility'
    report.update(seconds=time.monotonic()-started, oracle_seconds=time.monotonic()-search_started)
    atomic_json(output, report)
    print('PAIR_DISCRIMINATOR', modulus, report['status'], 'pairs', len(report['attempts']),
          'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--checkpoint',type=Path);p.add_argument('--propagate',action='store_true')
    a = p.parse_args()
    run(a.output.resolve(), a.modulus,checkpoint=a.checkpoint,propagate=a.propagate)
