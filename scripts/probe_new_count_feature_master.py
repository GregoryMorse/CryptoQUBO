"""Cold heldout-primitive calibration,then bounded actual-parent discovery."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.new_count_feature_master import solve
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack
from scripts.current_cell_source import load, EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output, resume_source=None):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound unknown-count experiment required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != 5
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all five exact mod4/height/cold/matching/resume controls required')
    started = time.monotonic()
    state = load(32768)
    B, A = state['B'], state['A']
    problem = prepare(B)
    report = dict(status='new_primitive_cold_calibrations_running', source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(state['parent']), source_files_sha256=state['source_hashes'],
        complete_parent_rows=len(B), parent_variables=B.shape[1], minor_denominator=problem['denominator'],
        calibrations=[], frontier=None, functional_candidate=None, new_leaf=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Joint unrestricted NEWinteger-affine0..3count plusthree selectedoldcounts. '
              'Cold heldout-count recovery gates frontier. ANYgroupfunction+ANYoldphase;functionalpointNOTQUBO.')
    atomic_json(output, report)
    reference = state['payload']['forms']
    if len(reference) != 7:
        raise ValueError('expected seven independent current count states')
    previous = json.loads(resume_source.read_bytes()) if resume_source else None
    if previous and (previous['parent_fingerprint'] != report['parent_fingerprint']
                     or previous['source_catalog_sha256'] != EXPECTED):
        raise ValueError('continuation source uses another actual parent')
    report['resume_source_sha256'] = sha(resume_source) if resume_source else None
    for teacher_index, axes in enumerate(((0, 1, 2, 3), (3, 4, 5, 6))):
        forms = [reference[i] for i in axes]
        high = [(A @ np.asarray(f, dtype=np.int64))//2 for f in forms]
        H = np.bitwise_xor.reduce(np.asarray(high), axis=0) ^ B[:, 0] ^ B[:, -1]
        resume = None
        if previous:
            case = previous['calibrations'][teacher_index]
            if case['teacher_current_count_indices'] != list(axes):
                raise ValueError('teacher continuation labels changed')
            resume = case['result']
            canon = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
            if set(map(tuple, resume['known_count_forms'])) != {canon(f) for f in forms[:3]}:
                raise ValueError('teacher continuation bank changed')
        result = solve(problem, B, pack(H), forms[:3], retained=3,
            seconds=30 if previous else 14, maximum_rows=1024 if previous else 512, resume=resume)
        report['calibrations'].append(dict(teacher_current_count_indices=list(axes),
            reference_new_count_held_out_of_search_bank=True, reference_form_NOT_seeded=True, result=result))
        atomic_json(output, report)
    if not all(c['result']['point'] is not None for c in report['calibrations']):
        report.update(status='cold_actual_parent_NEWcount_recovery_unresolved_FRONTIER_SKIPPED',
                      seconds=time.monotonic()-started)
        atomic_json(output, report)
        print('NEW_COUNT_FEATURE', report['status'],
            [c['result']['status'] for c in report['calibrations']], flush=True)
        return
    seeds_path = ROOT/'research_results/compact_campaign_20261001/round2284/features.json'
    saved = json.loads(seeds_path.read_bytes())
    if saved['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent']):
        raise ValueError('seed residuals use a different full parent chart')
    seeds = []
    for cut in saved['cases'][0]['result']['trades'][:24]:
        rows = cut['rows']
        pairs = cut.get('paired_original_rows') or [rows[j:j+2] for j in range(0, len(rows), 2)]
        seeds.append(dict(rows=rows, pairs=pairs))
    report.update(status='new_count_frontier_running', seed_matching_source_sha256=sha(seeds_path))
    atomic_json(output, report)
    transferable = sorted({r for c in report['calibrations'] for r in c['result']['encoded_height_rows']})
    if len(transferable) > 768:
        transferable = [transferable[i] for i in np.linspace(0, len(transferable)-1, 768, dtype=int)]
    result = solve(problem, B, state['carry'], [list(f['form']) for f in state['fields']],
        retained=3, seconds=65, maximum_rows=1024, seed_matchings=seeds,
        initial_height_rows=transferable)
    report['frontier'] = result
    report['functional_candidate'] = result['point']
    report.update(status=('FULL_CARE_NEWprimitive_relation_NEEDS_local_QUBO' if result['point'] else
                          'new_count_frontier_unresolved_NOT_excluded'), seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('NEW_COUNT_FEATURE', report['status'], 'frontier', result['status'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--resume-source', type=Path)
    a = p.parse_args()
    run(a.output.resolve(), a.resume_source.resolve() if a.resume_source else None)
