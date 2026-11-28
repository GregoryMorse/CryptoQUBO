"""Bounded first count-geometry experiments on the certified 32768 chart."""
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
from scripts.refreshed_count_source import load, EXPECTED, CURRENT_FP
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from compiler.streamed_count_context import prepare_leaf, summarize, solve, StreamedCountRangeOracle
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(output, *, wider=False):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests', 0)) for s in suites) < 10
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('fresh source epoch and all streamed exact controls required')
    started = time.monotonic()
    state = load()
    leaf = state['leaf']
    if inverse_leaf_fingerprint(leaf) != CURRENT_FP:
        raise ValueError('current42 source changed')
    payload = leaf['affine_port_lift']
    if payload.get('coordinate_complement', 0) or payload.get('post_transforms'):
        raise ValueError('inherited forms need reviewed coordinate transport')
    old, n = state['n'], leaf['variables']
    inherited = [[*f['form'], *([0]*(n-old))] for f in state['fields']]
    c = prepare_leaf(leaf)
    summary = summarize(c, inherited)
    # Restore all variants for later coefficient optimization. For at-most
    # feasibility retain one representative per nonzero high-bit coset only.
    bank = {}
    for f in inherited:
        values = c['A']@np.asarray(f, dtype=np.int64)
        syndrome = c['affine'].reduce(pack(values//2))[0]
        if syndrome:
            score = (max(map(abs, f)), sum(map(abs, f)), tuple(f))
            if syndrome not in bank or score < bank[syndrome][0]:
                bank[syndrome] = (score, f)
    forms = [entry[1] for entry in bank.values()]
    report = dict(status='streamed_next_width_context_verified_search_running',
        source_catalog_sha256=EXPECTED, source_fingerprint=CURRENT_FP,
        preparation=summary, source_hashes=state['source_hashes'],
        feasibility_class_representatives=len(forms),
        coefficient_variants_preserved_for_later_polish=inherited,
        cases=[], catalog_mutated=False, useful_candidate=None,
        uniform_linear_compiler_proved=False, next_width_QUBO_constructed=False)
    atomic_json(output, report)
    print('STREAMED_CONTEXT', json.dumps(summary), flush=True)
    if not forms:
        forms = [[0]+[int(i < 2) for i in range(n)]]
    package = ROOT/'tool_envs/cryptominisat_20261026'
    D = c['problem']['denominator']
    if D > 16 or D & (D-1):
        report.update(status='streamed_minor_NEEDS_other_divisibility_oracle', seconds=time.monotonic()-started)
        atomic_json(output, report)
        return
    cases = ((4,2,16), (5,1,20), (6,0,24), (4,3,16), (5,2,20), (6,1,24),
             (7,0,28), (4,4,16), (5,3,20), (6,2,24), (7,1,28), (8,0,32)) if wider else (
             (1,5,12), (2,4,18), (3,3,30), (1,6,12), (2,5,18), (3,4,30))
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for new, retained, seconds in cases:
            result = solve(c, forms, retained=retained, new_outputs=new, seconds=seconds,
                range_seconds=3, native_package=package, range_oracle=oracle)
            report['cases'].append(dict(new_outputs=new, retained_limit=retained,
                total_count_output_limit=new+retained, child_variable_limit=n+new+retained+1,
                synthesis=result))
            atomic_json(output, report)
            print('STREAMED_CASE', new, retained, result['status'], result['seconds'], flush=True)
            if result['point'] is not None:
                point = result['point']
                truth = 0
                for f in point['count_forms']:
                    values = c['A']@np.asarray(f, dtype=np.int64)
                    if np.any((values < 0) | (values > 3)):
                        raise ValueError('streamed positive failed original full-care range')
                    truth ^= pack(values//2)
                rem, phase = c['affine'].reduce(c['carry'] ^ truth)
                if rem or point['phase'] != [phase >> i & 1 for i in range(n+1)]:
                    raise ValueError('streamed positive failed independent original carry replay')
                report['verified_count_identity'] = point
                from compiler.streamed_count_dyadic_lift import construct, attach
                from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, metrics
                child = attach(leaf,construct(leaf,point['count_forms'],point['phase']))
                proof = verify_shared_leaf_certificate(child)
                child.update(verification=proof,metrics=metrics(child))
                path = output.parent/'private65536.json'
                atomic_json(path,child)
                report['useful_candidate'] = dict(path=path.relative_to(ROOT).as_posix(),
                    fingerprint=inverse_leaf_fingerprint(child), variables=child['variables'],
                    metrics=metrics(child), fresh_typed_complete_unit_certificate_replayed=True,
                    independent_admission_STILL_required=True)
                report['next_width_QUBO_constructed'] = True
                report['status'] = 'VERIFIED_private_65536_leaf_NEEDS_independent_admission'
                break
        else:
            report['status'] = 'streamed_next_width_bounded_search_NO_point_NOT_global_exclusion'
    report.update(seconds=time.monotonic()-started, catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after'] != EXPECTED:
        raise ValueError('read-only streamed probe unexpectedly changed catalog')
    atomic_json(output, report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--wider', action='store_true')
    args = p.parse_args()
    run(args.output.resolve(),wider=args.wider)
