"""Rebuild learned obstructions independently and replay a separate RUP proof."""
from pathlib import Path
from threading import Timer
import argparse
import json
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.feature_relation_certificate import rebuild
from scripts.certify_affine_root_enumeration import replay_rup, explicit_empty_step
from scripts.probe_current_parity_majority_macros import load_source
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG, inverse_leaf_fingerprint


def run(source, output):
    from pysat.solvers import Solver
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound independent feature certificate required')
    data = json.loads(source.read_bytes())
    state = load_source(32768)
    if (data['source_catalog_sha256'] != EXPECTED
            or data['parent_fingerprint'] != inverse_leaf_fingerprint(state['parent'])):
        raise ValueError('feature source changed')
    canonical = lambda f, height: min(tuple(f), (height-f[0], *[-v for v in f[1:]]))
    expected_counts = {canonical(list(f['form']), 3) for f in state['fields']}
    expected_wires = {canonical(list(f['form']), 1) for f in state['wires']}
    report = dict(status='independent_feature_certificates_running', source_sha256=sha(source),
        source_catalog_sha256=EXPECTED, parent_fingerprint=inverse_leaf_fingerprint(state['parent']), cases=[],
        catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='Only the declared count/readout bank and input cardinalities;not allcompactleaves orQUBOs.')
    atomic_json(output, report)
    for case in data['cases']:
        r = case['result']
        if (r['status'] != 'feature_master_native_UNSAT_NOT_independently_certified'
                or set(map(tuple, r['count_forms'])) != expected_counts
                or set(map(tuple, r['wire_forms'])) != (expected_wires if case['Boolean_ports'] else set())):
            raise ValueError('complete native receipt must cover the full exact supplied bank')
        rebuilt = rebuild(state['B'], state['carry'], r)
        clauses = rebuilt.pop('clauses')
        record = dict(Boolean_ports=case['Boolean_ports'], reconstruction=rebuilt,
            status='independent_rebuilt_CNF_UNRESOLVED_NOT_exclusion')
        started = time.monotonic()
        with Solver(name='g4', bootstrap_with=clauses, with_proof=True) as solver:
            timer = Timer(85, solver.interrupt)
            timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
            if answer is True:
                record['status'] = 'rebuilt_CNF_SAT_NOT_exclusion'
            elif answer is False:
                lines = explicit_empty_step(solver.get_proof())
                if len(lines) > 1000000:
                    raise ValueError('finite DRUP replay line guard reached')
                proof = output.parent/f"feature_ports{case['Boolean_ports']}.drup"
                proof.write_text('\n'.join(lines)+'\n', encoding='utf-8')
                record.update(status='independently_verified_finite_feature_relation_exclusion',
                    proof_sha256=sha(proof), independent_RUP=replay_rup(clauses, lines, rebuilt['variables']))
        record['seconds'] = time.monotonic()-started
        report['cases'].append(record)
        atomic_json(output, report)
    report['status'] = ('ALL_finite_feature_exclusions_independently_RUP_verified'
        if all(c['status'] == 'independently_verified_finite_feature_relation_exclusion' for c in report['cases'])
        else 'feature_exclusion_replay_incomplete_NOT_certified')
    atomic_json(output, report)
    print('FEATURE_CERTIFICATE', report['status'],
        [(c['Boolean_ports'], c['reconstruction']['declared_feature_contexts'], c['status']) for c in report['cases']], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    run(a.source.resolve(), a.output.resolve())
