"""Try the existing direct integer-minor model on ACTUAL timed-out labels.

This is a backend comparison,not another unseeded radix search. Every positive
is independently replayed over the complete typed parent care. MIP infeasible
statuses and timeouts are retained as diagnostics,not exact exclusions.
"""
from pathlib import Path
from itertools import product
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import fit, verify
from compiler.quadratic_carry_chart import prepare_full_care
from compiler.zero_chart_dyadic_lift import chart
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
                                        inverse_leaf_fingerprint, verify_shared_leaf_certificate)


def run(source, output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh unchanged-source count refinement required')
    saved = json.loads(source.read_bytes())
    child = compile_shared_inverse_leaf(32768)
    parent = copy.deepcopy(child['affine_port_lift']['parent'])
    if (saved['source_catalog_sha256'] != EXPECTED
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(parent)
            or saved['target_fingerprint'] != inverse_leaf_fingerprint(child)):
        raise ValueError('only the source-pinned ACTUAL counter survivor frame is accepted')
    parent['verification'] = verify_shared_leaf_certificate(parent)
    words, _, _ = chart(parent); n = parent['variables']
    bits = np.asarray(words, dtype=np.uint64)
    B = ((bits[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    problem = prepare_full_care(B)
    parities = sorted({tuple(d['parity']) for d in saved['search']['counter_count_flattening_diagnostics']
                       if d['form'] is None})
    if len(parities) > 64:
        raise ValueError('finite actual-survivor label budget exceeded')
    report = dict(status='direct_integer_counter_range_refinement_running',
        source_catalog_sha256=EXPECTED, source_fingerprint=inverse_leaf_fingerprint(parent),
        source_receipt_sha256=sha(source), complete_parent_rows=len(B), parent_variables=n,
        exact_minor_denominator=problem['denominator'], required_labels=len(parities),
        verified_count_forms=[], records=[], catalog_mutated=False,
        native_solver_negative_IS_NOT_independently_certified=True)
    atomic_json(output, report); started = time.monotonic()
    import gurobipy as gp
    try:
        with gp.Env(empty=True) as env:
            env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
            control_B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
            control = prepare_full_care(control_B)
            result = fit(control, (1, 1, 1), env, seconds=2, binary_fast_path=False)
            if result['form'] is None or not verify(control, (1, 1, 1), tuple(result['form'])):
                raise ValueError('known three-input count failed direct integer-backend control')
            report['direct_integer_backend_positive_control_verified'] = True
            for parity in parities:
                if time.monotonic()-started >= 65:
                    break
                result = fit(problem, parity, env, seconds=2, binary_fast_path=False)
                if result['form'] is not None:
                    if not verify(problem, parity, tuple(result['form'])):
                        raise ValueError('direct model positive failed independent full-care replay')
                    report['verified_count_forms'].append(result['form'])
                report['records'].append(dict(parity=list(parity), result=result))
                atomic_json(output, report)
            report['status'] = 'finite_direct_integer_counter_range_refinement_finished'
    except gp.GurobiError as error:
        report.update(status='direct_integer_backend_unavailable_NOT_infeasibility',
                      Gurobi_error_number=error.errno)
    report.update(seconds=time.monotonic()-started,
                  all_requested_labels_attempted=len(report['records']) == len(parities))
    atomic_json(output, report)
    print('DIRECT_COUNT_RANGE', report['status'], 'labels', len(report['records']),
          'verified_forms', len(report['verified_count_forms']), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.source, a.output.resolve())
