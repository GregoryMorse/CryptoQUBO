"""Certify ONLY uncovered cases from the solve-free family audit.

Each LP ray is independently replayed with Python integer column sums.
Native negatives/timeouts without a checked ray remain unresolved.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.integer_count_range import prepare
from compiler.warm_threshold_bank import ThresholdBank
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, SHARED_CATALOG


def run(output):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound missing-certificate continuation required')
    started = time.monotonic(); base = ROOT/'research_results/compact_campaign_20261001'
    audit_path = base/'round2234/audit.json'; audit = json.loads(audit_path.read_bytes())
    current, parent, B, carry, _counts = source(32768); n = parent['variables']
    if audit['parent_fingerprint'] != inverse_leaf_fingerprint(parent) or audit.get('seconds') is None:
        raise ValueError('terminal audit belongs to another parent')
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); forms = audit['prefix_forms']
    full = (1 << len(B))-1; physical = [full, *map(pack, B.T)]; affine = BinarySpan(tuple(physical)); known = {}
    for f in forms:
        S = A @ np.asarray(f, dtype=np.int64)
        if np.any((S < 0) | (S > 3)):
            raise ValueError('literal prefix lost its complete-care range')
        col = pack(S//2); label = affine.reduce(col)[0]
        if label:
            known.setdefault(label, col)
    cases = {'whole_carry': carry}
    cases.update({f'physical_phase_{i}': carry ^ physical[i+1] for i in range(n)})
    cases.update({f'known_count_{i}': carry ^ col for i, col in enumerate(known.values())})
    missing = audit['uncovered']; descriptors = [(r['prefix_index'], r['name'], r['gamma']) for r in missing]
    if (len(set(descriptors)) != len(descriptors)
            or audit['dense_cases']+audit['sparse_cases']+len(missing) != audit['label_cases']
            or sum(r['uncovered'] for r in audit['records']) != len(missing)):
        raise ValueError('audit coverage accounting is inconsistent')
    groups = {}
    for index, name, gamma in descriptors:
        if not 0 <= index < len(forms) or name not in cases or gamma not in (0, 1):
            raise ValueError('invalid missing-case descriptor')
        groups.setdefault(index, []).append((name, gamma))
    report = dict(status='missing_threshold_certificates_running',
        parent_fingerprint=inverse_leaf_fingerprint(parent), source_catalog_sha256=EXPECTED,
        predecessor_audit_sha256=sha(audit_path), predecessor_label_cases=audit['label_cases'],
        predecessor_independently_verified_cases=audit['dense_cases']+audit['sparse_cases'],
        missing_cases_declared=len(missing), records=[], positive=None,
        catalog_mutated=False, uniform_linear_compiler_proved=False, scope=audit['scope'])
    atomic_json(output, report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for index, members in groups.items():
            h_values = (A @ np.asarray(forms[index], dtype=np.int64))//2; h = pack(h_values)
            problem = prepare(np.column_stack((B, h_values))); features = problem['A']
            bank = ThresholdBank(problem, env)
            try:
                for name, gamma in members:
                    if time.monotonic()-started >= 180:
                        break
                    truth = cases[name] ^ (h if gamma else 0); truth = min(truth, truth ^ full)
                    H = np.unpackbits(np.frombuffer(truth.to_bytes((len(B)+7)//8, 'little'), dtype=np.uint8),
                                      bitorder='little')[:len(B)].astype(np.int64)
                    result = bank.solve(H, seconds=.8)
                    row = dict(prefix_index=index, name=name, gamma=gamma,
                               native_solver_status=result['native_solver_status'], exact_certificate=None)
                    proof = result.get('threshold_trade')
                    if proof is not None:
                        indices, weights = proof['indices'], proof['signed_coefficients']
                        if sum(weights) or any(w*(2*int(H[i])-1) >= 0 for i, w in zip(indices, weights)):
                            raise ValueError('new ray has incorrect exact label signs')
                        if any(sum(w*int(features[i, j]) for i, w in zip(indices, weights))
                               for j in range(features.shape[1])):
                            raise ValueError('new ray failed independent Python-integer replay')
                        row['exact_certificate'] = proof
                    elif result['count_form'] is not None:
                        report['positive'] = dict(prefix_index=index, name=name, gamma=gamma, result=result,
                            physical_output_cost=1+result['output_bits'],
                            NOTE='Retained count,phase and portable proof still required;not a catalog entry')
                    report['records'].append(row); atomic_json(output, report)
                    if report['positive'] is not None:
                        break
            finally:
                bank.close()
            if report['positive'] is not None or time.monotonic()-started >= 180:
                break
    certified = sum(r['exact_certificate'] is not None for r in report['records'])
    all_certified = len(report['records']) == len(missing) == certified
    report.update(status=('exact_DECLARED_count_top_family_fully_certified'
                          if all_certified else 'missing_certificate_cases_NOT_fully_closed'),
        missing_cases_certified=certified,
        total_declared_label_cases_certified=report['predecessor_independently_verified_cases']+certified,
        ALL_declared_cases_exactly_certified=all_certified,
        seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('THRESHOLD_FINISH', report['status'], 'new', certified, '/', len(missing), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); run(a.output.resolve())
