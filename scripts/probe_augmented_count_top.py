"""Reuse a verified nonlinear count output as an input to a NEW count cell.

Every prefix and every downstream binary count bit is charged. Warm LP
models screen explicit fixed phase/count cases,not all possible circuits.
Stop on a full-care positive for portable public composition,not more runs.
"""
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
from compiler.integer_count_range import prepare
from compiler.prescribed_count_top import fit
from compiler.warm_threshold_bank import ThresholdBank
from compiler.threshold_trade_cache import TradeCache
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, SHARED_CATALOG


def run(modulus, output, *, resume=None):
    import gurobipy as gp
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh source-bound augmented count checkpoint required')
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) < 14
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('all eight warm/fresh LP and count-top controls required')
    started = time.monotonic(); current, parent, B, carry, raw_forms = source(modulus)
    n = parent['variables']; A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    if modulus == 32768:
        high_path = ROOT/'research_results/compact_campaign_20261001/round2208/high_bits.json'
        saved = json.loads(high_path.read_bytes())
        if saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent) or saved['source_catalog_sha256'] != EXPECTED:
            raise ValueError('supplementary literal count forms have another source')
        raw_forms += [v['result']['form'] for v in saved['records'] if v['result']['form'] is not None]
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    forms = sorted(set(map(canonical, raw_forms)),
                   key=lambda f:(max(map(abs, f)), sum(map(abs, f)), sum(v != 0 for v in f), f))
    full = (1 << len(B))-1; physical = [full, *map(pack, B.T)]; affine = BinarySpan(tuple(physical)); known = {}
    for f in forms:
        S = A @ np.asarray(f, dtype=np.int64)
        if np.any((S < 0) | (S > 3)):
            raise ValueError('upstream count failed complete-care range')
        col = pack(S//2); label = affine.reduce(col)[0]
        if label:
            known.setdefault(label, (f, col))
    report = dict(status='augmented_count_top_running', modulus=modulus,
        parent_fingerprint=inverse_leaf_fingerprint(parent), current_fingerprint=inverse_leaf_fingerprint(current),
        source_catalog_sha256=EXPECTED, parent_variables=n, complete_parent_rows=len(B),
        current_child_variables=current['variables'], prefixes_declared=len(forms), prefix_forms=[list(f) for f in forms],
        records=[], best=None, catalog_mutated=False, uniform_linear_compiler_proved=False,
        scope='ONE verified literal count prefix,thenONE general multi-output integer count. '
              'Literal carry,one physical-axis phase,one known-count removal,each prefix carry coefficient0/1. '
              'Not all physical phases,all fresh prefixes,deeper circuits,or arbitrary QUBOs. '
              'Native negative LP/MIP statuses are screens,NOT independent exclusions.')
    atomic_json(output, report)
    completed = set(); priming = set()
    if resume is not None:
        previous = json.loads(resume.read_bytes())
        if (previous['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
                or previous['prefix_forms'] != report['prefix_forms'] or previous['best'] is not None
                or previous.get('seconds') is None or previous['status'] == 'augmented_count_top_running'):
            raise ValueError('terminal source-identical no-gain predecessor required')
        completed = (set(previous.get('previously_completed_prefix_indices', []))
                     | {v['prefix_index'] for v in previous['records'] if v['complete_iterator']})
        if completed:
            priming = {min(completed)}
        report.update(resume_source_sha256=sha(resume), previously_completed_prefix_indices=sorted(completed),
            trade_priming_previously_completed_prefix_indices=sorted(priming))
    requested = [*sorted(priming), *[i for i in range(len(forms)) if i not in completed]]
    report['requested_prefix_indices'] = requested; cache = TradeCache()
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0); env.setParam('ThreadLimit', 1); env.start()
        for index in requested:
            prefix = forms[index]
            if time.monotonic()-started >= 260:
                break
            h_values = (A @ np.asarray(prefix, dtype=np.int64))//2; h = pack(h_values)
            augmented = np.column_stack((B, h_values)); problem = prepare(augmented)
            cases = [('whole_carry', carry, [0]*(n+1), [])]
            for i in range(n):
                phase = [0]*(n+1); phase[i+1] = 1
                cases.append((f'physical_phase_{i}', carry ^ physical[i+1], phase, []))
            for i, (f, col) in enumerate(known.values()):
                cases.append((f'known_count_{i}', carry ^ col, [0]*(n+1), [list(f)]))
            rows = dict(prefix_index=index, prefix_form=list(prefix), minor_denominator=problem['denominator'],
                purpose='trade_priming_only' if index in priming else 'new_or_incomplete_prefix',
                cases_declared=2*len(cases), cases_tested=0, LP_infeasible_screens=0,
                exact_cached_threshold_exclusions=0, exact_native_threshold_exclusions=0,
                exact_class_mean_exclusions=0, class_mean_examples=[],
                warm_LP_seconds=0.,
                exact_separators=0, separator_output_bit_census={}, slab_attempts=[], unresolved_cases=0,
                complete_iterator=False)
            cache.set_features(problem['A']); bank = ThresholdBank(problem, env)
            seen = set(); stop_prefix = False; prefix_started = time.monotonic()
            try:
                for name, base_truth, original_phase, retained in cases:
                    for gamma in (0, 1):
                        if time.monotonic()-started >= 260:
                            stop_prefix = True; break
                        truth = base_truth ^ (h if gamma else 0); phase = original_phase[:]
                        if truth > (truth ^ full):
                            truth ^= full; phase[0] ^= 1
                        if truth in seen:
                            continue
                        seen.add(truth)
                        H = np.unpackbits(np.frombuffer(truth.to_bytes((len(B)+7)//8, 'little'), dtype=np.uint8),
                                          bitorder='little')[:len(B)].astype(np.int64)
                        rows['cases_tested'] += 1
                        key = (name, gamma)
                        exact_cached = cache.find(H, key)
                        if exact_cached is not None:
                            rows['exact_cached_threshold_exclusions'] += 1
                            if exact_cached.get('kind') == 'exact_equal_class_feature_means':
                                rows['exact_class_mean_exclusions'] += 1
                                if len(rows['class_mean_examples']) < 3:
                                    rows['class_mean_examples'].append(dict(name=name, gamma=gamma, certificate=exact_cached))
                            continue
                        answer = bank.solve(H, seconds=.15)
                        rows['warm_LP_seconds'] += answer['seconds']
                        if answer['native_solver_status'] == gp.GRB.INFEASIBLE:
                            rows['LP_infeasible_screens'] += 1
                            if answer.get('threshold_trade') is not None:
                                rows['exact_native_threshold_exclusions'] += 1
                                cache.add(key, answer['threshold_trade'])
                            continue
                        budget = current['variables']-n-3-len(retained)
                        solution = None
                        if answer['count_form'] is not None:
                            bits = answer['output_bits']; rows['exact_separators'] += 1
                            key = str(bits); rows['separator_output_bit_census'][key] = rows['separator_output_bit_census'].get(key, 0)+1
                            if 1 <= bits <= budget:
                                solution = dict(form=answer['count_form'], output_bits=bits, backend='exact_separator_construction')
                        if solution is None and problem['denominator'] == 1:
                            for bits in range(1, min(6, budget)+1):
                                if time.monotonic()-started >= 260:
                                    stop_prefix = True; break
                                attempt = fit(problem, H, output_bits=bits, environment=env, seconds=.8)
                                rows['slab_attempts'].append(dict(name=name, gamma=gamma, result=attempt))
                                if attempt['form'] is not None:
                                    solution = attempt; break
                        if solution is None:
                            rows['unresolved_cases'] += 1
                            continue
                        f = solution['form']; bits = solution['output_bits']; S = problem['A'] @ np.asarray(f, dtype=np.int64)
                        rebuilt = pack(S//(1 << bits)) ^ (h if gamma else 0)
                        retained_truth = np.zeros(len(B), dtype=np.int64)
                        for old in retained:
                            high = (A @ np.asarray(old, dtype=np.int64))//2
                            retained_truth ^= high; rebuilt ^= pack(high)
                        for p, col in zip(phase, physical):
                            if p:
                                rebuilt ^= col
                        if rebuilt != carry:
                            raise ValueError('augmented count top failed independent FULL carry identity')
                        # Independently replay both arithmetic lifts,including
                        # the unused lower count bits and prefix contribution.
                        m = parent['modulus']; q = 1 << bits
                        low_count_parity = np.zeros(len(B), dtype=np.int64)
                        for j in range(1, bits):
                            low_count_parity ^= (S >> j) & 1
                        phase_values = A @ np.asarray(phase, dtype=np.int64)
                        left = parent['left_offset']+B @ np.asarray(parent['left_weights'], dtype=np.int64)
                        right = parent['right_offset']+B @ np.asarray(parent['right_weights'], dtype=np.int64)
                        pairs = set()
                        for orbit in (0, 1):
                            X = (left+m*(phase_values+h_values+low_count_parity+(S//q)+retained_truth+orbit)) % (2*m)
                            Y = (right+m*((1-gamma)*h_values+low_count_parity+orbit)) % (2*m)
                            if np.any(X*Y % (2*m) != 1):
                                raise ValueError('masked sequential arithmetic decoder replay failed')
                            pairs.update(zip(map(int, X), map(int, Y)))
                        if pairs != {(x, pow(x, -1, 2*m)) for x in range(1, 2*m, 2)}:
                            raise ValueError('masked sequential lift misses an inverse unit pair')
                        report.update(status='FULL_CARE_AUGMENTED_COUNT_GAIN_NEEDS_public_typed_composition',
                            best=dict(prefix_index=index, prefix_form=list(prefix), prefix_carry_coefficient=gamma,
                                new_count_form=f, output_bits=bits, retained_counts=retained, phase=phase,
                                physical_output_cost=1+bits+len(retained), circuit_intermediate_outputs=bits,
                                all_physical_outputs_charged=True, complete_carry_identity_verified=True,
                                complete_arithmetic_unit_pairs_verified=len(pairs), backend=solution['backend']),
                            predicted_child_variables=n+1+bits+len(retained)+1)
                        break
                    if report['best'] is not None or stop_prefix:
                        break
                else:
                    rows['complete_iterator'] = True
            finally:
                rows.update(LP_calls=bank.calls, seconds=time.monotonic()-prefix_started)
                bank.close()
            report['records'].append(rows); atomic_json(output, report)
            if report['best'] is not None:
                break
        else:
            report['status'] = 'all_declared_augmented_count_cases_finished_NO_gain_NOT_global_exclusion'
    if report['status'] == 'augmented_count_top_running':
        report['status'] = 'augmented_count_budget_NOT_infeasibility'
    report.update(prefixes_tested=len(report['records']), exact_trade_cache_library=cache.library(),
                  seconds=time.monotonic()-started)
    atomic_json(output, report)
    print('AUGMENTED_COUNT', modulus, report['status'], 'prefixes', len(report['records']),
          '/', len(forms), 'gain', report['best'] is not None, flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus', type=int, choices=(16384, 32768), required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--resume', type=Path)
    a = p.parse_args(); run(a.modulus, a.output.resolve(), resume=a.resume)
