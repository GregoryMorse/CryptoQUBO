"""Joint top-bit cell pairs: neither state must advance a greedy Hensel step."""
from pathlib import Path
import argparse
import copy
import itertools
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.synthesize_archived8192_cells import source_chart
from compiler.mixed_majority_mux_recognition import recognize, lower_known
from scripts.search_weighted_affine_mux_residual import rows, values, candidates, emit, parity_signature, make_leaf
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from sat_qubo.shared_inverse_leaf import shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(archive, output, seconds=80):
    if output.exists() or not 1 <= seconds <= 120:
        raise ValueError('fresh bounded joint top-bit pair report required')
    source = source_chart(archive); recognized = recognize(source)
    builder, wires, physical, columns = lower_known(source, recognized)
    count = len(source['verification']['all_zero_words']); mask = (1 << count) - 1
    if recognized['unresolved_outputs'] != [8, 14] or source['modulus'] != 8192:
        raise ValueError('reviewed two-state8192 weighted terminal residual required')
    target = tuple((4 * ((columns[8] >> row) & 1) + 5 * ((columns[14] >> row) & 1)) % 8 for row in range(count))
    packed = (mask, *physical); quotient = compile_full_rank_power_two_quotient(rows(packed, count), 8)
    report = dict(status='finite_joint_topbit_affine_pair_in_progress', source_parent=source,
        recognition=recognized, records=[], solver_invoked=False, public_catalog_mutated=False,
        uniform_linear_recurrence_proved=False, roots_tested=0, pair_matches=0)
    started = time.monotonic(); deadline = started + seconds; best = None
    initial_obstruction = sum((v & 1) << row for row, v in zip(quotient.free_rows, quotient.syndrome(target)))
    for first in candidates(wires, columns, recognized['free_high_axes'], mask, True):
        if time.monotonic() >= deadline:
            break
        if parity_signature(quotient, packed, first['column']) != initial_obstruction:
            continue
        packed1 = (*packed, first['column']); q1 = compile_full_rank_power_two_quotient(rows(packed1, count), 8)
        if q1.represented_bits(target) != 2:
            continue
        report['roots_tested'] += 1
        b1 = copy.deepcopy(builder); w1 = dict(wires); c1 = dict(columns)
        signal = emit(b1, wires, first); key = max(c1) + 1; w1[key] = signal; c1[key] = first['column']
        obstruction = sum(((v >> 2) & 1) << row for row, v in zip(q1.free_rows, q1.syndrome(target)))
        bank = {}
        for gate in candidates(w1, c1, recognized['free_high_axes'], mask, True):
            signature = parity_signature(q1, packed1, gate['column'])
            if signature:
                bank.setdefault(signature, gate)
        for signature, second in bank.items():
            other = obstruction ^ signature
            if signature >= other or other not in bank:
                continue
            if time.monotonic() >= deadline:
                break
            third = bank[other]; report['pair_matches'] += 1
            # Both coefficients are4: XOR and ordinary sum agree modulo8.
            rest = tuple((v - 4 * (((second['column'] >> row) & 1) + ((third['column'] >> row) & 1))) % 8
                         for row, v in enumerate(target))
            if not q1.contains(rest):
                raise AssertionError('joint leading-bit pair failed exact full Z/8 membership')
            correction = (*q1.coefficients(rest), 4, 4)
            b2 = copy.deepcopy(b1); emit(b2, w1, second); emit(b2, w1, third)
            path = [dict(kind=g['kind'], inputs=g['inputs'], phase=g['phase']) for g in (first, second, third)]
            point = make_leaf(source, b2, wires, 1024, correction, path)
            report['records'].append(dict(candidate=point, recipe=path,
                jointly_closed_top_bit=True, full_integer_module_coefficients=correction))
            if best is None or shared_leaf_rank(point) < shared_leaf_rank(best):
                best = point
            print('JOINT_TOPBIT_HIT', point['variables'], point['metrics'], path, flush=True)
            atomic_json(output, report)
    report.update(status='finite_joint_topbit_affine_pair_verified' if best else 'finite_joint_topbit_affine_pair_no_positive',
        best_candidate=best, seconds=time.monotonic() - started)
    atomic_json(output, report)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=80); p.add_argument('--controls', type=Path, required=True)
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing exact module/root controls required')
    run(a.archive, a.output, a.seconds)
