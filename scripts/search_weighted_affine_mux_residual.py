"""Solver-free joint Z/8 terminal-residual search on the8192 virtual chart.

Do NOT separately quadratize the two remaining Boolean functions. Only their
weighted sum appears in the decoder. Preserve the exact integer module,
structurally share existing carries, and try one/two additional majority
cells on the resulting Boolean wire alphabet. All positives carry a fresh
whole-polynomial integer-root proof and complete inverse-unit zero graph.
"""
from pathlib import Path
import argparse
import copy
import itertools
import json
import math
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.affine_count_circuit import expression, literal, prune_unused, verify
from compiler.mixed_majority_mux_recognition import recognize, lower_known
from scripts.synthesize_archived8192_cells import source_chart
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan, _column
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from sat_qubo.shared_inverse_leaf import metrics, shared_leaf_rank, inverse_leaf_fingerprint
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.polish_streaming_fixed_leaf import atomic_json


def low_bit_column(integers):
    """Pack residues MODULO TWO, not their nonzero/zero truth values."""
    return sum((int(value) & 1) << row for row, value in enumerate(integers))


def rows(columns, count):
    return tuple(tuple((col >> row) & 1 for col in columns) for row in range(count))


def values(column, count):
    return tuple((column >> row) & 1 for row in range(count))


def scalar_extension(quotient, target_syndrome, column, count):
    signature = quotient.syndrome(values(column, count)); modulus = quotient.modulus
    for weight in range(1, modulus):
        if all(weight * a % modulus == b for a, b in zip(signature, target_syndrome)):
            return weight
    return None


def parity_signature(quotient, packed_columns, column):
    pivot = [(column >> row) & 1 for row in quotient.pivot_rows]
    result = column
    for packed, inverse_row in zip(packed_columns, quotient.inverse_pivot_matrix):
        if sum((a & 1) * b for a, b in zip(inverse_row, pivot)) & 1:
            result ^= packed
    return result


def candidates(wires, columns, excluded, mask, include_and=False):
    seen = set()
    for triple in itertools.combinations([i for i in wires if i not in excluded], 3):
        a, b, c = [columns[i] for i in triple]; truth = (a & b) | (a & c) | (b & c)
        key = min(truth, mask ^ truth)
        if key in seen:
            continue
        seen.add(key)
        yield dict(kind='majority', inputs=list(triple), phase=0, column=truth)
    if include_and:
        for pair in itertools.combinations([i for i in wires if i not in excluded], 2):
            truth = columns[pair[0]] & columns[pair[1]]; key = min(truth, mask ^ truth)
            if key in seen:
                continue
            seen.add(key)
            yield dict(kind='and', inputs=list(pair), phase=0, column=truth)


def emit(builder, wires, gate):
    incoming = [literal(wires[i], gate['phase'] >> j & 1) for j, i in enumerate(gate['inputs'])]
    if gate.get('kind', 'majority') == 'and':
        return builder.count(incoming)[1][0]
    return builder.majority(incoming)


def make_leaf(source, builder, wires, divisor, correction, extra):
    m = source['modulus']; width = builder.width
    leaf = dict(modulus=m, target=1, variables=width, coefficients=builder.coefficients(),
        affine_count_dag=builder.proof_program(), source_variables=source['variables'],
        source_variable_count_meaning='archived shared chart before virtual-wire/joint-residual lowering',
        source_fingerprint=inverse_leaf_fingerprint(source),
        construction='integer_affine_mux_compiler_and_joint_weighted_terminal_residual',
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False, global_minimality_proved=False,
        joint_residual_scale=divisor, additional_majority_cells=extra)
    for side in ('left', 'right'):
        offset = source[side + '_offset']; weights = [0] * width
        for old, wire in wires.items():
            if old >= source['variables']:
                continue
            w = source[side + '_weights'][old]; offset += w * wire['constant']
            for axis, value in wire['terms']:
                weights[axis] += w * value
        if side == 'left':
            offset += divisor * correction[0]
            weights = [a + divisor * b for a, b in zip(weights, correction[1:])]
        leaf[side + '_offset'] = offset % m; leaf[side + '_weights'] = [v % m for v in weights]
    leaf = prune_unused(leaf)
    # Restore active readout participation only for genuinely live internal
    # count bits; dead terminal gates were removed above, not renamed.
    null = [i for i, (a, b) in enumerate(zip(leaf['left_weights'], leaf['right_weights'])) if not a and not b]
    _, linear, pairs = _zero_auxiliary_terms(leaf['coefficients'], leaf['variables'])
    half_orbit = [i for i in range(leaf['affine_count_dag']['free_inputs'])
        if leaf['left_weights'][i] == leaf['right_weights'][i] == m // 2
        and not linear[i] and not any(v for (a, b), v in pairs.items() if i in (a, b))]
    if null and not half_orbit:
        raise ValueError('null live carry cannot be absorbed without a verified free half-unit orbit')
    for i in null:
        leaf['left_weights'][i] = leaf['right_weights'][i] = m // 2
    leaf.update(auxiliary_bits=0, absorbed_decoder_null_count_bits=null)
    leaf.update(verification=verify(leaf), metrics=metrics(leaf))
    return leaf


def run(archive, output, seconds=100, maximum_cells=2, include_and=False):
    if output.exists() or not 1 <= seconds <= 120 or maximum_cells not in (1, 2, 3, 4):
        raise ValueError('fresh finite weighted-residual search report required')
    source = source_chart(archive); recognized = recognize(source)
    builder, wires, physical, columns = lower_known(source, recognized)
    unknown = recognized['unresolved_outputs']; m = source['modulus']; count = len(source['verification']['all_zero_words']); mask = (1 << count) - 1
    if not unknown or any(source['right_weights'][i] for i in unknown):
        raise ValueError('nonempty terminal left-only unresolved weighted sum required')
    divisor = math.gcd(m, *(source['left_weights'][i] for i in unknown)); small = m // divisor
    if not 2 <= small <= 16 or small & (small - 1):
        raise ValueError('small dyadic terminal residual modulus required')
    target = tuple(sum((source['left_weights'][i] // divisor) * ((columns[i] >> row) & 1)
                       for i in unknown) % small for row in range(count))
    packed = (mask, *physical); span = BinarySpan(packed)
    if len(span.basis) != len(packed):
        raise ValueError('full mod2 rank required here; do not discard torsion columns to force it')
    base_matrix = rows(packed, count); quotient = compile_full_rank_power_two_quotient(base_matrix, small)
    syndrome = quotient.syndrome(target); wanted = span.reduce(low_bit_column(target))[0]
    report = dict(status='finite_weighted_affine_mux_residual_in_progress', source_parent=source,
        recognition=recognized, initial_physical_variables=builder.width,
        unresolved_terminal_states=unknown, residual_divisor=divisor, residual_modulus=small,
        full_mod2_rank_checked=True, solver_invoked=False, tested_one_cell=[], tested_two_cell=[],
        tested_three_cell=[], tested_four_cell=[], maximum_added_cells=maximum_cells,
        recursive_scope='strictly advancing independent Hensel steps; full torsion scalar closures also tested',
        partial_torsion_paths_deferred=0, positive_count=0,
        direct_AND2_alphabet_enabled=include_and,
        records=[dict(candidate=None)], public_catalog_mutated=False, uniform_linear_recurrence_proved=False)
    started = time.monotonic(); deadline = started + seconds; excluded = recognized['free_high_axes']
    report['first_cell_candidates'] = 0; best = None; exponent = small.bit_length() - 1
    def depth_of(residual):
        return min(((v & -v).bit_length() - 1 for v in residual if v), default=exponent)
    def visit(current_builder, current_wires, current_columns, packed_columns, q, path):
        nonlocal best
        target_syndrome = q.syndrome(target); before = depth_of(target_syndrome)
        obstruction = sum(((v >> before) & 1) << row for row, v in zip(q.free_rows, target_syndrome))
        for gate in candidates(current_wires, current_columns, excluded, mask, include_and):
            if time.monotonic() >= deadline or report['positive_count'] >= 8:
                return
            signature = parity_signature(q, packed_columns, gate['column'])
            if signature not in (0, obstruction) or (not path and signature == 0):
                continue
            if not path:
                report['first_cell_candidates'] += 1
            cell_signature = q.syndrome(values(gate['column'], count))
            best_depth, best_weight = before, 0
            for weight in range(1, small):
                residual = tuple((a - weight * b) % small for a, b in zip(target_syndrome, cell_signature))
                depth = depth_of(residual)
                if depth > best_depth:
                    best_depth, best_weight = depth, weight
            record = dict(path=[*path, dict(kind=gate['kind'], inputs=gate['inputs'], phase=0)],
                          represented_bits_before=before, represented_bits_after=best_depth,
                          new_weight=best_weight, found=best_depth == exponent)
            report[['tested_one_cell', 'tested_two_cell', 'tested_three_cell', 'tested_four_cell'][len(path)]].append(record)
            if best_depth <= before:
                continue
            updated = copy.deepcopy(current_builder); next_wires = dict(current_wires); next_columns = dict(current_columns)
            signal = emit(updated, current_wires, gate); axis = max(next_columns) + 1
            next_wires[axis] = signal; next_columns[axis] = gate['column']; next_path = record['path']
            if best_depth == exponent:
                rest = tuple((v - best_weight * ((gate['column'] >> row) & 1)) % small for row, v in enumerate(target))
                correction = (*q.coefficients(rest), best_weight)
                point = make_leaf(source, updated, wires, divisor, correction, next_path)
                report['positive_count'] += 1
                if best is None or shared_leaf_rank(point) < shared_leaf_rank(best):
                    best = point
                    print('WEIGHTED_HIT', point['variables'], point['metrics'], next_path, flush=True)
                report['records'][0]['candidate'] = best; atomic_json(output, report)
            elif len(next_path) < maximum_cells:
                if signature == 0:
                    report['partial_torsion_paths_deferred'] += 1
                    continue
                next_packed = (*packed_columns, gate['column'])
                next_q = compile_full_rank_power_two_quotient(rows(next_packed, count), small)
                if depth_of(next_q.syndrome(target)) != best_depth:
                    raise AssertionError('scalar Hensel depth disagrees with exact full-rank quotient')
                visit(updated, next_wires, next_columns, next_packed, next_q, next_path)
    visit(builder, wires, columns, packed, quotient, [])
    report.update(status='finite_weighted_affine_mux_residual_verified' if best else 'finite_weighted_affine_mux_residual_budget_no_positive',
        seconds=time.monotonic() - started)
    report['records'][0]['candidate'] = best; atomic_json(output, report)
    print('WEIGHTED_RESIDUAL', report['status'], 'one', len(report['tested_one_cell']), 'two', len(report['tested_two_cell']), 'three', len(report['tested_three_cell']),
        'best', (best['variables'], best['metrics']) if best else None, flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--seconds', type=float, default=100); p.add_argument('--controls', type=Path, required=True)
    p.add_argument('--maximum-cells', type=int, choices=(1, 2, 3, 4), default=2)
    p.add_argument('--include-and', action='store_true')
    a = p.parse_args()
    import xml.etree.ElementTree as ET
    suites = list(ET.parse(a.controls).getroot().iter('testsuite'))
    if not suites or any(int(s.get('errors', '0')) or int(s.get('failures', '0')) for s in suites):
        raise ValueError('passing affine root and compiler controls required')
    run(a.archive, a.output, a.seconds, a.maximum_cells, a.include_and)
