"""Replace several old count states by one fresh cell against their observable.

The full integer module, including even torsion, decides scalar readout
closure. A GF(2) leading-signature test is only a necessary filter; zero
parity signatures explicitly go to the full torsion-aware test.
"""
import copy
import itertools
import time
import numpy as np
from compiler.affine_count_circuit import expression, literal, add, scale
from compiler.boolean_readout_module import packed, unpacked
from compiler.count_state_retirement import trial, make_point


def wire_bank(module, builder, maximum_wires=64):
    """Expose physical ports, count parity, and exact shared-control muxes."""
    mask = (1 << module.count) - 1; bank = []; known = set()
    def append(part, origin):
        values = np.full(module.count, part['constant'], dtype=np.int64)
        for i, v in part['terms']:
            values += module.matrix[:, i + 1] * v
        if np.any((values != 0) & (values != 1)):
            raise ValueError('virtual wire is not Boolean on the complete count-zero chart')
        col = packed(values); key = min(col, mask ^ col)
        if key and key not in known and len(bank) < maximum_wires:
            known.add(key); bank.append(dict(expression=part, column=col, origin=origin))
    for i in range(module.variables):
        append(expression(0, [(i, 1)]), dict(physical_axis=i))
    for gate in builder.gates:
        append(gate['residual'], dict(count_parity_axes=gate['carry_axes']))
    def key(part):
        return part['constant'], tuple(map(tuple, part['terms']))
    for first, second in itertools.combinations(builder.gates, 2):
        if len(first['inputs']) != 3 or len(second['inputs']) != 3:
            continue
        a = {key(p): p for p in first['inputs']}; b = {key(p): p for p in second['inputs']}
        if len(a) != 3 or len(b) != 3 or len(a.keys() & b.keys()) != 2:
            continue
        u = expression(0, [(first['carry_axes'][0], 1)])
        v = expression(0, [(second['carry_axes'][0], 1)])
        left = a[next(iter(a.keys() - b.keys()))]; right = b[next(iter(b.keys() - a.keys()))]
        append(add(left, scale(u, -1), v), dict(equal_mux_carries=[first['carry_axes'][0], second['carry_axes'][0]]))
        append(add(right, scale(v, -1), u), dict(equal_mux_carries=[second['carry_axes'][0], first['carry_axes'][0]]))
    return bank


def cells(module, builder):
    wires = wire_bank(module, builder)
    columns = [w['column'] for w in wires]; mask = (1 << module.count) - 1; seen = set()
    for size in (2, 3):
        for inputs in itertools.combinations(range(len(wires)), size):
            for phase in range(1 << size):
                if size == 3 and phase & 1:
                    continue
                values = [columns[i] ^ (mask if phase >> j & 1 else 0) for j, i in enumerate(inputs)]
                col = values[0] & values[1]
                if size == 3:
                    col |= (values[0] & values[2]) | (values[1] & values[2])
                key = min(col, mask ^ col)
                if key in seen or key == 0:
                    continue
                seen.add(key)
                yield dict(inputs=[wires[i]['expression'] for i in inputs],
                    origins=[wires[i]['origin'] for i in inputs], phase=phase,
                    kind='majority' if size == 3 else 'and', column=col)


def repair(source, forced, *, deadline=None, maximum_variables=None, stop_after=1):
    row = trial(source, forced, return_context=True)
    if row.get('candidate') is not None:
        return dict(status='already_refitted_without_new_cell', records=[row], cells_tested=0)
    context = row.pop('_context', None)
    if context is None:
        return dict(status=row['status'], records=[], cells_tested=0)
    module = context['module']; r = source['modulus'].bit_length() - 1
    t = row['represented_low_bits']; target_low = packed((context['residual'] >> t) & 1)
    report = dict(status='finite_one_cell_replacement_exhausted', records=[], cells_tested=0,
        leading_filter_passed=0, zero_parity_torsion_checks=0, represented_low_bits=t,
        source_interventions=sorted(forced.items()), global_infeasibility_proved=False)
    maximum_variables = source['variables'] - 1 if maximum_variables is None else maximum_variables
    if context['builder'].width + 1 > maximum_variables:
        report['status'] = 'no_variable_gain_in_this_one_cell_window'; return report
    report['available_physical_and_virtual_wires'] = len(wire_bank(module, context['builder']))
    for cell in cells(module, context['builder']):
        if deadline is not None and time.monotonic() >= deadline:
            report['status'] = 'finite_one_cell_replacement_deadline'; break
        report['cells_tested'] += 1
        parity = module.parity_signature(cell['column'])
        if parity and parity != target_low:
            continue
        report['leading_filter_passed'] += 1
        report['zero_parity_torsion_checks'] += int(parity == 0)
        weight = module.scalar_extension(cell['column'], context['residual'])
        if weight is None:
            continue
        rest = (context['target'] - weight * unpacked(cell['column'], module.count)) % module.modulus
        coefficients = module.coefficients(rest)
        if np.any(module.residual(rest)):
            raise AssertionError('full scalar extension failed the independent integer readout identity')
        builder = copy.deepcopy(context['builder'])
        inputs = [literal(part, cell['phase'] >> j & 1) for j, part in enumerate(cell['inputs'])]
        builder.count(inputs)
        result = make_point(source, builder, context['right'], (*coefficients, weight), forced)
        if result.get('candidate') is None:
            continue
        point = result['candidate']
        point.update(construction='collective_count_retirement_and_new_cell_observable_refit',
            replacement_cell={k: v for k, v in cell.items() if k != 'column'},
            new_cell_decoder_weight=weight, replaced_prefix_bits=t)
        report['records'].append(dict(candidate=point, forced_source_states=sorted(forced.items()),
            replacement_cell=point['replacement_cell'], new_cell_decoder_weight=weight))
        if len(report['records']) >= stop_after:
            report['status'] = 'finite_collective_count_replacement_verified'; break
    return report
