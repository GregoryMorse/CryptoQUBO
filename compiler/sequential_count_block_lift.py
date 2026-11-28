"""Exact composition of sequential unique binary-count blocks.

Blocks consume integer-affine expressions of parent and EARLIER new ports.
P(S-2u[-4v]) has unique output digits if S lies in0..3[0..7] on the
complete preceding zero graph. The atom sum is globally nonnegative even
off that graph. This module replays composition,not a uniform recurrence.
"""
import copy
from itertools import combinations
from compiler.affine_count_circuit import expression
from compiler.butterfly_rewriter import program_for
from compiler.certified_cell_program import coefficients, verify_leaf_program
from compiler.zero_chart_dyadic_lift import chart, energy
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, residues


def counter_gate_blocks(old, counter_form, kind, phase, wire_form, remaining):
    """Topological counter(u,v),then one AND/MAJ output,then old counts."""
    inputs = {'and_uv': ('u', 'v'), 'and_uw': ('u', 'w'),
              'and_vw': ('v', 'w'), 'majority': ('u', 'v', 'w')}
    if (type(old) is not int or not 1 <= old <= 40 or kind not in inputs
            or type(phase) is not int or not 0 <= phase < 1 << len(inputs[kind])
            or len(counter_form) != old+1 or len(wire_form) != old+1):
        raise ValueError('aligned reviewed counter/gate inputs required')
    u = [0]*(old+3); u[old+1] = 1
    v = [0]*(old+3); v[old+2] = 1
    aliases = dict(u=u, v=v, w=[*wire_form, 0, 0])
    parts = [aliases[name] for name in inputs[kind]]
    parts = [[1-p[0], *[-w for w in p[1:]]] if phase >> j & 1 else p for j, p in enumerate(parts)]
    blocks = [dict(form=list(counter_form), weights=[2, 4]),
              dict(form=[sum(p[i] for p in parts) for i in range(old+3)], weights=[2])]
    available = old+3
    for form in remaining:
        if len(form) != old+1:
            raise ValueError('old-state forms must reference only original parent ports')
        blocks.append(dict(form=[*form, *([0]*(available-old))], weights=[2])); available += 1
    return blocks


def construct(parent, blocks, phase):
    old, m = parent['variables'], parent['modulus']
    if (type(old) is not int or not 1 <= old <= 40 or type(m) is not int
            or not 4 <= m <= 16384 or m & (m-1) or parent['target'] != 1
            or not isinstance(blocks, list) or not 1 <= len(blocks) <= 8
            or len(phase) != old+1 or any(type(v) is not int or v not in (0, 1) for v in phase)):
        raise ValueError('bounded sequential binary-count lift required')
    axis = old
    for block in blocks:
        if set(block) != {'form', 'weights'} or block['weights'] not in ([2], [2, 4]):
            raise ValueError('reviewed one/two-output binary-count block required')
        form = block['form']
        if (len(form) != axis+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**40):
            raise ValueError('block form may use only parent and earlier output ports')
        axis += len(block['weights'])
    n = axis+1
    if n > 48:
        raise ValueError('bounded sequential child width exceeded')
    program = copy.deepcopy(program_for(parent)); program['variables'] = n; axis = old
    parent_fp = inverse_leaf_fingerprint(parent)
    for j, block in enumerate(blocks):
        terms = [(i, v) for i, v in enumerate(block['form'][1:]) if v]
        terms += [(axis+i, -w) for i, w in enumerate(block['weights'])]
        program['atoms'].append(dict(id='sequential_count:'+parent_fp[:24]+':'+str(j),
            kind='integer_root', form=expression(block['form'][0], terms)))
        axis += len(block['weights'])
    point = dict(modulus=2*m, target=1, variables=n,
        coefficients=coefficients(program), certified_cell_program=program,
        left_offset=(parent['left_offset']+m*phase[0]) % (2*m),
        left_weights=[*(w+m*p for w, p in zip(parent['left_weights'], phase[1:])), *([m]*(n-old))],
        right_offset=parent['right_offset'], right_weights=[*parent['right_weights'], *([0]*(n-old-1)), m],
        parent_fingerprint=parent_fp, sequential_count_blocks=copy.deepcopy(blocks),
        affine_high_lift_phase=list(phase), construction='sequential_unique_binary_count_block_lift',
        interface='two_overlapping_linear_residue_decoders', uniform_linear_recurrence_proved=False)
    point['auxiliary_bits'] = sum(not a and not b for a, b in zip(point['left_weights'], point['right_weights']))
    return point


def verify(parent, child):
    blocks = child['sequential_count_blocks']; expected = construct(parent, blocks, child['affine_high_lift_phase'])
    if (child['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or inverse_leaf_fingerprint(expected) != inverse_leaf_fingerprint(child)
            or expected['certified_cell_program'] != child['certified_cell_program']):
        raise ValueError('sequential count polynomial, decoder or program changed')
    verify_leaf_program(child); old, n = parent['variables'], child['variables']
    points = [0, *(1 << i for i in range(n)), *((1 << i) | (1 << j) for i, j in combinations(range(n), 2))]
    for word in points:
        actual = energy(parent['coefficients'], old, word & ((1 << old)-1)); axis = old
        for block in blocks:
            S = block['form'][0]+sum(v*(word >> i & 1) for i, v in enumerate(block['form'][1:]))
            residual = S-sum(w*(word >> (axis+j) & 1) for j, w in enumerate(block['weights']))
            actual += residual*(residual-1)//2; axis += len(block['weights'])
        if actual != energy(child['coefficients'], n, word):
            raise ValueError('independent sequential quadratic-basis identity failed')
    source_zeros, _physical, _carry = chart(parent); zeros = []; covered = set()
    for source_word in source_zeros:
        extension = source_word; axis = old
        for block in blocks:
            S = block['form'][0]+sum(v*(extension >> i & 1) for i, v in enumerate(block['form'][1:]))
            if not 0 <= S < 1 << (len(block['weights'])+1):
                raise ValueError('sequential count is outside its complete preceding zero-graph range')
            for j in range(len(block['weights'])):
                extension |= ((S >> (j+1)) & 1) << (axis+j)
            axis += len(block['weights'])
        for orbit in (0, 1):
            full = extension | (orbit << (n-1))
            x, y = residues(child, [full >> i & 1 for i in range(n)])
            if energy(child['coefficients'], n, full) or x*y % child['modulus'] != 1:
                raise ValueError('sequential count child zero violates arithmetic or energy')
            zeros.append(full); covered.add((x, y))
    if (len(zeros) != len(set(zeros)) or len(zeros) != parent['modulus']
            or covered != {(x, pow(x, -1, child['modulus'])) for x in range(1, child['modulus'], 2)}):
        raise ValueError('sequential count child misses or repeats a unit-pair zero')
    return dict(status='exact_sequential_binary_count_DAG_verified', all_zero_words=sorted(zeros),
        unit_pairs=len(covered), independent_quadratic_basis_points=len(points),
        global_nonnegativity_by_parent_plus_integer_roots=True,
        complete_zero_graph_by_topological_unique_binary_digits=True,
        parent_arithmetic_and_complete_zero_chart_replayed=True, invalid_semantic_gap_lower_bound=1,
        independent_full_child_native_cube_enumerated=False, uniform_linear_recurrence_proved=False)
