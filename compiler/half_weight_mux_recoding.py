"""Exact terminal selector retirement using two majority coordinates.

For Boolean a,d,b,c, equal_mux(a,d,b,c) is b when a=d and c otherwise.
It equals b XOR MAJ(a,d,b) XOR MAJ(a,d,c). A decoder weight m/2
turns this XOR into an ordinary affine sum modulo even m. This is a
constant-size compiler rule, NOT an all-width modular-inverse compiler.
"""
from itertools import combinations, permutations

from compiler.majority_cell_orientation import cell_coefficients, extract_circuit
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def equal_mux(a, d, b, c):
    return b if a == d else c


def recognize(parent, circuit=None):
    """Recognize one unexplained terminal selector on the full source chart.

    Source zero metadata only proposes a rewrite. A separately audited fresh
    gate-sum polynomial is required before publication.
    """
    circuit = extract_circuit(parent) if circuit is None else circuit
    if circuit['source_fingerprint'] != inverse_leaf_fingerprint(parent):
        raise ValueError('source-bound circuit required')
    if len(circuit['unresolved_outputs']) != 1:
        raise ValueError('exactly one unresolved output required')
    output = circuit['unresolved_outputs'][0]
    m, n = parent['modulus'], parent['variables']
    if (m % 2 or parent['left_weights'][output] != m // 2
            or parent['right_weights'][output]):
        raise ValueError('terminal half-modulus left-only weight required')
    if any(output in cell['inputs'] for cell in circuit['cells']):
        raise ValueError('cannot retire a coordinate with descendants')
    zeros = parent['verification']['all_zero_words']
    mask = (1 << len(zeros)) - 1
    columns = [sum(((w >> i) & 1) << j for j, w in enumerate(zeros)) for i in range(n)]
    available = [i for i in range(n) if i != output]
    for support in combinations(available, 4):
        # Exchanging a,d is immaterial; keep one canonical ordering.
        for a, d, b, c in permutations(support):
            if a > d:
                continue
            unequal = columns[a] ^ columns[d]
            value = (columns[b] & (mask ^ unequal)) | (columns[c] & unequal)
            if value == columns[output]:
                return dict(output=output, controls=[a, d], choices=[b, c],
                    complete_source_rows=len(zeros), source_fingerprint=inverse_leaf_fingerprint(parent))
    return None


def compile_recoding(parent, rule, circuit=None):
    """Fresh nonnegative cell-sum energy and exact half-weight readout map.

    Old selector y is removed. New u=MAJ(a,d,b), v=MAJ(a,d,c) replace it;
    its decoder contribution (m/2)*y becomes (m/2)*(b+u+v) mod m.
    No substitution of a cubic XOR into the old quadratic energy is made.
    """
    circuit = extract_circuit(parent) if circuit is None else circuit
    if (rule['source_fingerprint'] != inverse_leaf_fingerprint(parent)
            or circuit['source_fingerprint'] != inverse_leaf_fingerprint(parent)):
        raise ValueError('recoding provenance mismatch')
    old = rule['output']
    a, d = rule['controls']; b, c = rule['choices']
    m, n = parent['modulus'], parent['variables']
    if (m % 2 or parent['left_weights'][old] != m // 2
            or parent['right_weights'][old] or circuit['unresolved_outputs'] != [old]
            or len({old, a, d, b, c}) != 5
            or any(i not in range(n) for i in (old, a, d, b, c))
            or any(old in cell['inputs'] for cell in circuit['cells'])):
        raise ValueError('reviewed terminal half-weight selector contract required')
    zeros = parent['verification']['all_zero_words']
    for w in zeros:
        if (w >> old & 1) != equal_mux(w >> a & 1, w >> d & 1, w >> b & 1, w >> c & 1):
            raise ValueError('selector does not match every source row')
    retained = [i for i in range(n) if i != old]
    remap = {i: j for j, i in enumerate(retained)}
    u, v = n - 1, n
    cells = [dict(output=remap[cell['output']], inputs=[remap[i] for i in cell['inputs']],
                  phase=cell['phase']) for cell in circuit['cells']]
    cells += [dict(output=u, inputs=[remap[a], remap[d], remap[b]], phase=0),
              dict(output=v, inputs=[remap[a], remap[d], remap[c]], phase=0)]
    left = [parent['left_weights'][i] for i in retained] + [m // 2, m // 2]
    right = [parent['right_weights'][i] for i in retained] + [0, 0]
    left[remap[b]] = (left[remap[b]] + m // 2) % m
    if any(not x and not y for x, y in zip(left, right)):
        raise ValueError('recoding created a hidden auxiliary')
    width = 1 + (n + 1) + (n + 1) * n // 2
    q = [0] * width
    for cell in cells:
        q = [x + y for x, y in zip(q, cell_coefficients(n + 1, cell['output'], cell['inputs'], cell['phase']))]
    candidate = dict(modulus=m, target=1, variables=n + 1, auxiliary_bits=0,
        left_offset=parent['left_offset'], right_offset=parent['right_offset'],
        left_weights=left, right_weights=right, coefficients=q,
        interface='two_overlapping_linear_residue_decoders', legacy_disjoint_radix_entry=False,
        source_variables=n, source_variable_count_meaning='shared parent width before one-coordinate selector expansion',
        construction='terminal_half_weight_equal_selector_to_two_MAJ3_cells',
        selector_recoding=rule, uniform_linear_recurrence_proved=False, global_minimality_proved=False)
    used = {i for cell in cells for i in cell['inputs']}
    new_circuit = dict(input_axes=[remap[i] for i in circuit['input_axes']], cells=cells,
        unresolved_outputs=[], terminal_outputs=[cell['output'] for cell in cells if cell['output'] not in used],
        source_fingerprint=inverse_leaf_fingerprint(candidate),
        complete_source_zero_words=len(zeros), greedy_recognition_is_NOT_exhaustive=True)
    return candidate, new_circuit
