"""Lower a verified finite cell lift back into a standalone count program.

Insert the new high free input BEFORE physical carry states. Rebuild every
count root and transport both decoders by the exact coordinate permutation.
No solver, native-cube expansion, or assumed all-width recurrence is used.
"""
import copy
from compiler.affine_count_circuit import CountBuilder, expression, literal, verify
from compiler.zero_chart_dyadic_lift import verify_composition
from sat_qubo.shared_inverse_leaf import restrict_coefficients, metrics


def lower(parent, child):
    composition = verify_composition(parent, child)
    program = parent['affine_count_dag']
    free = program['free_inputs']; old = parent['variables']; n = child['variables']
    if free >= 13:
        raise ValueError('finite count-program input guard exceeded')
    builder = CountBuilder(free + 1)
    mapping = {i: i if i < free else i + 1 for i in range(old)}
    mapping[n - 1] = free
    mapping.update({old + j: old + j + 1 for j in range(len(child['lift_cells']))})
    if set(mapping) != set(range(n)) or set(mapping.values()) != set(range(n)):
        raise ValueError('dyadic count lift is not an exact coordinate permutation')
    for gate in program['gates']:
        incoming = [expression(p['constant'], ((mapping[i], v) for i, v in p['terms'])) for p in gate['inputs']]
        _, carries = builder.count(incoming)
        if [p['terms'][0][0] for p in carries] != [mapping[i] for i in gate['carry_axes']]:
            raise ValueError('parent count digits are not in canonical builder order')
    for j, cell in enumerate(child['lift_cells']):
        incoming = [literal(expression(0, [(mapping[i], 1)]), cell['phase'] >> k & 1)
            for k, i in enumerate(cell['inputs'])]
        _, carries = builder.count(incoming)
        if len(carries) != 1 or carries[0]['terms'][0][0] != mapping[old + j]:
            raise ValueError('lift cell count digit order changed')
    point = copy.deepcopy(child)
    point['coefficients'] = list(restrict_coefficients(child['coefficients'],
        [(mapping[i], 0, 1) for i in range(n)], n))
    if point['coefficients'] != builder.coefficients() or builder.width != n:
        raise ValueError('whole permuted lifted energy is not the declared count-root sum')
    for side in ('left', 'right'):
        weights = [0] * n
        for i, v in enumerate(child[side + '_weights']):
            weights[mapping[i]] = v
        point[side + '_weights'] = weights
    point.update(affine_count_dag=builder.proof_program(),
        construction='verified_finite_parent_cell_lift_lowered_to_integer_count_DAG',
        source_variables=parent.get('source_variables', old),
        count_lift_coordinate_permutation=[mapping[i] for i in range(n)],
        source_composition_receipt=composition)
    point['verification'] = verify(point)
    point['metrics'] = metrics(point)
    return point
