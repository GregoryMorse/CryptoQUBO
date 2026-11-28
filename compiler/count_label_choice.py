"""Exact additive QUBO costs for independent count-label choices.

Fix a parent zero word. Each count's output complement at that word is
determined by ITS label alone. Thus gauged atom coefficients are additive
across one-hot choices,including diagonals. This builds a COST model;
the caller must verify every label on the complete arithmetic parent care.
"""
import copy
import numpy as np
from compiler.affine_count_circuit import expression
from compiler.certified_cell_program import FORMAT, coefficients, verify_leaf_program
from compiler.zero_chart_dyadic_lift import energy
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def aliases(width, gauge):
    return [(i, gauge >> i & 1, 1-2*(gauge >> i & 1)) for i in range(width)]


def prepare(parent, pools, parent_zero_word):
    old = parent['variables']
    pools = tuple(tuple(tuple(f) for f in group) for group in pools)
    if (type(old) is not int or not 1 <= old <= 40 or not 1 <= len(pools) <= 8
            or old+len(pools)+1 > 48 or any(not 1 <= len(group) <= 32 for group in pools)
            or sum(map(len, pools)) > 256 or type(parent_zero_word) is not int
            or not 0 <= parent_zero_word < 1 << old):
        raise ValueError('bounded aligned independent count-label pools and parent anchor required')
    if any(len(f) != old+1 or any(type(v) is not int for v in f) or sum(map(abs, f)) >= 2**20
           for group in pools for f in group):
        raise ValueError('bounded exact count forms required')
    verify_leaf_program(parent)
    if energy(parent['coefficients'], old, parent_zero_word):
        raise ValueError('coefficient anchor is not an actual parent zero')
    width = old+len(pools)+1
    base_program = copy.deepcopy(parent['certified_cell_program'])
    base_program['variables'] = width
    base = np.asarray(restrict_coefficients(coefficients(base_program),
        aliases(width, parent_zero_word), width), dtype=np.int64)
    columns, groups, output_bits, atoms = [], [], [], []
    for axis, group in enumerate(pools):
        indices = []
        for option, form in enumerate(group):
            value = form[0]+sum(v*(parent_zero_word >> i & 1) for i, v in enumerate(form[1:]))
            if not 0 <= value <= 3:
                raise ValueError('a label is outside0..3 at the chosen parent anchor')
            atom = dict(id='count_choice:'+str(axis)+':'+str(option), kind='integer_root',
                form=expression(form[0], [*( (i, v) for i, v in enumerate(form[1:]) if v), (old+axis, -2)]))
            bit = value//2
            gauge = parent_zero_word | (bit << (old+axis))
            q = coefficients(dict(format=FORMAT, variables=width, atoms=[atom]))
            column = restrict_coefficients(q, aliases(width, gauge), width)
            indices.append(len(columns))
            columns.append(column)
            output_bits.append(bit)
            atoms.append(atom)
        groups.append(indices)
    matrix = np.asarray(columns, dtype=np.int64).T
    if np.max(np.abs(matrix), initial=0)*len(pools)+np.max(np.abs(base), initial=0) >= 2**48:
        raise ValueError('exact additive coefficient model exceeds integer safety bound')
    return dict(parent_variables=old, variables=width, parent_zero_word=parent_zero_word,
        pools=pools, base_program=base_program, base=base, matrix=matrix,
        groups=groups, output_bits=output_bits, atoms=atoms)


def assemble(model, selection):
    if len(selection) != len(model['groups']) or any(type(i) is not int or not 0 <= i < len(g)
            for i, g in zip(selection, model['groups'])):
        raise ValueError('exactly one aligned label option per count required')
    indices = [group[option] for group, option in zip(model['groups'], selection)]
    q = model['base']+model['matrix'][:, indices].sum(axis=1)
    gauge = model['parent_zero_word']
    program = copy.deepcopy(model['base_program'])
    for axis, index in enumerate(indices):
        gauge |= model['output_bits'][index] << (model['parent_variables']+axis)
        program['atoms'].append(copy.deepcopy(model['atoms'][index]))
    independent = restrict_coefficients(coefficients(program), aliases(model['variables'], gauge), model['variables'])
    if not np.array_equal(q, independent):
        raise ValueError('one-hot coefficient addition failed independent whole-program reconstruction')
    return dict(coefficients=list(map(int, q)), gauge=gauge,
        forms=[list(pool[option]) for pool, option in zip(model['pools'], selection)],
        raw_program=program, selected_global_columns=indices)
