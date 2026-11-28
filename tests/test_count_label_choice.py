from itertools import product
import numpy as np
import pytest
from compiler.certified_cell_program import FORMAT, coefficients
from compiler.count_label_choice import prepare, assemble
from compiler.zero_chart_dyadic_lift import energy


def parent(atoms=()):
    p = dict(variables=3, certified_cell_program=dict(format=FORMAT, variables=3, atoms=list(atoms)))
    p['coefficients'] = coefficients(p['certified_cell_program'])
    return p


def test_additive_costs_match_direct_integer_roots_for_every_small_cube_point():
    pools = [[[0, 1, 1, 1], [2, -1, -1, 1]], [[0, 1, 1, 0], [2, -1, -1, 0]]]
    for anchor in (0, 1, 3, 7):
        model = prepare(parent(), pools, anchor)
        for choices in product(range(2), repeat=2):
            point = assemble(model, list(choices))
            for word in range(1 << 6):
                raw = word ^ point['gauge']
                expected = 0
                for j, form in enumerate(point['forms']):
                    S = form[0]+sum(v*(raw >> i & 1) for i, v in enumerate(form[1:]))
                    t = S-2*(raw >> (3+j) & 1)
                    expected += t*(t-1)//2
                assert energy(point['coefficients'], 6, word) == expected
            assert energy(point['coefficients'], 6, 0) == 0


def test_nonzero_parent_anchor_and_invalid_label_anchor_are_rejected():
    atom = dict(id='force', kind='integer_root', form=dict(constant=0, terms=[[0, 2]]))
    with pytest.raises(ValueError, match='parent zero'):
        prepare(parent([atom]), [[[0, 1, 1, 1]]], 1)
    with pytest.raises(ValueError, match='at the chosen parent anchor'):
        prepare(parent(), [[[0, 4, 0, 0]]], 1)


def test_group_selection_must_not_reinterpret_global_indices_as_local_options():
    model = prepare(parent(), [[[0, 1, 1, 1]], [[0, 1, 1, 0]]], 0)
    with pytest.raises(ValueError, match='one aligned label'):
        assemble(model, [0, 1])
    with pytest.raises(ValueError, match='one aligned label'):
        assemble(model, [0])
