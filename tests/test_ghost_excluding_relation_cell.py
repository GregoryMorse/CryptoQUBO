from itertools import combinations, product
import numpy as np
import pytest
from scripts.search_ghost_excluding_relation_cell import (
    distinguish_clauses, exact_ray, project, verify_cell,
)
from scripts.search_local_cut_relation_cell import cut_features


def test_projection_hitting_condition_is_exact_for_zero_field_care_aliases():
    width = 5
    selected = (0, 7, 19)
    target = 9
    clauses = distinguish_clauses(selected, target, width)
    for size in range(width + 1):
        for ports in combinations(range(width), size):
            satisfies = all(any(v - 1 in ports for v in clause) for clause in clauses)
            care = {project(w, ports) for w in selected}
            local = project(target, ports)
            mask = (1 << size) - 1
            assert satisfies == (local not in care and (local ^ mask) not in care)


def test_farkas_proposal_is_accepted_only_after_exact_integer_annihilation():
    A = np.asarray(((1, 0), (-1, 0), (0, 1)), dtype=np.int64)
    b = np.asarray((0, -1, 0), dtype=np.int64)
    proof = exact_ray(A, b, (1., 1., 0.))
    assert proof['rhs_product'] == -1
    assert proof['coefficient_products'] == [0, 0]
    assert exact_ray(A, b, (1., .5, 0.)) is None
    assert exact_ray(A, (0, 1, 0), (1., 1., 0.)) is None


def test_complete_cell_replay_and_antipodal_half_cube_are_exact():
    cell = verify_cell((0, 2), (0, 5), 1, (1,))
    assert cell['invalid_word_energy'] == 1 and cell['maxQ'] == 2
    assert cell['complete_integer_truth_table'] == [0, 1, 1, 0]
    with pytest.raises(ValueError):
        verify_cell((0, 2), (0, 5), 1, (-1,))
    for width in range(2, 6):
        full = cut_features(range(1 << width), width)
        half = cut_features(range(1 << (width - 1)), width)
        assert {tuple(row) for row in full} == {tuple(row) for row in half}
