from copy import deepcopy
import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.feature_group_benders import search
from compiler.feature_relation_certificate import rebuild, matchings
from compiler.current_care_technology import pack
from scripts.certify_affine_root_enumeration import replay_rup, explicit_empty_step


def fixture():
    B = np.asarray([[w >> i & 1 for i in range(8)] for w in range(256)], dtype=np.int64)
    forms = [[0]+[int(i//2 == j) for i in range(8)] for j in range(3)]
    wires = [[0]+[int(i == j) for i in range(8)] for j in (0, 1)]
    target = pack(B[:, 6]&B[:, 7])
    return B, target, search(B, target, forms, wires, seconds=3)


def test_independent_matching_CNF_and_RUP_prove_the_small_negative():
    B, target, result = fixture()
    rebuilt = rebuild(B, target, result)
    with Solver(name='m22', bootstrap_with=rebuilt['clauses']) as solver:
        assert not solver.solve()
    # The unit-constrained tiny control closes without relying on solve().
    proof = replay_rup(rebuilt['clauses'], explicit_empty_step([]), rebuilt['variables'])
    assert proof['empty_clause_verified']


def test_pairing_enumeration_and_bad_original_row_are_rejected():
    assert len(list(matchings(tuple(range(8))))) == 105
    B, target, result = fixture()
    bad = deepcopy(result)
    bad['trades'][0]['rows'] = [0, 1]
    with pytest.raises(ValueError, match='annihilate'):
        rebuild(B, target, bad)


def test_false_completion_or_family_cardinality_cannot_pass():
    B, target, result = fixture()
    for field, value in [('complete_iterator', False), ('count_combinations', 10)]:
        bad = deepcopy(result)
        bad[field] = value
        with pytest.raises(ValueError):
            rebuild(B, target, bad)
