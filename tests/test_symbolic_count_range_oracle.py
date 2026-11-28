from itertools import product
import sys
import numpy as np
import pytest
from compiler.integer_count_range import prepare, verify
from compiler.symbolic_count_range_oracle import SymbolicCountRangeOracle, compact_rup_lines


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_symbolic_model_changes_parity_without_losing_old_range_rows():
    p = prepare(cube(3))
    with SymbolicCountRangeOracle(p) as oracle:
        prior = 0
        for parity in product((0, 1), repeat=3):
            r = oracle.solve(parity, seconds=2)
            assert r['form'] is not None and verify(p, parity, r['form'])
            assert r['encoded_rows'] >= prior
            prior = r['encoded_rows']


def test_core_excludes_only_infeasible_mask_completions():
    p = prepare(cube(5))
    with SymbolicCountRangeOracle(p) as oracle:
        r = oracle.solve((1,)*5, seconds=3, proof_seconds=1)
        assert r['form'] is None and r['core']
        if sys.platform != 'win32':
            assert r['status'] == 'independently_certified_symbolic_range_core'
        # On the full cube, count range3 exists iff parity support <=3.
        for parity in product((0, 1), repeat=5):
            extends = all(parity[abs(x)-1] == int(x > 0) for x in r['core'])
            if extends:
                assert sum(parity) > 3
        r2 = oracle.solve((1, 1, 1, 0, 0), seconds=2)
        assert r2['form'] is not None
        assert verify(p, (1, 1, 1, 0, 0), r2['form'])


def test_symbolic_nonunimodular_rejected():
    B = np.asarray([[0,0,0], [1,1,0], [1,0,1], [0,1,1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        SymbolicCountRangeOracle(prepare(B))


def test_monotone_RUP_compression_removes_only_already_available_steps():
    from scripts.certify_affine_root_enumeration import replay_rup
    clauses = [[1, 2], [-1, 2], [-2]]
    lines = ['2 1 0', '2 0', '2 0', 'd 2 0', '0']
    compact, stats = compact_rup_lines(clauses, lines)
    assert compact == ['2 0', '0']
    assert stats['already_present_additions'] == 2
    assert replay_rup(clauses, compact, 2)['empty_clause_verified']


def test_invalid_novel_proof_step_is_not_hidden_by_compression():
    from scripts.certify_affine_root_enumeration import replay_rup
    compact, _ = compact_rup_lines([[1, 2]], ['1 0', '0'])
    with pytest.raises(ValueError, match='rejected'):
        replay_rup([[1, 2]], compact, 2)
