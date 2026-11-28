"""Licensed server-only comparisons against literal exhaustive selection."""
import itertools
import gurobipy as gp
import pytest
from tests.test_count_bank_coefficient_selection import fixture
from compiler.count_bank_coefficient_selection import prepare, replay, solve


@pytest.mark.parametrize('extra,offset', [(False, 0), (True, 0), (True, 11)])
def test_licensed_selection_matches_exhaustive_lexicographic_oracle(extra, offset):
    B, forms, parent, target = fixture()
    if extra:
        forms.extend([[1, -1, 1, 0, 0], [1, 0, 0, -1, 1]])
    parent['coefficients'][-1] = offset
    p = prepare(B, target, forms, parent['coefficients'])
    candidates = []
    for selected in itertools.combinations(range(len(p['variants'])), p['minimum_count_states']):
        try:
            r = replay(p, list(selected))
        except ValueError:
            continue
        candidates.append(tuple(r['metrics'][k] for k in ('maxQ', 'nnz', 'L1')))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 1)
        env.start()
        result = solve(p, env, seconds=8)
    assert result['all_objectives_proved_optimal']
    assert tuple(result['point']['metrics'][k] for k in ('maxQ', 'nnz', 'L1')) == min(candidates)
