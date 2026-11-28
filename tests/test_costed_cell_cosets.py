from itertools import combinations
import random
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.costed_cell_cosets import best_exchange


def test_two_counter_parities_may_cancel_outside_old_span_collectively():
    affine = [1]; old = [2, 4, 8, 16, 32]
    left = 64 ^ 2 ^ 4 ^ 8; right = 64 ^ 16 ^ 32
    span = BinarySpan((*affine, *old))
    assert span.reduce(left)[0] and span.reduce(right)[0]
    result = best_exchange(affine, old, [(left, 2, 'counterA'), (right, 2, 'counterB')])
    assert result['best_variable_gain'] == 1
    assert result['best']['output_cost'] == 4
    assert result['best']['selected'] == [0, 1, 2, 3, 4]


def test_costed_join_matches_all_bruteforce_single_and_pair_choices():
    rng = random.Random(2150); affine = [1]; old = [2, 4, 8, 16, 32]
    span = BinarySpan((*affine, *old))
    for _ in range(100):
        cells = [(rng.randrange(256), rng.randrange(1, 4), j) for j in range(14)]
        result = best_exchange(affine, old, cells)
        expected = (0, 0, 0)
        for size in (1, 2):
            for indices in combinations(range(len(cells)), size):
                truth = cost = 0
                for j in indices:
                    truth ^= cells[j][0]; cost += cells[j][1]
                remainder, coordinate = span.reduce(truth)
                retired = (coordinate >> len(affine)).bit_count(); gain = retired-cost
                if not remainder and gain > 0:
                    expected = max(expected, (gain, -cost, retired))
        assert result['best_variable_gain'] == expected[0]
        if result['best'] is not None:
            b = result['best']
            assert (b['variable_gain'], -b['output_cost'], b['retired']) == expected
