from itertools import product
import random
import pytest
from compiler.count_coordinate_perturbation import perturb


def test_all_scalar_count_substitutions_including_every_range_failure():
    for A, u, v in product(range(4), range(2), range(2)):
        result = perturb(A & 1, A >> 1, u, v, 1)
        expected = A+u-v
        assert result == ((expected & 1, expected >> 1) if 0 <= expected <= 3 else None)


def test_packed_substitutions_match_literal_rows_and_reject_one_bad_row():
    rng = random.Random(2162)
    pack = lambda values: sum(v << i for i, v in enumerate(values))
    for _ in range(100):
        rows = [(rng.randrange(4), rng.randrange(2), rng.randrange(2)) for j in range(20)]
        expected = [a+u-v for a, u, v in rows]
        actual = perturb(pack(a & 1 for a, _, _ in rows), pack(a >> 1 for a, _, _ in rows),
                         pack(u for _, u, _ in rows), pack(v for _, _, v in rows), (1 << 20)-1)
        if any(not 0 <= a <= 3 for a in expected):
            assert actual is None
        else:
            assert actual == (pack(a & 1 for a in expected), pack(a >> 1 for a in expected))
    with pytest.raises(ValueError):
        perturb(2, 0, 0, 0, 1)


def test_literal_affine_form_matches_truth_and_complement():
    # A=x+y+z, u=x, v=y, so A+u-v=2x+z on the full cube.
    rows = list(product(range(2), repeat=3)); pack = lambda values: sum(v << i for i, v in enumerate(values))
    sums = [sum(row) for row in rows]
    low, high = perturb(pack(a & 1 for a in sums), pack(a >> 1 for a in sums),
                        pack(r[0] for r in rows), pack(r[1] for r in rows), 255)
    assert [((low >> i & 1)+2*(high >> i & 1)) for i in range(8)] == [2*x+z for x, y, z in rows]
    assert [((low ^ 255) >> i & 1)+2*((high ^ 255) >> i & 1) for i in range(8)] == [3-2*x-z for x, y, z in rows]
