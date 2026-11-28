import numpy as np
from compiler.conditional_new_count_pair import prepare as prepare_bank, family, solve, price_image
from compiler.integer_count_range import prepare
from compiler.current_care_technology import pack


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def fixture():
    B = cube(6)
    forms = [[0, 1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0, 0]]
    target = pack((B[:, 0]&B[:, 1])^(B[:, 2]&B[:, 3])^(B[:, 4]&B[:, 5]))
    return B, forms, target


def test_full_nullspace_recovers_the_known_two_count_parity_pair():
    B, forms, target = fixture()
    bank = prepare_bank(B, target, forms)
    d = (1 << 2) | (1 << 3) | (1 << 4) | (1 << 5)
    result = family(bank, d)
    assert result['complete'] and result['all_nullspace_words_enumerated'] > 1
    assert any(p['a'] == 12 and p['b'] == 48 for p in result['candidates'])


def test_conditioned_geometry_and_strong_range_fit_produce_full_count_lift():
    B, forms, target = fixture()
    r = solve(prepare(B), B, target, forms, seconds=5, differences=[60])
    assert r['point'] is not None
    assert r['point']['physical_count_outputs'] <= 3
    assert r['point']['full_integer_range_and_carry_verified']


def test_conditional_guard_is_not_called_a_geometry_exclusion():
    B, forms, target = fixture()
    bank = prepare_bank(B, target, forms)
    r = family(bank, 60, maximum_kernel_rank=0)
    assert not r['complete'] and r['status'] == 'conditional_nullspace_guard_NOT_exclusion'


def test_image_pricing_covers_the_entire_nullspace_without_losing_range_freedom():
    B, forms, target = fixture()
    bank = prepare_bank(B, target, forms)
    full = family(bank, 60)
    quotient = price_image(bank, 60)
    assert quotient['minimum_retained_count_states'] == full['minimum_retained_count_states']
    covered = set()
    for f in quotient['families']:
        words = [f['particular']]
        for z in f['zero_syndrome_basis']:
            words += [a ^ z for a in words[:]]
        for a in words:
            covered.add(tuple(sorted((a, a ^ 60))))
    assert covered == {(p['a'], p['b']) for p in full['candidates']}


def test_all_small_differences_have_identical_exhaustive_and_image_prices():
    B, forms, target = fixture()
    bank = prepare_bank(B, target, forms)
    for difference in range(1, 64):
        full = family(bank, difference)
        image = price_image(bank, difference)
        if 'minimum_retained_count_states' in full:
            assert image['minimum_retained_count_states'] == full['minimum_retained_count_states']
        else:
            assert image['status'] == 'exact_conditional_image_empty'
