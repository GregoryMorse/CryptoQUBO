from itertools import combinations
from compiler.count_mask_span_cover import price, price_with_bank, verified_forms_cover


def fixture():
    return dict(n=4, q=[1 << (200+i) for i in range(6)], wanted=(1 << 200)^(1 << 205))


def test_large_signature_integers_are_compressed_and_all_zero_aliases_preserved():
    r = price(fixture(), (1, 2, 4, 8))
    assert r['quadratic_image_rank'] == 6
    assert r['unrestricted']['minimum'] == 2
    zero = next(a for a in r['unrestricted']['aliases'] if a['code'] == 0)
    assert set(zero['masks']) == {1, 2, 4, 8}
    assert max(r['unrestricted']['generators']) < 1 << 6
    assert r['Gram_completion_rank_audit']['minimum_matrix_rank'] == 2


def test_all_small_image_targets_match_literal_exhaustion():
    g = fixture()
    initial = price(g, (1, 2, 4, 8))
    generators = initial['unrestricted']['generators']
    literal = {0:0}
    for width in range(1, len(generators)+1):
        for selected in combinations(generators, width):
            code = 0
            for value in selected:
                code ^= value
            literal[code] = min(literal.get(code, 100), width)
    # The dense image coordinates here equal the original six independent
    # pair bits; their raw positions deliberately exceed128.
    for target in range(64):
        g['wanted'] = sum((1 << (200+i)) for i in range(6) if target >> i & 1)
        r = price(g, (1, 2, 4, 8))
        assert r['unrestricted']['minimum'] == literal[r['target_code']]


def test_target_outside_the_declared_mask_subspace_is_not_global_infeasibility():
    g = fixture()
    r = price(g, (1, 2))
    assert r['status'] == 'target_outside_THIS_mask_subspace_NOT_global_exclusion'


def test_known_bank_union_retains_exact_known_aliases_and_opens_new_covers():
    g = fixture()
    g['forms'] = [[0, 0, 0, 1, 1]]
    g['old'] = [1 << 205]
    g['wanted'] = (1 << 200)^(1 << 201)^(1 << 203)^(1 << 205)
    assert price(g, (1, 2, 4))['status'].startswith('target_outside')
    r = price_with_bank(g, (1, 2, 4))
    assert r['minimum'] == 2
    assert any(a['bank_indices'] == [0] for a in r['aliases'])
    assert any(7 in a['masks'] for a in r['aliases'])


def test_positive_form_cover_checks_original_range_and_reconstructs_phase():
    import numpy as np
    import pytest
    from compiler.one_new_count_geometry import geometry
    from compiler.current_care_technology import pack
    B = np.asarray([[w >> i & 1 for i in range(3)] for w in range(8)], dtype=np.int64)
    H = pack(B.sum(axis=1)//2 ^ B[:, 0])
    g = geometry(B, H, [[0, 1, 1, 1]], 0, at_most=True, native_equations=True)
    r = verified_forms_cover(g, [[0, 1, 1, 1], [3, -1, -1, -1], [0, 1, 0, 0]])
    assert r['minimum'] == 1 and len(r['point']['count_forms']) == 1
    assert r['point']['phase'] == [0, 1, 0, 0]
    with pytest.raises(ValueError, match='integer range'):
        verified_forms_cover(g, [[0, 4, 0, 0]])
