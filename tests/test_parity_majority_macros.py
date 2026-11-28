from itertools import product
import numpy as np
from compiler.parity_majority_macros import construct, best_exchange
from compiler.current_care_technology import pack
from compiler.zero_chart_dyadic_lift import energy


def physical_forms(n):
    return [[0]+[int(i == j) for j in range(n)] for i in range(n)]


def test_three_MAJ_common_pair_has_two_output_sequential_replacement():
    forms = physical_forms(5)
    macro = construct(5, forms[:3], forms[3:])
    assert macro['physical_output_cost'] == 2 and macro['genuine_auxiliary_outputs'] == 1
    assert [b['decoder_mask'] for b in macro['blocks']] == [[0], [1]]
    for word in range(1 << 7):
        bits = [word >> i & 1 for i in range(7)]; xs, d, e = bits[:3], bits[3], bits[4]
        target = sum(int(x+d+e >= 2) for x in xs) % 2
        value = energy(macro['coefficients'], 7, word)
        assert value >= 0
        assert (value == 0) == (bits[5] == int(sum(xs) >= 2) and bits[6] == target)


def test_counter_helpers_scale_logarithmically_and_are_all_charged():
    for arity in (0, 1, 2, 5, 7):
        n = arity+2; forms = physical_forms(n)
        macro = construct(n, forms[:arity], forms[arity:]); helpers = max(0, arity.bit_length()-1)
        assert macro['physical_output_cost'] == helpers+1
        assert macro['genuine_auxiliary_outputs'] == helpers
        width = n+helpers+1
        for parent in range(1 << n):
            expected_count = sum(parent >> i & 1 for i in range(arity))//2
            parity = sum(parent >> i & 1 for i in range(arity)) % 2
            target = int(parity+(parent >> arity & 1)+(parent >> (arity+1) & 1) >= 2)
            zeros = []
            for output in range(1 << (helpers+1)):
                value = energy(macro['coefficients'], width, parent | (output << n))
                assert value >= 0
                if value == 0:
                    zeros.append(output)
            assert zeros == [expected_count | (target << helpers)]


def test_exact_geometry_matcher_recovers_known_three_to_two_control():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64)
    a, b, c, d, e = B.T
    old = [pack((x*d) ^ (x*e) ^ (d*e)) for x in (a, b, c)]
    result = best_exchange(B, old, physical_forms(5), seconds=5)
    assert result['complete_geometry_scan']
    assert result['best_variable_gain'] == 1
    assert result['best']['retired'] == 3
    assert result['best']['physical_output_cost'] == 2
    assert result['best']['genuine_auxiliary_outputs'] == 1


def test_literal_inputs_must_really_be_Boolean_on_complete_care():
    import pytest
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64)
    a, b, c, d, e = B.T
    old = [pack((x*d) ^ (x*e) ^ (d*e)) for x in (a, b, c)]
    forms = physical_forms(5); forms[0][1] = 2
    with pytest.raises(ValueError, match='not integer Boolean'):
        best_exchange(B, old, forms, seconds=2)


def test_exact_geometry_does_not_confuse_two_independent_products_with_one_gate():
    B = np.asarray(list(product(range(2), repeat=6)), dtype=np.int64)
    old = [pack(B[:, 2*i]*B[:, 2*i+1]) for i in range(3)]
    result = best_exchange(B, old, physical_forms(6), seconds=5)
    assert result['complete_geometry_scan']
    assert result['groups_with_retirable_old_subsets'] == 0
    assert result['best'] is None


def test_constant_anchor_includes_shared_ANDs_not_just_MAJORITIES():
    B = np.asarray(list(product(range(2), repeat=4)), dtype=np.int64)
    old = [pack(B[:, i]*B[:, 3]) for i in range(3)]
    result = best_exchange(B, old, [*physical_forms(4), [0]*5], seconds=5)
    assert result['complete_geometry_scan'] and result['best_variable_gain'] == 1
    assert result['best']['physical_output_cost'] == 2
