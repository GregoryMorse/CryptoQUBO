from itertools import product, combinations
import numpy as np
import pytest
from compiler.current_care_technology import pack
from compiler.shared_parity_gate_mapper import search
from compiler.zero_chart_dyadic_lift import energy


def forms(n):
    return [[0]+[int(i == j) for j in range(n)] for i in range(n)]


def test_shared_parity_helper_maps_three_MAJs_to_two_physical_outputs():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64)
    a, b, c, d, e = B.T
    carry = pack(((a*d) ^ (a*e) ^ (d*e)) ^ ((b*d) ^ (b*e) ^ (d*e)) ^ ((c*d) ^ (c*e) ^ (d*e)))
    edges = {(i, j) for i in range(3) for j in (3, 4)} | {(3, 4)}
    code = sum(int(p in edges) << k for k, p in enumerate(combinations(range(5), 2)))
    result = search(B, carry, forms(5), code, maximum_outputs=2, seconds=5)
    witness = result['witness']; assert witness is not None
    assert witness['physical_output_cost'] == 2 and witness['genuine_auxiliary_outputs'] == 1
    assert witness['full_care_topological_digits_and_carry_identity_verified']
    for word in range(128):
        assert energy(witness['network']['coefficients'], 7, word) >= 0


def test_existing_one_cell_solution_is_found_before_any_helper_search():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    a, b, c = B.T
    result = search(B, pack((a*b) ^ (a*c) ^ (b*c)), forms(3), 7, maximum_outputs=1, seconds=3)
    assert result['witness']['physical_output_cost'] == 1
    assert result['witness']['genuine_auxiliary_outputs'] == 0
    assert result['candidates'] == 0


def test_a_virtual_parity_is_not_free_when_only_one_output_is_allowed():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64); a, b, c, d, e = B.T
    carry = pack((a ^ b ^ c)*(d ^ e) ^ (d*e))
    edges = {(i, j) for i in range(3) for j in (3, 4)} | {(3, 4)}
    code = sum(int(p in edges) << k for k, p in enumerate(combinations(range(5), 2)))
    result = search(B, carry, forms(5), code, maximum_outputs=1, seconds=3)
    assert result['witness'] is None and result['candidate_iterator_completed']


def test_unmatched_quadratic_representative_is_rejected_before_search():
    B = np.asarray(list(product(range(2), repeat=3)), dtype=np.int64)
    with pytest.raises(ValueError, match='THIS full-care carry'):
        search(B, pack(B[:, 0]*B[:, 1]), forms(3), 0, seconds=2)


def test_parity_intermediate_can_also_participate_in_the_residue_equation():
    B = np.asarray(list(product(range(2), repeat=5)), dtype=np.int64); a, b, c, d, e = B.T
    helper = (a*b) ^ (a*c) ^ (b*c)
    output = (a ^ b ^ c)*(d ^ e) ^ (d*e)
    edges = {(i, j) for i in range(3) for j in (3, 4)} | {(3, 4)} | set(combinations(range(3), 2))
    code = sum(int(p in edges) << k for k, p in enumerate(combinations(range(5), 2)))
    result = search(B, pack(helper ^ output), forms(5), code, maximum_outputs=2, seconds=4)
    witness = result['witness']; assert witness is not None
    assert witness['physical_output_cost'] == 2 and witness['prefix_count_phase'] == 1
    assert witness['genuine_auxiliary_outputs'] == 0
    assert witness['circuit_intermediate_outputs'] == 1  # Never make this physical port disappear.


def test_formal_rowspace_span_is_quotiented_by_actual_care_relations():
    # x0*x1=x2*x3 on this ten-row nonlinear care,while ALL physical-affine
    # coordinates remain independent. A rank4 representative is therefore
    # equivalent to the ONE gate x0*x2. Formal coefficient matching misses it.
    B = np.asarray([r for r in product(range(2), repeat=4) if r[0]*r[1] == r[2]*r[3]], dtype=np.int64)
    edges = {(0, 1), (2, 3), (0, 2)}
    code = sum(int(p in edges) << k for k, p in enumerate(combinations(range(4), 2)))
    result = search(B, pack(B[:, 0]*B[:, 2]), forms(4), code, maximum_outputs=1, seconds=3)
    assert result['rank'] == 4
    assert result['exterior_care_quotient_dimension'] < result['formal_exterior_dimension']
    assert result['witness']['physical_output_cost'] == 1
    assert result['witness']['genuine_auxiliary_outputs'] == 0
