from scripts.audit_modular_root_packets import packet_polynomial, polynomial_product, extension_product, run


def test_packet_identity_is_coefficientwise_even_with_signed_repeated_roots():
    roots = [-7, -3, -3, 0, 2, 2, 3, 8]
    exact = polynomial_product(roots)
    for p in range(1, 9):
        assert packet_polynomial(roots, p) == [c % (1 << p) for c in exact]


def test_small_ring_zero_product_does_not_decide_factor_existence():
    assert extension_product(225) == extension_product(289) == (0, 0)
    assert sum(a*b == 225 for a in range(1, 17) for b in range(1, 17)) == 1
    assert sum(a*b == 289 for a in range(1, 17) for b in range(1, 17)) == 0


def test_complete_independent_external_transfer_control():
    report = run()
    assert report['exact_small_dense_coefficient_comparisons'] == 192
    assert report['length64_interval_saturates_integer_point_zero_test_at_precision32']
    assert report['no_new_inverse_leaf_or_factoring_algorithm_claimed']
