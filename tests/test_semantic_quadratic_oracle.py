from compiler.semantic_quadratic_oracle import classify


DECODER = dict(modulus=16, target=1, left_offset=1, right_offset=1,
               left_weights=[8, 8, 8], right_weights=[0, 0, 0])


def test_zero_valid_parity_words_are_allowed_and_invalid_words_are_not():
    q = [0] * 7
    assert not classify(q, 3, 3, DECODER)['semantic_failure']
    assert classify(q, 1, 3, DECODER)['semantic_failure']


def test_valid_arithmetic_negative_energy_is_still_a_failure():
    q = [0, 0, 0, 0, 0, 0, -1]
    assert classify(q, 3, 3, DECODER)['semantic_failure']


def test_literal_quadratic_order_and_positive_valid_states():
    # 1 - x0*x1 is positive or a valid even-parity zero.
    q = [0, 0, 0, -1, 0, 0, 1]
    assert classify(q, 3, 3, DECODER)['energy'] == 0
    assert not classify(q, 3, 3, DECODER)['semantic_failure']
    assert classify(q, 7, 3, DECODER)['semantic_failure']


def test_hamming_shell_allows_valid_zero_but_still_finds_negative_valid_word():
    from compiler.semantic_quadratic_oracle import local_query
    good = local_query([1, 1, 1, -2, 0, 0, 0], 3, DECODER, [0], radius=2)
    assert good['complete'] and 'counterexample' not in good
    bad = local_query([1, 1, 1, -3, 0, 0, 0], 3, DECODER, [0], radius=2)
    assert bad['counterexample']['word'] == 3
    assert bad['counterexample']['energy'] == -1
