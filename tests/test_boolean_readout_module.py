import itertools
import numpy as np
import pytest
from compiler.boolean_readout_module import BooleanReadoutModule, packed, unpacked
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient


def test_exact_vectorized_module_agrees_with_reference_on_all_small_targets():
    fast = BooleanReadoutModule(range(4), 2, 4)
    reference = compile_full_rank_power_two_quotient(fast.matrix.tolist(), 4)
    for target in itertools.product(range(4), repeat=4):
        actual = fast.residual(target)
        expected = np.zeros(4, dtype=np.int64)
        expected[list(reference.free_rows)] = reference.syndrome(target)
        assert np.array_equal(actual, expected)
        assert fast.coefficients(target) == reference.coefficients(target)


def test_even_torsion_extension_is_kept_despite_zero_parity_signature():
    module = BooleanReadoutModule(range(4), 2, 8)
    xor = packed([0, 1, 1, 0])
    assert module.parity_signature(xor) == 0
    target = module.residual([0, 0, 0, 4])
    assert module.scalar_extension(xor, target) == 2
    assert module.scalar_extension(packed([0, 1, 0, 1]), target) is None


def test_deficient_module_not_truncated_and_packed_bits_are_exact():
    with pytest.raises(ValueError, match='not full'):
        BooleanReadoutModule([0, 3], 2, 8)
    assert np.array_equal(unpacked(packed([1, 0, 1, 1, 0]), 5), [1, 0, 1, 1, 0])
    with pytest.raises(ValueError):
        packed([0, 2])
    with pytest.raises(ValueError):
        unpacked(32, 5)
