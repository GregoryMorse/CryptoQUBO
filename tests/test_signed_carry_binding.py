from itertools import product

import dimod
import pytest

from sat_qubo.block_multiplication_qubo import _PortedArithmeticBuilder
from sat_qubo.shared_crt import (
    carry_save_shared_crt_factoring_bqm, carry_save_shared_crt_witness,
)
from sat_qubo.signed_carry_binding import (
    _bound_bases, add_signed_carry, carry_plan, encode_signed_carry, signed_binary_digits,
)


def test_signed_expansion_reconstructs_odd_negative_coefficients():
    for value in range(-512, 513):
        digits = tuple(signed_binary_digits(value))
        assert sum(d << j for j, d in digits) == value
        assert all(b-a >= 2 for (a, _), (b, _) in zip(digits, digits[1:]))


def test_all_orientations_encode_the_identical_interval():
    for lo, hi in ((-17, 24), (-31, -2), (0, 16), (5, 5), (-7, 0)):
        for origin, weights in _bound_bases(lo, hi, True):
            for value in range(lo, hi+1):
                bits = encode_signed_carry(value, origin, weights)
                assert origin + sum(a*b for a, b in zip(bits, weights)) == value


@pytest.mark.parametrize("degree", (0, 12))
@pytest.mark.parametrize("constant", (-7, 0, 1))
def test_signed_carry_exact_projection(degree, constant):
    terms = (("a", 7), ("b", -3), ("c", 5), ("d", -2))
    circuit = _PortedArithmeticBuilder()
    add_signed_carry(circuit, carry_plan(terms, constant, 64, direct_degree=degree))
    for key, _ in terms:
        circuit.builder.add_linear(key, 0)
    bqm = circuit.builder.bqm()
    for wire, _ in terms:
        if wire not in bqm.variables:
            bqm.add_variable(wire)
    assert len(bqm.variables) <= 21
    assert max(max(map(abs, bqm.linear.values()), default=0),
               max(map(abs, bqm.quadratic.values()), default=0)) <= 64
    for bits in product((0, 1), repeat=len(terms)):
        restricted = bqm.copy()
        restricted.fix_variables(dict(zip((k for k, _ in terms), bits)))
        minimum = (dimod.ExactSolver().sample(restricted).first.energy
                   if restricted.num_variables else restricted.offset)
        assert minimum >= 0
        assert (minimum == 0) == (constant + sum(b*w for b, (_, w) in zip(bits, terms)) == 0)


@pytest.mark.parametrize("binding", ("signed-carry", "balanced-carry", "hybrid-carry"))
def test_compact_modular_bindings_with_both_capped_leaves(binding):
    factors = (257, 263)
    n = factors[0]*factors[1]
    legacy, _ = carry_save_shared_crt_factoring_bqm(n, 9, 9, (59, 67, 81))
    model, meta = carry_save_shared_crt_factoring_bqm(n, 9, 9, (59, 67, 81),
                                                    binding=binding)
    witness = carry_save_shared_crt_witness(meta, *factors)
    assert set(witness) == set(model.variables)
    assert model.energy(witness) == 0
    assert len(model.variables) < len(legacy.variables)
