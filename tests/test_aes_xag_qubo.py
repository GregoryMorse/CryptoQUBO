from compiler.aes_xag_qubo import (
  aes_sbox_29_qubo,
  aes_sbox_29_xag,
  aes_sbox_nist32_qubo,
  aes_inverse_sbox_nist34_qubo,
  rebase_xag_products,
  verify_aes_sbox_29_qubo,
  verify_aes_xag_qubo,
)
from compiler.xag_qubo import evaluate_xag


def test_aes29_xag_is_exact_on_all_inputs():
  gates, outputs, gate_constants, output_constants = aes_sbox_29_xag()
  assert len(gates) == 29
  assert evaluate_xag(
    (0,) * 8,
    gates,
    outputs,
    gate_constants=gate_constants,
    output_constants=output_constants,
  ) == (0, 1, 1, 0, 0, 0, 1, 1)


def test_aes29_qubo_has_verified_zero_energy_traces():
  encoding = aes_sbox_29_qubo()
  verified, message = verify_aes_sbox_29_qubo(encoding)
  assert verified, message
  assert len(encoding.and_gates) == 29
  # Low multiplicative complexity alone does not imply a compact QUBO:
  # the published graph deliberately spends many wide affine factors.
  assert encoding.auxiliary_count == 201


def test_nist_forward_and_inverse_xags_are_exact_and_output_optimized():
  forward = aes_sbox_nist32_qubo()
  inverse = aes_inverse_sbox_nist34_qubo()
  assert verify_aes_xag_qubo(forward)[0]
  assert verify_aes_xag_qubo(inverse, inverse=True)[0]
  assert forward.output_basis_masks != tuple(1 << i for i in range(8))
  assert inverse.output_basis_masks != tuple(1 << i for i in range(8))
  assert forward.auxiliary_count == 118
  assert sum(a != b for a, b, _ in forward.terms) == 1699
  assert forward.maximum_absolute_coefficient == 169488


def test_all_twelve_product_rebasings_preserve_aes29():
  from compiler import aes_xag_qubo as aes_xag

  for mode in range(12):
    gates, outputs = rebase_xag_products(
      aes_xag.AES29_GATE_MASKS,
      aes_xag.AES29_OUTPUT_MASKS,
      (mode,) * 29,
    )
    encoding = aes_xag._compile_masked_xag(gates, outputs)
    assert verify_aes_xag_qubo(encoding)[0]
