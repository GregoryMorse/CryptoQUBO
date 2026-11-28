from compiler.bilinear_xag_qubo import (
  compile_mul_gf2_4_bilinear_qubo,
  known_mul_gf2_4_bilinear_decomposition,
  mul_gf2_4_bilinear_tensor,
  verify_mul_gf2_4_bilinear_decomposition,
  verify_mul_gf2_4_bilinear_qubo,
)


def test_mul_gf2_4_tensor_and_known_nine_product_decomposition():
  tensor = mul_gf2_4_bilinear_tensor()
  assert len(tensor) == 64
  assert set(tensor) == {0, 1}
  decomposition = known_mul_gf2_4_bilinear_decomposition()
  assert len(decomposition) == 9
  verified, message = verify_mul_gf2_4_bilinear_decomposition(
    decomposition
  )
  assert verified, message


def test_qubo_aware_bilinear_compiler_is_exact():
  encoding = compile_mul_gf2_4_bilinear_qubo(
    known_mul_gf2_4_bilinear_decomposition()
  )
  # This deliberately calibrates the distinction between product count and
  # compiled QUBO cost: nine scalar products are worse than three fused atoms.
  assert encoding.auxiliary_count == 29
  assert encoding.variable_count == 41
  assert encoding.output_bases_checked == 840
  verified, message = verify_mul_gf2_4_bilinear_qubo(encoding)
  assert verified, message
