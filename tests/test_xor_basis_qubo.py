from compiler.gf2_circuit_qubo import mul_gf2_4_composed_qubo
from compiler.xor_basis_qubo import optimize_xor_equation_basis


def test_single_xor_equation_needs_one_quotient():
  assignments = [
    {"x": x, "y": y, "z": x ^ y}
    for x in (0, 1) for y in (0, 1)
  ]
  result = optimize_xor_equation_basis(
    (("x", "y", "z"),),
    assignments,
  )
  assert result.rank == 1
  assert result.new_auxiliary_count == 1


def test_composed_mul4_output_xor_basis_still_needs_four_quotients():
  encoding = mul_gf2_4_composed_qubo()
  assignments = [
    encoding.satisfying_assignment(tuple(
      (value >> shift) & 1 for shift in reversed(range(8))
    ))
    for value in range(256)
  ]
  output_quotients = {
    quotient
    for operation in encoding.output_operations
    for quotient in operation.quotient_variables
  }
  reusable = [
    tuple(assignment[name] for assignment in assignments)
    for name in encoding.auxiliary_variables
    if name not in output_quotients
  ]
  result = optimize_xor_equation_basis(
    tuple(
      (*operation.support, operation.output)
      for operation in encoding.output_operations
    ),
    assignments,
    reusable_truth_columns=reusable,
  )
  assert result.rank == 4
  assert result.new_auxiliary_count == 4
  assert not result.reused_quotient_truth_columns
  assert result.bases_checked == 840
