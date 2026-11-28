from itertools import product

from compiler.xag_qubo import compile_xag_qubo, evaluate_xag


def _verify_small_xag(encoding):
  semantic_count = encoding.input_count + encoding.output_count
  variables = encoding.semantic_variables + encoding.auxiliary_variables
  minima = {}
  for bits in product((0, 1), repeat=len(variables)):
    values = dict(zip(variables, bits))
    energy = encoding.energy(values)
    assert energy >= 0
    semantic = bits[:semantic_count]
    minima[semantic] = min(minima.get(semantic, energy), energy)
  for semantic, minimum in minima.items():
    expected = evaluate_xag(
      semantic[:encoding.input_count],
      encoding.gate_supports,
      encoding.output_supports,
      gate_constants=encoding.gate_constants,
      output_constants=encoding.output_constants,
    )
    valid = tuple(semantic[encoding.input_count:]) == expected
    assert (minimum == 0) == valid


def test_xag_and_aliases_terminal_gate_to_semantic_output():
  encoding = compile_xag_qubo(2, [((0,), (1,))], [(2,)])
  assert encoding.auxiliary_count == 0
  assert encoding.range_penalty_weight == 0
  _verify_small_xag(encoding)


def test_xag_three_input_xor_uses_one_quotient():
  encoding = compile_xag_qubo(3, [], [(0, 1, 2)])
  assert encoding.auxiliary_count == 1
  _verify_small_xag(encoding)


def test_xag_gf2_2_multiplication_is_solver_free():
  # p0=x0*y0, p1=x1*y1, p2=(x0^x1)*(y0^y1)
  # z0=p0^p2, z1=p1^p2 in the repository's GF(2^2) basis.
  encoding = compile_xag_qubo(
    4,
    [
      ((0,), (2,)),
      ((1,), (3,)),
      ((0, 1), (2, 3)),
    ],
    [(4, 6), (5, 6)],
  )
  assert encoding.auxiliary_count == 7
  assert len(encoding.and_gates) == 3
  assert len(encoding.xor_ranges) == 2
  _verify_small_xag(encoding)
  for inputs in product((0, 1), repeat=4):
    witness = encoding.satisfying_assignment(inputs)
    assert encoding.energy(witness) == 0


def test_xag_affine_constants_need_no_not_registers():
  # y0 = NOT x0; y1 = (NOT x0) AND x1.
  encoding = compile_xag_qubo(
    2,
    [((0,), (1,))],
    [(0,), (2,)],
    gate_constants=[(1, 0)],
    output_constants=[1, 0],
  )
  assert evaluate_xag(
    (0, 1),
    encoding.gate_supports,
    encoding.output_supports,
    gate_constants=encoding.gate_constants,
    output_constants=encoding.output_constants,
  ) == (1, 1)
  _verify_small_xag(encoding)
