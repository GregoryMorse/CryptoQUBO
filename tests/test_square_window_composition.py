from compiler.global_exposure_qubo import FixedWitnessQubo
from compiler.square_window_composition import (
  SquareWindowFactor,
  compose_square_window_factors,
  verify_square_window_composition,
)
from compiler.square_window_qubo import make_square_window_relation


def test_trivial_one_bit_square_window_composes_and_verifies():
  relation = make_square_window_relation(
    1, 0, 2, x_bits=1, carry_in_bits=0, carry_out_bits=0
  )
  # (x-y0)^2 + y1 exactly exposes y0=x and y1=0.
  encoding = FixedWitnessQubo(
    "sat",
    3,
    0,
    (0, 1, 1, 1, -2, 0, 0),
    (),
    1,
    8,
    0.0,
    "unit-test certificate",
  )
  factor = SquareWindowFactor(
    relation,
    encoding,
    (),
    ("x0", "y0", "y1"),
  )
  composed = compose_square_window_factors(1, (factor,))
  assert composed.semantic_variables == 3
  assert composed.auxiliary_variables == 0
  assert verify_square_window_composition(1, (factor,)) == (
    True,
    "exhaustive square-window composition verification passed",
  )
