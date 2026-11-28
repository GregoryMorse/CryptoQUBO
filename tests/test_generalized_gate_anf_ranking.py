import numpy as np

from scripts.rank_square_radix_anf import mobius_columns, shared_anf_cost


def test_shared_anf_cost_prices_terminal_and_and_xor():
  # x0 & x1 has one degree-two ANF monomial and can alias the output.
  and_truth = np.array([[[0, 0, 0, 1]]], dtype=np.uint8)
  and_anf = mobius_columns(and_truth, 2)
  assert tuple(values[0] for values in shared_anf_cost(and_anf)) == (
    0, 1, 1, 2
  )

  # x0 XOR x1 has two affine terms and uses one local XOR auxiliary.
  xor_truth = np.array([[[0, 1, 1, 0]]], dtype=np.uint8)
  xor_anf = mobius_columns(xor_truth, 2)
  assert tuple(values[0] for values in shared_anf_cost(xor_anf)) == (
    1, 0, 2, 1
  )


def test_one_terminal_product_can_feed_multiple_outputs_for_free():
  truth = np.array([[
    [0, 0, 0, 1],
    [0, 0, 0, 1],
  ]], dtype=np.uint8)
  anf = mobius_columns(truth, 2)
  assert shared_anf_cost(anf)[0][0] == 0
