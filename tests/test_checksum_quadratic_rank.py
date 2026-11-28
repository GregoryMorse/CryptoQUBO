import importlib.util
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


def load_script(name):
  path = ROOT / "scripts" / name
  spec = importlib.util.spec_from_file_location(path.stem, path)
  module = importlib.util.module_from_spec(spec)
  spec.loader.exec_module(module)
  return module


rank_tools = load_script("analyze_quadratic_zero_rank.py")
no_go_tools = load_script("certify_checksum_quadratic_no_go.py")


def test_quadratic_feature_bit_order():
  # (x0, x1, x2, x0x1, x0x2, x1x2, 1)
  feature = rank_tools.quadratic_feature_bits((1, 0, 1))
  assert tuple((feature >> bit) & 1 for bit in range(7)) == (
    1, 0, 1, 0, 1, 0, 1
  )


def test_gf2_full_rank_is_detected():
  rows = [
    rank_tools.quadratic_feature_bits((0,)),
    rank_tools.quadratic_feature_bits((1,)),
  ]
  rank, _basis, sources = rank_tools.gf2_row_rank(rows, 2)
  assert rank == 2
  assert set(sources.values()) == {0, 1}


def test_checksum_quotient_uses_target_constant_sign():
  payload = {
    "checksum": {"prime": 5, "constant": 2, "coefficients": [2, 3]},
    "original_bits": 2,
  }
  augmented, metadata = rank_tools.checksum_quotient_rows(
    payload, [(1, 0)]
  )
  assert augmented[0] == (1, 0, 0)
  assert metadata["checksum_quotient_width"] == 1


def test_checksum_ideal_generators_vanish_on_exact_slice():
  # L = x0 + 2*x1 - 3*t.
  generators = no_go_tools.checksum_ideal_generators(0, (1, 2, -3))
  rows = [(1, 1, 1), (0, 0, 0)]
  features = no_go_tools.feature_matrix(rows)
  assert np.array_equal(features @ generators.T, np.zeros((2, 4), dtype=int))


def test_modular_rank_matches_small_known_rank():
  matrix = np.asarray([[1, 0, 1], [0, 1, 1], [1, 1, 2]], dtype=int)
  rank, _pivots = no_go_tools.modular_rank(matrix, 65521)
  assert rank == 2
