from scripts.check_multiplication_seed_core import main


def test_fixed_core_driver_is_importable():
  assert callable(main)
