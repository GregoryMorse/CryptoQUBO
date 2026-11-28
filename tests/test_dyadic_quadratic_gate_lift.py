from scripts.derive_dyadic_quadratic_gate_lift import _base, lift, verify


def test_binary_span_lift_recovers_known_compact_frontier():
  exponent, offset, signals = _base()
  observed = []
  while exponent < 10:
    exponent, offset, signals, record = lift(
      exponent, offset, signals, maximum_cells=4,
    )
    observed.append((
      exponent, record["new_cells"], record["radix_variables"],
    ))
    verify(exponent, offset, signals)
  assert observed == [
    (8, 1, 16),
    (9, 2, 20),
    (10, 2, 24),
  ]


def test_shifted_majority_template_reaches_exponent_twelve():
  exponent, offset, signals = _base()
  additions = []
  while exponent < 12:
    exponent, offset, signals, record = lift(
      exponent, offset, signals, maximum_cells=6,
    )
    additions.append(record["new_cells"])
  assert additions == [1, 2, 2, 4, 4]
  assert len(signals) == 25
  verify(exponent, offset, signals)
