import numpy as np
from scripts.polish_streaming_fixed_leaf import (
    score, physical_score, constant_bound_multiplier, solver_budget, audit_deadline)


def test_independent_streaming_prime_verifier_imports():
    from scripts.verify_streaming_prime_polish import run
    assert callable(run)


def test_physical_priority_does_not_charge_energy_constant_or_change_legacy_score():
    assert physical_score([4, -8, 999]) == (8, 2, 12)
    assert score([4, -8, 999]) == (999, 3, 1011)


def test_expired_solver_deadline_still_leaves_a_verification_window():
    assert solver_budget(10, 8, 3) == 0
    assert solver_budget(10, 4, 2) == 4
    assert audit_deadline(10, 10.2, 2) == 12.2
    assert audit_deadline(10, 4, 2) == 10


def test_constant_envelope_follows_an_exact_anchor_zero():
    assert constant_bound_multiplier([0b111, 0b1001]) == 3
    assert constant_bound_multiplier([0]) == 0
    rng = np.random.default_rng(5)
    for word in range(16):
        q = rng.integers(-8, 9, size=10)
        bits = [word >> i & 1 for i in range(4)]
        monomials = bits + [bits[i]*bits[j] for i in range(4) for j in range(i+1, 4)]
        constant = -sum(int(a)*b for a, b in zip(q, monomials))
        assert abs(constant) <= constant_bound_multiplier([word])*max(map(abs, q))
