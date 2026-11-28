import numpy as np
import pytest
from pysat.solvers import Solver
from compiler.integer_count_range import prepare
from compiler.joint_count_phase_sat import Model, solve, fractional_witness
from compiler.three_output_count_projection import parity


def cube(n):
    return np.asarray([[w >> i & 1 for i in range(n)] for w in range(1 << n)], dtype=np.int64)


def test_uniform_fractional_relaxation_is_feasible_for_every_label_table():
    B = cube(3)
    p = prepare(B)
    for bits in range(256):
        H = np.asarray([bits >> i & 1 for i in range(8)])
        assert fractional_witness(p, B, H)['every_target_has_a_feasible_continuous_relaxation']


def test_exact_cnf_signed_count_offset_and_old_parity_on_every_row():
    B = cube(4)
    p = prepare(B)
    f = np.asarray([7, -1, -2, -4, 8])
    phase = np.asarray([1, 1, 0, 1, 0])
    S = p['A'] @ f
    H = parity(S) ^ ((p['A'] @ phase) & 1)
    model = Model(p, B, H)
    for i in range(len(B)):
        model.add_row(i)
    values = S[p['minor_rows']]
    forced = [model.minor_id(j, k) * (1 if value >> k & 1 else -1)
              for j, value in enumerate(values) for k in range(4)]
    forced += [model.phase_id(j) * (1 if value else -1) for j, value in enumerate(phase)]
    with Solver(name='m22', bootstrap_with=model.cnf.clauses) as solver:
        assert solver.solve(assumptions=forced)
        decoded = model.values({abs(v): int(v > 0) for v in solver.get_model()})
        assert np.array_equal(decoded[2], f) and np.array_equal(decoded[1], phase)
        assert not np.any(decoded[-1]) and not np.any(decoded[-2])
    wrong = H.copy()
    wrong[-1] ^= 1
    broken = Model(p, B, wrong)
    for i in range(len(B)):
        broken.add_row(i)
    with Solver(name='m22', bootstrap_with=broken.cnf.clauses) as solver:
        # Fixed known count/phase excludes the altered label,not the whole family.
        assert not solver.solve(assumptions=forced)


def test_joint_search_recovers_count_and_free_phase_without_reference_seed():
    B = cube(4)
    p = prepare(B)
    H = parity(B @ np.asarray([1, 2, 4, 8])) ^ B[:, 0]
    result = solve(p, B, H, seconds=3)
    assert result['point'] is not None
    point = result['point']
    S = p['A'] @ point['count_form']
    assert np.all((S >= 0) & (S <= 15))
    assert np.array_equal(parity(S) ^ ((p['A'] @ point['phase']) & 1), H)
    assert point['physical_output_cost'] == 3


def test_joint_search_handles_nonlinear_majority_with_free_xor_phase():
    B = cube(5)
    p = prepare(B)
    H = (B[:, :3].sum(axis=1) >= 2).astype(np.int64) ^ B[:, 3] ^ B[:, 4]
    result = solve(p, B, H, seconds=4)
    assert result['point'] is not None
    assert result['all_existing_coordinate_phases_allowed']


def test_guard_nonunimodular_or_repeated_rows_is_not_a_relaxation():
    B = np.asarray([[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], dtype=np.int64)
    with pytest.raises(ValueError, match='unimodular'):
        Model(prepare(B), B, np.zeros(4, dtype=np.int64))
    B = cube(3)
    model = Model(prepare(B), B, np.zeros(8, dtype=np.int64))
    model.add_row(0)
    with pytest.raises(ValueError, match='distinct'):
        model.add_row(0)
