from itertools import product
import numpy as np
from compiler.three_output_count_projection import intervals, parity, moment_directions, project, fit
from compiler.affine_interval_projection import prepare as continuous
from compiler.integer_count_range import prepare


def test_all_three_output_root_codes_and_label_intervals():
    S = np.arange(16, dtype=np.int64)
    H = parity(S)
    lo, hi = intervals(H)
    assert np.array_equal(H[::-1], 1 - H)
    assert all(np.any((lo[i] <= s) & (s <= hi[i])) for i, s in enumerate(S))
    for s in S:
        codes = []
        for code in range(8):
            t = int(s) - 2 * code
            e = t * (t - 1) // 2
            assert e >= 0
            if not e:
                codes.append(code)
                assert code.bit_count() % 2 == H[s]
        assert codes == [s // 2]


def test_native_five_input_weighted_count_exact_interval_fit():
    B = np.asarray(list(product((0, 1), repeat=5)), dtype=np.int64)
    S = B @ np.asarray([1, 2, 4, 4, 4])
    H = parity(S)
    lo, hi = intervals(H)
    branch = np.argmax((lo <= S[:, None]) & (S[:, None] <= hi), axis=1)
    result = fit(prepare(B), H, branch)
    assert result['form'] is not None
    recovered = np.column_stack((np.ones(len(B), dtype=np.int64), B)) @ result['form']
    assert np.array_equal(parity(recovered), H)


def test_projection_perturbed_seed_and_exact_admission():
    B = np.asarray(list(product((0, 1), repeat=4)), dtype=np.int64)
    S = B @ np.asarray([1, 2, 4, 8])
    H = parity(S)
    result = project(continuous(B), H, S + .03 * np.sin(np.arange(len(B))))
    assert result['continuous_fit_found']
    fitted = fit(prepare(B), H, result['branches'])
    assert fitted['form'] is not None


def test_cubic_moment_directions_are_seeds_not_feasibility_claims():
    B = np.asarray(list(product((0, 1), repeat=5)), dtype=np.int64)
    H = B[:, 0] ^ B[:, 1] ^ (B[:, 2:].sum(axis=1) >= 2)
    result = moment_directions(B, H, maximum=4)
    assert result['common_coordinates'] == [0, 1]
    assert result['directions'] and result['status'].endswith('NOT_feasibility')
    assert all(len(d['theta']) == 5 and np.all(np.isfinite(d['theta'])) for d in result['directions'])
