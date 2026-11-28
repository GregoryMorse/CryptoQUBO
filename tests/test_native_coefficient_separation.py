import numpy as np
import pytest
from scripts.solve_native_coefficient_separation import choose_rows, control


def test_float_violations_are_not_truncated_or_marked_already_active():
    words = np.array([[11, 12, 13], [21, 22, 23]])
    energies = np.array([[.9, .2, 1.], [.3, .8, -2.]])
    invalid = np.ones_like(words, dtype=bool)
    active = {23}
    result = choose_rows(words, energies, invalid, active)
    assert result == [12, 21, 11]
    assert active == {23}


def test_duplicate_flip_words_are_added_only_once_and_shape_is_guarded():
    words = np.array([[7, 8], [7, 9]])
    E = np.array([[0., 0.], [-1., 2.]])
    assert choose_rows(words, E, np.ones_like(words, dtype=bool), set(), 2) == [7, 8]
    with pytest.raises(ValueError):
        choose_rows(words, E[:, :1], np.ones_like(words, dtype=bool), set())


def test_license_free_backend_passes_exact_full_cube_controls(tmp_path):
    import json
    output = tmp_path / 'controls.json'
    control(output, 'highs')
    r = json.loads(output.read_text())
    assert r['status'] == 'direct_native_coefficient_controls_passed'
    assert r['positive']['maxQ'] == 3
    assert r['positive']['integer_native_coefficients'] == 7
    assert r['negative']['trace'][0]['solver_status'] == 2
    assert any(row.get('new_radius_two_cuts') for row in r['incremental_separation']['trace'])


def test_state_preserving_backend_reoptimizes_missing_constraints(tmp_path):
    import json
    pytest.importorskip('highspy')
    output = tmp_path / 'native-controls.json'
    control(output, 'highspy')
    r = json.loads(output.read_text())
    assert r['status'] == 'direct_native_coefficient_controls_passed'
    assert any(row.get('new_radius_two_cuts') for row in r['incremental_separation']['trace'])
    assert r['incremental_separation']['native_model_and_LP_basis_preserved']


def test_rational_reconstruction_obeys_zero_equations_exactly():
    from scripts.exactify_native_neighborhood_lp import reconstruct
    q = np.array([-.5, .25, 1.])
    numerator, denominator = reconstruct(q, [[4, 0, 2]], [0], 4)
    assert numerator.dtype == np.int64
    assert 4*numerator[0]+2*numerator[2] == 0
    assert np.max(np.abs(numerator/denominator-1.02*q)) < 1e-6


def test_independent_rational_audit_checks_literal_changed_words():
    from scripts.audit_rational_native_neighborhood import audit
    q = [0, 0, 6, 2, -4, -4, 0]
    r = audit(q, 2, 3, [0, 1, 2, 7], [3, 4, 5, 6])
    assert r['literal_neighborhood_words_with_duplicates'] == 24
    assert r['minimum_radius_two_energy_numerator'] == 2
    with pytest.raises(ValueError):
        audit(q, 3, 3, [0, 1, 2, 7], [3, 4, 5, 6])


def test_native_time_slice_does_not_add_cumulative_runtime(tmp_path, monkeypatch):
    hs = pytest.importorskip('highspy')
    original = hs.Highs
    limits = []
    class Wrapped:
        def __init__(self):
            self.native = original()
        def __getattr__(self, name):
            return getattr(self.native, name)
        def getRunTime(self):
            return 1000.
        def setOptionValue(self, name, value):
            if name == 'time_limit':
                limits.append(value)
            return self.native.setOptionValue(name, value)
    monkeypatch.setattr(hs, 'Highs', Wrapped)
    control(tmp_path/'timed.json', 'highspy')
    assert limits and all(0 < value <= 12 for value in limits)
