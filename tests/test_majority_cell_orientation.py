import copy
import json
import pytest
from compiler.majority_cell_orientation import (
    majority_table, affine_majority, cell_coefficients, extract_circuit, reconstruct, optimize)
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import verify_shared_leaf, metrics


def energy(q, word, n):
    c, a, b = _zero_auxiliary_terms(q, n)
    return c + sum(v * ((word >> i) & 1) for i, v in enumerate(a)) + sum(
        v * ((word >> i) & 1) * ((word >> j) & 1) for (i, j), v in b.items())


def parent128():
    R = [2, 4, 8, 16, 32, 64, 0]
    L = [(pow(1 + w, -1, 128) - 1) % 128 for w in R[:-1]] + [64]
    # First inverse correction = MAJ3 of the first three input bits.
    p = dict(modulus=128, target=1, variables=7, auxiliary_bits=0,
             left_offset=1, right_offset=1, left_weights=L, right_weights=R,
             coefficients=cell_coefficients(7, 6, [0, 1, 2], 0))
    p['verification'] = verify_shared_leaf(p)
    return p


@pytest.mark.parametrize('phase', range(8))
def test_signed_majority_identity_and_literal_nonnegative_cell(phase):
    sign, constant, linear = affine_majority(phase)
    q = cell_coefficients(4, 3, [0, 1, 2], phase)
    for w in range(16):
        x = w & 7
        f = majority_table(phase)[x]
        assert f == sign * int(x.bit_count() >= 2) + constant + sum(
            v * ((x >> i) & 1) for i, v in enumerate(linear))
        assert energy(q, w, 4) >= 0
        assert (energy(q, w, 4) == 0) == ((w >> 3) == f)


def test_all_terminal_reorientations_preserve_full_modular_coverage():
    p = parent128()
    circuit = extract_circuit(p)
    assert circuit['cells'] == [dict(output=6, inputs=[0, 1, 2], phase=0)]
    for phase in range(8):
        candidate = reconstruct(p, circuit, {6: phase})
        assert candidate['source_variables'] == 7
        assert verify_shared_leaf(candidate)['unit_pairs'] == 64
        assert candidate['variables'] == 7 and candidate['auxiliary_bits'] == 0


def test_bad_zero_chart_and_missing_terminal_phase_rejected():
    p = parent128()
    bad = copy.deepcopy(p)
    bad['verification']['all_zero_words'][0] ^= 1 << 6
    with pytest.raises(ValueError):
        extract_circuit(bad)
    with pytest.raises(ValueError):
        reconstruct(p, extract_circuit(p), {})


def test_finite_orientation_optimizer_reproduces_two_coefficient_cell():
    p = parent128()
    result = optimize(p, extract_circuit(p), 3)
    assert metrics(result['candidate'])['maxQ'] == 2
    assert [s['value'] for s in result['stages']] == [2, 9, 12]
    assert verify_shared_leaf(result['candidate'])['unit_pairs'] == 64


def test_summary_provenance_is_rendered_before_any_catalog_write(tmp_path, monkeypatch):
    import scripts.promote_round244_1024 as publication
    parent = parent128()
    candidate = reconstruct(parent, extract_circuit(parent), {6: 1})
    candidate['metrics'] = metrics(candidate)
    target = tmp_path / 'catalog.json'
    monkeypatch.setattr(publication, 'SHARED_CATALOG', target)
    text = publication.shared_summary(dict(entries=[candidate]))
    assert 'source_vars=7 physical_vars=7' in text
    assert not target.exists() and not target.with_suffix('.txt').exists()
    bad = copy.deepcopy(candidate)
    del bad['source_variables']
    with pytest.raises(KeyError):
        publication.shared_summary(dict(entries=[bad]))
    assert not target.exists() and not target.with_suffix('.txt').exists()


def test_high_phase_bits_are_not_silently_ignored():
    with pytest.raises(ValueError):
        cell_coefficients(4, 3, [0, 1, 2], 8)


def test_large_chart_recognition_requires_explicit_budget_not_native_cube_relaxation():
    source = dict(variables=28, target=1, auxiliary_bits=0)
    with pytest.raises(ValueError, match='small zero-auxiliary'):
        extract_circuit(source)
    with pytest.raises(ValueError, match='complete audited zero chart'):
        extract_circuit(source, maximum_variables=28)
    with pytest.raises(ValueError, match='explicit bounded'):
        extract_circuit(source, maximum_variables=29)


def test_terminal_affine_identity_transports_both_residue_decoders():
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    source = parent128(); circuit = extract_circuit(source)
    # Add a common half-unit shift controlled by the terminal carry. The
    # free top input makes this a unit-pair permutation, not loss of coverage.
    source['left_weights'][6] = 0; source['right_weights'][6] = 64
    source['verification'] = verify_shared_leaf(source)
    circuit['source_fingerprint'] = inverse_leaf_fingerprint(source)
    point = reconstruct(source, circuit, {6: 1})
    assert verify_shared_leaf(point)['unit_pairs'] == 64


def test_zero_input_gauge_orientations_are_exact_and_have_zero_constant():
    from scripts.audit_partial_alias_candidate import gray_audit
    p = parent128()
    for word in (0, 1, 7, 63):
        result = optimize(p, extract_circuit(p), 3, zero_input_word=word)
        candidate = result['candidate']
        assert candidate['coefficients'][-1] == 0
        assert metrics(candidate)['maxQ'] == 2
        assert gray_audit(candidate)['unit_pairs'] == 64
        assert verify_shared_leaf(candidate)['unit_pairs'] == 64
    with pytest.raises(ValueError, match='gauge word'):
        optimize(p, extract_circuit(p), 3, zero_input_word=64)


def test_scalar_audit_retains_default_guard_and_requires_explicit_large_budget():
    from scripts.audit_partial_alias_candidate import gray_audit
    with pytest.raises(ValueError, match='guard'):
        gray_audit(dict(variables=24, modulus=4096, target=1))
    with pytest.raises(ValueError, match='guard'):
        gray_audit(dict(variables=25, modulus=4096, target=1), maximum_variables=24)


def test_joint_global_gauge_reconstructs_cell_sum_and_modular_semantics():
    from compiler.majority_cell_orientation import optimize_global_gauge
    from sat_qubo.shared_inverse_leaf import complement_shared_leaf, inverse_leaf_fingerprint
    p = parent128(); circuit = extract_circuit(p)
    result = optimize_global_gauge(p, circuit, 3)
    point = result['candidate']
    expected = reconstruct(p, circuit, result['selected_phases'])
    expected = complement_shared_leaf(expected, result['selected_complement_gauge_word'])
    assert inverse_leaf_fingerprint(point) == inverse_leaf_fingerprint(expected)
    assert metrics(point)['maxQ'] == 2
    assert verify_shared_leaf(point)['unit_pairs'] == 64


def test_independent_replay_survives_JSON_and_rejects_changed_witnesses():
    from scripts.probe_terminal_majority_orientation import replay
    from scripts.publish_compact_ternary_frontier import independent_check
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    parent = parent128()
    circuit = extract_circuit(parent)
    point = reconstruct(parent, circuit, {6: 1})
    scalar, point['verification'] = independent_check(point)
    report = dict(verified_candidate_parent_portfolio=[parent], records=[dict(
        parent_fingerprint=inverse_leaf_fingerprint(parent), circuit=circuit,
        candidate=point, orientation=dict(selected_phases={6: 1}),
        independent_scalar_audit=scalar)])
    assert replay(report)['verified_strict_improvements'] == 1
    transported = json.loads(json.dumps(report))
    assert replay(transported) == replay(report)
    transported['records'][0]['candidate']['verification']['witnesses'][0][0] += 1
    with pytest.raises(ValueError, match='replay changed'):
        replay(transported)
