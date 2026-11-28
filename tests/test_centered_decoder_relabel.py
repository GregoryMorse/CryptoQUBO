import json
from pathlib import Path

import numpy as np
import pytest

from sat_qubo.modular_cache import load_modular_cache, _zero_auxiliary_terms, _zero_auxiliary_vector
from scripts.enumerate_centered_decoder_labels import transformed_rref, probe
from scripts.polish_streaming_fixed_leaf import features
from scripts.probe_auxiliary_radix_relabel import combined_vector
from scripts.promote_centered_decoder_leaf import audit_and_wrap, DEFAULT_AFFINE_OUTPUT
from scripts.promote_streaming_leaf import verified_streaming_entry

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / 'research_results/compact_campaign_20261001/round139/exact23_centered_swap.json'


def certificate():
    return json.loads(REPORT.read_text(encoding='utf-8'))['certificate']


def test_relabelled_polynomial_is_exactly_the_original_under_port_permutation():
    report = json.loads(REPORT.read_text(encoding='utf-8'))
    original = load_modular_cache(ROOT / 'sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json')[23, 1, False]
    q = combined_vector(original)
    c, linear, pairs = _zero_auxiliary_terms(q, 13)
    permutation = (*report['left_indices'], *report['right_indices'])
    reverse = {old: new for new, old in enumerate(permutation)}
    expected = _zero_auxiliary_vector(c, [linear[i] for i in permutation],
        {tuple(sorted((reverse[i], reverse[j]))): v for (i, j), v in pairs.items()})
    assert tuple(expected) == tuple(certificate()['coefficients'])
    assert report['solver_used'] is False
    assert report['coefficient_search_used'] is False


def test_all_8192_integer_energies_interfaces_and_inverse_pairs_independently():
    leaf = certificate()
    bits, matrix = features(np.arange(8192, dtype=np.uint64), 13)
    energy = matrix @ np.asarray(leaf['coefficients'], dtype=np.int64)
    x = (leaf['left_offset'] + bits[:, :7] @ np.asarray(leaf['left_basis'])) % 23
    y = (leaf['right_offset'] + bits[:, 7:] @ np.asarray(leaf['right_basis'])) % 23
    assert energy.min() == 0
    assert energy[x*y % 23 != 1].min() == 1
    assert set(map(int, x)) == set(map(int, y)) == set(range(23))
    zero = np.flatnonzero(energy == 0)
    assert len(zero) == 24
    assert set(zip(map(int, x[zero]), map(int, y[zero]))) == {(a, pow(a, -1, 23)) for a in range(1, 23)}
    # The affine port shifts must scale too, not only the radix weights.
    for target in range(1, 23):
        scaled_y = (target*leaf['right_offset'] + bits[:, 7:] @ (target*np.asarray(leaf['right_basis']) % 23)) % 23
        assert np.array_equal(x*scaled_y % 23 == target, x*y % 23 == 1)


def test_exact_ring_transform_requires_unit_pivots_and_proves_its_identity():
    matrix = np.asarray([[2, 5], [1, 3], [4, 6]], dtype=np.int64)
    for modulus in (23, 25):
        reduced, transform, pivots = transformed_rref(matrix, modulus)
        assert len(pivots) == 2
        assert np.array_equal(transform @ matrix % modulus, reduced)
        assert np.array_equal(reduced[:2], np.eye(2, dtype=np.int64))
    # A nonunit5 is NOT inverted as if Z/25Z were a field.
    _, _, pivots = transformed_rref(np.asarray([[5]], dtype=np.int64), 25)
    assert pivots == []


def test_custom_partition_regenerates_the_new_leaf_without_a_coefficient_solver():
    report = probe('swap', seconds=5, left_indices=(0, 1, 2, 3, 4, 5, 7))
    assert report['status'] == 'sat'
    expected = certificate()
    for field in ('left_basis', 'right_basis', 'left_offset', 'right_offset', 'coefficients'):
        actual = report['certificate'][field]
        if isinstance(expected[field], list):
            assert tuple(actual) == tuple(expected[field])
        else:
            assert actual == expected[field]


def test_prime_power25_centering_lemma_has_no_unaccounted_ring_roots():
    # Complement equations imply B*X^2-A*B*X+A=0. The unit roots1,2,3
    # have pairwise unit differences modulo25, so interpolation is invertible.
    solutions = [(a, b) for a in range(25) for b in range(25)
                 if all((b*x*x-a*b*x+a) % 25 == 0 for x in (1, 2, 3))]
    assert solutions == [(0, 0)]


def test_15_variable_literal_maxq2_wrapper_is_in_the_catalog_and_reproducible():
    affine, wrapper = audit_and_wrap(json.loads(REPORT.read_text(encoding='utf-8')))
    assert affine['existing_variables'] == 13
    assert wrapper['existing_variables'] == 15
    assert wrapper['auxiliary_bits'] == 0
    assert max(map(abs, wrapper['coefficients'])) == 2
    assert wrapper['verification']['independent_full_wrapper_assignments'] == 32768
    assert wrapper['verification']['covered_semantics'] == 22
    _, verified, _ = verified_streaming_entry(wrapper)
    cached = load_modular_cache(ROOT / 'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json')[23, 1, False]
    assert verified[:5] == cached[:5] and verified[6:] == cached[6:]
    assert set(verified[5]) == set(cached[5])  # only raw-witness iteration order differs
    stored = json.loads(DEFAULT_AFFINE_OUTPUT.read_text(encoding='utf-8'))['entries'][0]
    assert stored['left_offset'] == 1 and stored['right_offset'] == 3
    with pytest.raises(ValueError, match='never discard'):
        verified_streaming_entry(stored)


def test_unchanged_secondary_catalog_records_keep_original_proof_metadata():
    old = json.loads((ROOT / 'research_results/compact_campaign_20261001/round116/qubo_mod_n_eq_k_maxQ2.json').read_text(encoding='utf-8'))
    new = json.loads((ROOT / 'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json').read_text(encoding='utf-8'))
    current = {row['modulus']: row for row in new['entries']}
    assert len(current) == len(old['entries'])+1
    for row in old['entries']:
        assert current[row['modulus']] == row
