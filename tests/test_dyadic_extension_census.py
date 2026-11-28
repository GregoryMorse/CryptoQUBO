from itertools import product
import numpy as np
import pytest
from compiler.dyadic_extension_census import census, extension_signature


def test_cyclic_signatures_identify_old_affine_shift_and_negation():
    bits = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64)
    h = bits[:, 0] * bits[:, 1]
    other = (1-bits[:, 0]) * bits[:, 1]
    first = extension_signature(bits, h, 8); second = extension_signature(bits, other, 8)
    assert first['module_key'] == second['module_key']
    assert first['extension_order'] == 8
    assert extension_signature(bits, bits[:, 0], 8)['already_in_old_module']


def test_parity_is_a_proper_torsion_submodule_not_equal_to_majority():
    bits = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64)
    majority = (bits.sum(axis=1) >= 2).astype(np.int64)
    parity = np.bitwise_xor.reduce(bits, axis=1)
    a = extension_signature(bits, majority, 8); b = extension_signature(bits, parity, 8)
    assert a['extension_order'] == 8 and b['extension_order'] == 4
    assert a['module_key'] != b['module_key']


def test_small_full_cube_gate_census_matches_literal_module_images():
    bits = np.asarray(list(product((0, 1), repeat=3)), dtype=np.int64); m = 4
    report = census(bits, m)
    assert report['statistics'] == dict(gate_functions=4, already_in_old_module=0,
        primitive_gate_extensions=4, proper_nontrivial_torsion_extensions=0, distinct_nontrivial_modules=4)
    B = np.column_stack((np.ones(len(bits), dtype=np.int64), bits))
    signatures = []; images = []
    for h in (bits[:, 0]*bits[:, 1], bits[:, 0]*bits[:, 2], (1-bits[:, 0])*bits[:, 1]):
        signatures.append(extension_signature(bits, h, m)['module_key'])
        E = np.column_stack((B, h))
        coefficients = np.asarray(list(product(range(m), repeat=E.shape[1])), dtype=np.int64)
        images.append({tuple(row) for row in (E @ coefficients.T % m).T})
    for i in range(3):
        for j in range(3):
            assert (signatures[i] == signatures[j]) == (images[i] == images[j])


def test_non_dyadic_input_is_not_silently_classified():
    bits = np.asarray(list(product((0, 1), repeat=2)), dtype=np.int64)
    with pytest.raises(ValueError): extension_signature(bits, bits[:, 0], 7)
