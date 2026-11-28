from itertools import product

import pytest

from compiler.positive_radix_split import overflow_covers, parallel_split, split_coordinate
from compiler.positive_radix_split_certificate import verify as verify_split
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    complement_shared_leaf, inverse_leaf_fingerprint, residues, verify_shared_leaf,
)
from scripts.probe_positive_radix_split import scan


def energy(leaf, bits):
    c, h, j = _zero_auxiliary_terms(leaf["coefficients"], len(bits))
    return c + sum(a * b for a, b in zip(h, bits)) + sum(
        q * bits[i] * bits[k] for (i, k), q in j.items()
    )


@pytest.mark.parametrize("rounding_sign", (1, -1))
def test_rounded_split_preserves_aligned_energy_and_decoder(rounding_sign):
    # 3(X-Y)^2 on inverse residues modulo 3. Add odd terms via a free
    # third bit whose penalty still vanishes across all covered residues.
    source = dict(
        modulus=3, target=1, left_offset=1, right_offset=1,
        variables=3, auxiliary_bits=1,
        left_weights=(1, 0, 0), right_weights=(0, 1, 0),
        coefficients=(3, 3, 3, -6, 1, -1, 0),
    )
    audit0 = verify_shared_leaf(source)
    for axis in (0, 1):
        lifted, receipt = split_coordinate(source, axis, rounding_sign=rounding_sign)
        assert receipt["guaranteed_disagreement_energy"] >= 1
        audit = verify_shared_leaf(lifted)
        assert audit["unit_pairs"] == audit0["unit_pairs"] == 2
        for bits in product((0, 1), repeat=3):
            assert energy(lifted, (*bits, bits[axis])) == energy(source, bits)
            assert residues(lifted, (*bits, bits[axis])) == residues(source, bits)
            assert energy(lifted, (*bits, 1 - bits[axis])) >= 1


def test_overflow_cover_excludes_forbidden_budget_and_covers_all_large_terms():
    linear = [65, 2, 4, 7, 0]
    couplers = {(0, 1): 86, (1, 2): -70, (2, 3): 83, (3, 4): -20}
    assert set(overflow_covers(linear, couplers, 64, 1)) == set()
    assert set(overflow_covers(linear, couplers, 64, 2)) == {frozenset((0, 2))}
    assert frozenset((0, 1, 3)) in set(overflow_covers(linear, couplers, 64, 3))


@pytest.mark.parametrize("rounding_sign", (1, -1))
def test_parallel_two_view_integer_residual(rounding_sign):
    source = dict(
        modulus=3, target=1, left_offset=1, right_offset=1,
        variables=2, auxiliary_bits=0,
        left_weights=(1, 0), right_weights=(0, 1),
        coefficients=(4, 5, -9, 0),
    )
    # Deliberately split in a non-lexicographic order.
    expanded, stages = parallel_split(source, (1, 0), rounding_sign=rounding_sign)
    assert verify_shared_leaf(expanded)["unit_pairs"] == 2
    for x, y, yy, xx in product((0, 1), repeat=4):
        bits = x, y, yy, xx
        if x == xx and y == yy:
            assert energy(expanded, bits) == energy(source, (x, y))
            assert residues(expanded, bits) == residues(source, (x, y))
        else:
            assert energy(expanded, bits) >= sum(
                s["guaranteed_disagreement_energy"] for s in stages
                if bits[s["axis"]] != bits[s["duplicate"]]
            )
    _, _, edges = _zero_auxiliary_terms(expanded["coefficients"], 4)
    assert edges[0, 2] == edges[1, 3] == 0  # No cross-view product.


def test_independent_split_certificate_rejects_child_tampering():
    parent = dict(
        modulus=3, target=1, left_offset=1, right_offset=1,
        variables=2, auxiliary_bits=0,
        left_weights=(1, 0), right_weights=(0, 1),
        coefficients=(4, 5, -9, 0),
    )
    gauged = complement_shared_leaf(parent, 3)
    child, _ = parallel_split(gauged, (1, 0))
    child["positive_radix_split"] = dict(
        parent=parent, parent_fingerprint=inverse_leaf_fingerprint(parent),
        complement_word=3, axes=(1, 0),
    )
    proof = verify_split(child)
    assert proof["all_zero_words"] == verify_shared_leaf(child)["all_zero_words"]
    q = child["coefficients"].copy()
    q[0] -= 1
    with pytest.raises(ValueError, match="split diagonal"):
        verify_split(dict(child, coefficients=q))
    with pytest.raises(ValueError, match="affine decoder"):
        verify_split(dict(child, left_offset=0))


def test_parallel_split_scan_prunes_only_the_fixed_pair_obstruction():
    parent = dict(modulus=3, target=1, left_offset=1, right_offset=1, variables=2,
                  auxiliary_bits=0, left_weights=(1, 0), right_weights=(0, 1),
                  coefficients=(4, 5, -9, 0))
    parent["verification"] = verify_shared_leaf(parent)
    stats, child = scan(parent, 4, 2, "parallel")
    assert child is None
    assert stats["fixed_pair_peak_exceeds_twice_cap"]
    stats, child = scan(parent, 5, 2, "parallel")
    assert not stats.get("fixed_pair_peak_exceeds_twice_cap")
    assert child is not None and child["metrics"]["maxQ"] <= 5
