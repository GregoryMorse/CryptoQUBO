from itertools import product

import pytest

from sat_qubo.modular_qubo import direct_power_of_two_unit_product_qubo_q2
from sat_qubo.sector_trace_inverse import (
    OR_CELL, RELATION_CELL, _energy, sector_trace_128_disjoint,
    sector_trace_128_shared, sector_trace_512_disjoint, sector_trace_512_shared,
    MASKS_1024, RELATION_CELL_1024, sector_trace_1024_disjoint,
    sector_trace_1024_shared,
)


def test_or_cell_and_trace_sector_cover_every_unit_at_128():
    for a, b, z in product((0, 1), repeat=3):
        value = _energy(OR_CELL, (a, b, z))
        assert value >= 0
        assert (value == 0) == (z == (a | b))
    q, left, right, lo, ro, zeros = sector_trace_128_shared()
    assert len(zeros) == 64
    assert len(left) == len(right) == 7
    assert lo == ro == 1


def test_solver_free_128_exactly_reproduces_the_improved_catalog():
    from sat_qubo.modular_cache import load_modular_cache
    left, right, q, zeros = sector_trace_128_disjoint()
    entry = load_modular_cache()[(128, 1, False)]
    assert (left, right, q) == (entry[2], entry[3], tuple(entry[6]))
    assert len(left)+len(right) == 15
    assert max(map(abs, q)) == 2
    assert sum(c != 0 for c in q) == 27
    assert sum(map(abs, q)) == 38
    assert len(zeros) == 64


@pytest.mark.parametrize('target', [1, 3, 63, 127])
def test_solver_free_128_transports_odd_targets_without_cache(monkeypatch, target):
    import sat_qubo.modular_cache as cache
    def forbidden(*args, **kwargs):
        raise AssertionError('the OR-sector compiler must not load a catalog')
    monkeypatch.setattr(cache, 'load_modular_cache', forbidden)
    problem, encoding = direct_power_of_two_unit_product_qubo_q2(7, target)
    pairs = set()
    for pair, row, auxiliary in encoding.zero_witnesses:
        assert not auxiliary
        assert pair == problem.residues(row)
        assert _energy(encoding.coefficients, row) == 0
        pairs.add(pair)
    assert pairs == {(x, target*pow(x, -1, 128) % 128) for x in range(1, 128, 2)}


def test_eight_state_multioutput_cell_is_exact_on_all_assignments():
    for bits in product((0, 1), repeat=8):
        valid = all(bits[z] == bits[a]*bits[b] for a, b, z in (
            (0, 1, 4), (0, 2, 5), (1, 2, 6), (0, 3, 7)))
        value = _energy(RELATION_CELL, bits)
        assert value >= 0
        assert (value == 0) == valid


def test_finite_source_and_copy_counts_include_all_ports():
    q, left, right, lo, ro, zeros = sector_trace_512_shared()
    assert len(left) == len(right) == 12
    assert len(zeros) == 256
    assert all(a or b for a, b in zip(left, right))
    l, r, q, rows = sector_trace_512_disjoint()
    assert len(l)+len(r) == 22
    assert max(map(abs, q)) == 2
    assert len(rows) == 256
    assert sum(c != 0 for c in q) == 56
    assert sum(map(abs, q)) == 82


@pytest.mark.parametrize('target', [1, 3, 255, 511])
def test_public_solver_free_constructor_transports_every_odd_target(target):
    problem, encoding = direct_power_of_two_unit_product_qubo_q2(9, target)
    assert problem.n == 22
    assert encoding.nsubs == 0
    assert max(map(abs, encoding.coefficients)) == 2
    pairs = set()
    for pair, row, auxiliary in encoding.zero_witnesses:
        assert not auxiliary
        assert pair == problem.residues(row)
        assert pair[0]*pair[1] % 512 == target
        assert _energy(encoding.coefficients, row) == 0
        pairs.add(pair)
    assert pairs == {(x, target*pow(x, -1, 512) % 512) for x in range(1, 512, 2)}


def test_public_constructor_rejects_nonunit_target():
    with pytest.raises(ValueError, match='odd'):
        direct_power_of_two_unit_product_qubo_q2(9, 2)


def test_unlabelled_active_cache_copy_is_reproduced_not_trusted():
    from scripts.generate_qubo_mod_maxq2_cache import verify_candidate
    problem, encoding = direct_power_of_two_unit_product_qubo_q2(9)
    candidate = dict(modulus=512, target=1, left_basis=problem.left_basis,
                     right_basis=problem.right_basis, coefficients=encoding.coefficients,
                     source='active-cache')
    entry = verify_candidate(candidate)
    assert sum(entry[:2]) == 22
    assert not entry[7]
    assert tuple(entry[6]) == encoding.coefficients


def test_twelve_state_split_product_cell_is_exact_on_its_entire_cube():
    for bits in product((0, 1), repeat=12):
        word = sum(bits[i] << i for i in range(5))
        valid = all(bits[i] == int(word & mask == mask) for i, mask in enumerate(MASKS_1024))
        value = _energy(RELATION_CELL_1024, bits)
        assert value >= 0
        assert (value == 0) == valid


def test_solver_free1024_counts_every_copy_and_affine_offset():
    q, left, right, lo, ro, zeros = sector_trace_1024_shared()
    assert len(left) == len(right) == 16
    assert (lo, ro) == (789, 61)
    assert len(zeros) == 512
    left, right, q, zeros = sector_trace_1024_disjoint()
    assert len(left)+len(right) == 27
    assert max(map(abs, q)) == 2
    assert sum(c != 0 for c in q) == 79
    assert sum(map(abs, q)) == 112
    assert len(zeros) == 512


@pytest.mark.parametrize('target', [1, 3, 511, 1023])
def test_public_solver_free1024_transports_odd_targets_without_catalog(monkeypatch, target):
    import sat_qubo.modular_cache as cache
    def forbidden(*args, **kwargs):
        raise AssertionError('finite1024 must not load the catalog')
    monkeypatch.setattr(cache, 'load_modular_cache', forbidden)
    problem, encoding = direct_power_of_two_unit_product_qubo_q2(10, target)
    assert problem.n == 27 and encoding.nsubs == 0
    assert max(map(abs, encoding.coefficients)) == 2
    assert {pair for pair, _, _ in encoding.zero_witnesses} == {
        (x, target*pow(x, -1, 1024) % 1024) for x in range(1, 1024, 2)
    }
    for pair, row, auxiliary in encoding.zero_witnesses:
        assert not auxiliary
        assert pair == problem.residues(row)
        assert _energy(encoding.coefficients, row) == 0
