import pytest

from scripts.construct_leaf_gap_tree import subset_residues
from scripts.generate_catalog_square_extensions import catalog_square_sources, one_digit_interfaces, source_pairs


def test_parents_are_real_complete_integer_certificates():
    sources = catalog_square_sources()
    assert {source['modulus'] for source in sources} == {13,16,17,19,23,25,27,32}
    assert all(source['auxiliary_bits'] == 0 for source in sources)


def test_extensions_audit_both_interfaces_and_keep_parent_ports():
    for source in catalog_square_sources():
        if source['modulus'] >= 31:
            continue
        inputs, outputs = one_digit_interfaces(31, source)
        for basis in inputs:
            assert tuple(basis[:len(source['left_basis'])]) == tuple(source['left_basis'])
            assert subset_residues(basis,31) == set(range(31))
        for basis in outputs:
            assert tuple(basis[:len(source['right_basis'])]) == tuple(source['right_basis'])
            assert {x*x % 31 for x in range(31)} <= subset_residues(basis,31)
        report = source_pairs(31, source)
        assert len(report['records']) <= 6
        assert all(row['radix_variables'] <= 14 for row in report['records'])
    with pytest.raises(ValueError, match='smaller parents'):
        one_digit_interfaces(13, catalog_square_sources()[0])
