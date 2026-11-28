import json
from pathlib import Path

from scripts.search_weighted_transducer_leaf import (
    decode_word,
    complete_partition_bases,
    enumerate_decoder_tables,
    enumerate_punctured_affine_tables,
    lifted_section_groups,
    relation_from_tables,
    expand_relation_with_auxiliary,
    flat_to_modular_coefficients,
    choose_seeded_transversal,
    choose_source_energy_transversal,
    modular_to_flat_coefficients,
    source_core_fixed_coefficients,
    source_boundary_fixed_coefficients,
)
from sat_qubo.modular_qubo import qubo_energy


def test_one_state_binary_transducer_is_identity():
    table = tuple(
        decode_word(word, 4, (0, 0), (0, 1), (0,))
        for word in range(16)
    )
    assert table == tuple(range(16))


def test_enumerator_contains_binary_decoder():
    tables = {
        item["table"]
        for item in enumerate_decoder_tables(11, 4, 1, (-1, 0, 1))
    }
    assert tuple(value % 11 for value in range(16)) in tables


def test_enumerator_allows_nonzero_all_zero_codeword():
    tables = {
        item["table"]
        for item in enumerate_decoder_tables(5, 3, 1, (-1, 0, 1))
    }
    assert any(table[0] != 0 for table in tables)


def test_one_state_machine_contains_arbitrary_additive_radix():
    weights = (1, 1, 3, 6)
    table = tuple(
        decode_word(
            word, 4, (0, 0), (0, 1), (0,),
            position_weights=weights, terminal_weight=0,
        ) % 11
        for word in range(16)
    )
    assert table == tuple(
        sum(((word >> bit) & 1) * weights[bit] for bit in range(4)) % 11
        for word in range(16)
    )


def test_relation_has_one_group_per_unit():
    table = tuple(value % 11 for value in range(16))
    positive, groups = relation_from_tables(11, table, table)
    assert len(groups) == 10
    assert all(groups)
    assert len(positive) < 256


def test_relation_supports_asymmetric_code_widths():
    left = tuple(value % 11 for value in range(16))
    right = tuple(value % 11 for value in range(32))
    positive, groups = relation_from_tables(11, left, right)
    assert len(groups) == 10
    assert all(row < (1 << 9) for group in groups for row in group)
    assert all(row < (1 << 9) for row in positive)


def test_rejected_words_are_not_leaf_positive_rows():
    table = tuple(value % 11 for value in range(15)) + (-1,)
    positive, groups = relation_from_tables(11, table, table)
    rejected_pair = 15 | (15 << 4)
    assert rejected_pair not in set(map(int, positive))
    assert len(groups) == 10


def test_punctured_affine_family_pins_only_zero_word():
    basis = (1, 2, 4, 8)
    tables = list(enumerate_punctured_affine_tables(13, basis))
    offset_three = next(item for item in tables if item["offset"] == 3)
    assert offset_three["table"][0] == 0
    assert offset_three["table"][1:] == tuple(
        (3 + word) % 13 for word in range(1, 16)
    )
    assert set(range(1, 13)) <= set(offset_three["table"])


def test_complete_partition_basis_count_at_p23_width_six():
    bases = tuple(complete_partition_bases(23, 6))
    assert len(bases) == 67
    assert all(sum(basis) == 23 for basis in bases)
    assert all(
        value <= 1 + sum(basis[:index])
        for basis in bases
        for index, value in enumerate(basis)
    )


def test_verified_p17_zero_sections_lift_to_small_p23_groups():
    path = Path(
        "research_results/fixed_modular_qubo/basis_pair_catalog/"
        "qubo_basis_pairs.jsonl"
    )
    source = next(
        json.loads(line) for line in path.read_text(encoding="utf-8").splitlines()
        if (record := json.loads(line)).get("modulus") == 17
        and record.get("mode") == "product"
        and record.get("target") == 1
        and record.get("max_abs_coefficient") == 2
    )
    left = tuple(source["left_basis"]) + (6,)
    right = tuple(source["right_basis"]) + (6,)
    groups = lifted_section_groups(23, source, left, right)
    assert groups is not None
    assert len(groups) == 22
    assert max(map(len, groups)) <= 4


def test_auxiliary_expansion_enforces_every_invalid_state():
    positive, groups = expand_relation_with_auxiliary(
        [1, 2], ((3,), (4, 5)), 3, 1,
    )
    assert tuple(positive) == (1, 9, 2, 10)
    assert groups == ((3, 11), (4, 12, 5, 13))


def test_seeded_transversal_selects_exactly_one_row_per_group():
    groups = ((1, 2, 3), (7,), (8, 9))
    first = choose_seeded_transversal(groups, 11)
    second = choose_seeded_transversal(groups, 12)
    assert all(len(group) == 1 for group in first)
    assert all(group[0] in source for group, source in zip(first, groups))
    assert all(group[0] in source for group, source in zip(second, groups))


def test_flat_to_modular_one_auxiliary_preserves_every_energy():
    # Flat order: x0,x1,a,x0x1,x0a,x1a,const.
    flat = (1, 2, 3, 4, 5, 6, 7)
    modular = flat_to_modular_coefficients(flat, 2, 1)
    assert modular == (1, 2, 4, 5, 6, 3, 7)
    for original in ((0, 0), (0, 1), (1, 0), (1, 1)):
        for auxiliary in ((0,), (1,)):
            flat_energy = (
                flat[0] * original[0] + flat[1] * original[1]
                + flat[2] * auxiliary[0]
                + flat[3] * original[0] * original[1]
                + flat[4] * original[0] * auxiliary[0]
                + flat[5] * original[1] * auxiliary[0] + flat[6]
            )
            assert qubo_energy(modular, original, auxiliary) == flat_energy
    assert modular_to_flat_coefficients(modular, 2, 1) == flat


def test_auxiliary_p23_source_sections_lift_to_p29():
    path = Path(
        "research_results/maxq2_tournament/"
        "p23_fixed_transversal_free_aux_20260812/polish/"
        "p23_q2_polished.json"
    )
    source = json.loads(path.read_text(encoding="utf-8"))
    left = tuple(source["left_basis"]) + (6,)
    right = tuple(source["right_basis"]) + (6,)
    groups = lifted_section_groups(29, source, left, right)
    assert groups is not None
    assert len(groups) == 28
    assert max(map(len, groups)) <= 4
    selected = choose_source_energy_transversal(groups, source, 8, 123)
    assert len(selected) == 28
    assert all(len(group) == 1 for group in selected)
    assert all(group[0] in source_group
               for group, source_group in zip(selected, groups))
    fixed = source_core_fixed_coefficients(source, 8, 6, 1)
    warm_with_extra_state = source_core_fixed_coefficients(
        source, 8, 6, 2, allow_extra_auxiliary=True,
    )
    assert warm_with_extra_state
    boundary = source_boundary_fixed_coefficients(source, 8, 6, 1)
    assert len(boundary) == 13
    assert set(boundary).issubset(set(fixed))
    source_flat = modular_to_flat_coefficients(
        source["coefficients"], 12, 1,
    )
    # Every source assignment has identical energy in the target core when
    # both new radix coordinates are zero.
    target_total = 15
    for source_row in (0, 1, 17, (1 << 13) - 1):
        source_bits = [(source_row >> bit) & 1 for bit in range(13)]
        target_bits = (
            source_bits[:7] + [0] + source_bits[7:12] + [0]
            + source_bits[12:]
        )
        target_feature = target_bits + [
            target_bits[i] * target_bits[j]
            for i in range(target_total) for j in range(i + 1, target_total)
        ] + [1]
        source_feature = source_bits + [
            source_bits[i] * source_bits[j]
            for i in range(13) for j in range(i + 1, 13)
        ] + [1]
        assert sum(target_feature[i] * value for i, value in fixed.items()) == (
            sum(a * b for a, b in zip(source_feature, source_flat))
        )


def test_zero_auxiliary_bounded_source_can_drive_energy_transversal():
    path = Path(
        "research_results/maxq2_tournament/linear_leaf_lift_20260813/"
        "polish/p27_q4.json"
    )
    source = json.loads(path.read_text(encoding="utf-8"))
    left = tuple(source["left_basis"]) + (2,)
    right = tuple(source["right_basis"]) + (2,)
    groups = lifted_section_groups(29, source, left, right)
    assert groups is not None and len(groups) == 28
    selected = choose_source_energy_transversal(groups, source, 9, 271)
    assert len(selected) == 28
    assert all(len(group) == 1 for group in selected)
    assert all(group[0] in source_group
               for group, source_group in zip(selected, groups))


def test_auxiliary_p23_source_sections_lift_to_composite_p25_units():
    path = Path(
        "research_results/maxq2_tournament/"
        "p23_fixed_transversal_free_aux_20260812/polish/"
        "p23_q2_polished.json"
    )
    source = json.loads(path.read_text(encoding="utf-8"))
    left = tuple(source["left_basis"]) + (2,)
    right = tuple(source["right_basis"]) + (2,)
    groups = lifted_section_groups(25, source, left, right)
    assert groups is not None
    assert len(groups) == 20
