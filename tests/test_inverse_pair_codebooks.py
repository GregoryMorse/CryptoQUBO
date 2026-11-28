from sat_qubo.modular_cache import load_modular_cache
from scripts.analyze_inverse_pair_codebooks import (
    code_metrics,
    gf2_holdout,
    ground_state_choices,
    representative_maps,
    symmetry_audit,
)


def test_p37_catalog_map_is_antipodal_but_not_inversion_swap_equivariant():
    entry = load_modular_cache()[(37, 1, False)]
    choices = ground_state_choices(37, entry)
    maps = representative_maps(choices)
    assert len(maps) == 1
    result = symmetry_audit(37, entry, choices, maps[0])
    assert result["ground_relation_complement_closed"]
    assert result["selected_map_complement_fraction"] == 1
    assert result["complement_semantic_map_is_negation"]
    assert result["selected_map_swap_fraction"] < 1


def test_gf2_holdout_distinguishes_forced_and_undetermined_labels():
    result = gf2_holdout(
        train_rows=((0, 0), (1, 0)),
        train_values=(0, 1),
        test_rows=((0, 0), (1, 0), (0, 1)),
        test_values=(0, 0, 1),
        degree=1,
    )
    assert result["training_consistent"]
    assert result["forced_correct"] == 1
    assert result["forced_incorrect"] == 1
    assert result["undetermined"] == 1


def test_p37_high_coordinates_form_an_exact_cyclic_shift_ladder():
    entry = load_modular_cache()[(37, 1, False)]
    choices = ground_state_choices(37, entry)
    representative_map = representative_maps(choices)[0]
    metrics = code_metrics(
        37, 2, representative_map, 6, 6, include_cyclic_design=True
    )
    assert metrics["cyclic_shift_ladders"] == [{
        "class": (3, 4, 5, 10, 11),
        "mother_antipodal": True,
        "left_coordinates": (3, 4, 5),
        "left_effective_offsets": (0, 35, 34),
        "arithmetic_progression": True,
        "step": 35,
        "right_inversion_coordinates": (10, 11),
        "right_effective_offsets": (35, 34),
        "right_offsets_are_left_offsets": True,
    }]
