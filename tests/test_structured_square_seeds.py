import json
from pathlib import Path

from scripts.construct_leaf_gap_tree import subset_residues
from scripts.generate_structured_square_seeds import unit_scaled_square_seed, structured_inputs
from scripts.probe_compact_square_radices import exact_certificate


def seed():
    path = Path(__file__).resolve().parents[1] / 'research_results/compact_campaign_20261001/round8/square13_polish2.json'
    return unit_scaled_square_seed(json.loads(path.read_text()))


def test_unit_scaled_source_preserves_complete_square_relation_and_quality():
    result = seed()
    assert tuple(result['left_basis']) == (1,2,4,8,8)
    assert tuple(result['right_basis']) == (1,3,9)
    assert result['max_abs_coefficient'] == 5
    assert result['coefficient_l1'] == 91
    assert exact_certificate(13, result['left_basis'], result['right_basis'],
                             result['coefficients'], 'test') is not None


def test_structured_inputs_include_high_repeat_and_all_cover_the_domain():
    for p in (29,31,37,41):
        rows = structured_inputs(p, seed())
        assert any(row['origin'] == 'repeated-high-dyadic' for row in rows.values())
        for row in rows.values():
            assert subset_residues(row['basis'], p) == set(range(p))
            assert (p-1).bit_length() <= len(row['basis']) <= (p-1).bit_length()+2
    assert (1,2,4,8,8,16) in structured_inputs(29, seed())
