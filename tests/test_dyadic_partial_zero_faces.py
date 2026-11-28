import copy
import json
from pathlib import Path
import pytest
from scripts.refine_dyadic_partial_zero_faces import validate_seed
from scripts.probe_dyadic_repeated_input_lift import make_case


def source_and_case():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    parent=json.loads((root/'round264/parent512_portfolio.json').read_text())['representatives'][7]['certificate']
    source=json.loads((root/'round266/class_07_digit1.json').read_text())
    return source,make_case(parent,1)


def test_actual_partial_face_is_feasible_and_has_49_not_64_groups():
    source,case=source_and_case()
    *_,covered=validate_seed(case,source)
    assert int(covered.sum())==49 and len(covered)==64


def test_false_coverage_is_rejected():
    source,case=source_and_case();source=copy.deepcopy(source)
    source['best_numeric_candidate']['covered_groups']=64
    with pytest.raises(ValueError,match='coverage'):
        validate_seed(case,source)


def test_invalid_zero_polynomial_seed_is_rejected():
    source,case=source_and_case();source=copy.deepcopy(source)
    source['best_numeric_candidate']['numeric_coefficients']=[0]*len(source['best_numeric_candidate']['numeric_coefficients'])
    with pytest.raises(ValueError,match='cone'):
        validate_seed(case,source)
