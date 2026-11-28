import json
from pathlib import Path
import pytest
from scripts.polish_promoted_carry_core import copy_objective_shift,assembled_score,load_source
from scripts.polish_streaming_fixed_leaf import score
from scripts.disjoint_shared_inverse_leaf import disjoint_affine_record
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.wrap_affine_unit_leaf import wrapped_coefficients


def test_actual_COPY_offset_maximum_includes_home_linear_and_constant():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    data=json.loads((root/'round465/vector4096.json').read_text());case=data['compiled_core']
    source=json.loads((root/'round487/disjoint4096.json').read_text())['source_compositional_audit']['shared_leaf']
    shift=copy_objective_shift(case)
    assert assembled_score(case['seed'],shift)[0]==5
    # Perturbing a linear term is NOT a certificate, just an exact objective
    # mapping check. Do not invoke or bypass a semantic certificate verifier.
    base=disjoint_affine_record(source)
    original=wrapped_coefficients(base)
    assert score(original)[0]==assembled_score(case['seed'],shift)[0]
    assert sum(shift[:-1])==8 and shift[-1]==1
    with pytest.raises(ValueError):copy_objective_shift(dict(case,left_weights=[0]*case['width']))


def test_objective_shift_is_not_the_contracted_norm():
    case=dict(width=2,left_weights=(2,4),right_weights=(2,0))
    shift=copy_objective_shift(case)
    assert tuple(shift)==(1,0,0,1)
    assert assembled_score((2,0,0,0),shift)[0]==3
    assert assembled_score((-2,0,0,0),shift)[0]==2


def test_right_only_home_receives_no_phantom_COPY_linear_term():
    leaf=dict(modulus=3,target=1,variables=2,auxiliary_bits=0,left_offset=1,right_offset=1,
              left_weights=(1,0),right_weights=(1,1),coefficients=(0,5,0,0))
    # z1=0 yields exactly the two inverses (1,1),(2,2). Its right-only
    # port must not be duplicated, charged +1, or called an auxiliary.
    shift=copy_objective_shift(dict(width=2,left_weights=(1,0),right_weights=(1,1)))
    assert tuple(shift)==(1,0,0,1)
    compiled=compile_copy_compositional_leaf(leaf)
    assert compiled['existing_variables']==5 and len(compiled['copy_pairs'])==1
    assert compiled['max_abs_coefficient']==assembled_score(leaf['coefficients'],shift)[0]==5
    assert compiled['verification']['covered_semantics']==2


def test_current36_source_is_positively_reaudited_not_trusted_from_negative_report():
    root=Path(__file__).resolve().parents[1]/'research_results/compact_campaign_20261001'
    saved=json.loads((root/'round480/support8192.json').read_text())
    case,proof=load_source(saved)
    assert case['width']==20 and proof['disjoint_variables']==36
    assert proof['independent_full_source_cube_verified']
    assert proof['shared_leaf']['verification']['unit_pairs']==2048
    # This canonical home-COPY export is not the incumbent's optimized
    # physical distribution: it starts at7 although the catalog has6.
    # Any catalog admission must compare to6, not only to this baseline.
    assert assembled_score(case['seed'],copy_objective_shift(case))[0]==7
