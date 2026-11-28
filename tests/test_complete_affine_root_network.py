import numpy as np
import pytest
from scripts.analyze_complete_affine_root_network import (
    affine_root_polynomial,complete_library,exact_cone_certificate,analyze,literal_facet_completion)
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def test_exact_root_product_matches_literal_scalar_evaluations():
    for A,D in (([1,-2,3,1],2),([0,1,1,-1],1)):
        bits,F=features(range(8),3)
        q=affine_root_polynomial(A,D)
        expected=[(A[0]+sum(a*int(b)for a,b in zip(A[1:],row)))*
            (A[0]+sum(a*int(b)for a,b in zip(A[1:],row))-D)for row in bits]
        assert (F.astype(np.int64)@np.asarray(q)).tolist()==expected


def test_complete_NAE3_root_family_contains_the_signed_NAE_energy():
    cells,proof=complete_library(3,[1,2,3,4,5,6])
    assert proof['coefficient_representations_complete']
    assert proof['affine_span_rank']==4
    assert [c for c in cells if c['coefficients']==[-1,-1,-1,1,1,1,1]]


def test_parity_without_a_quadratic_separator_has_no_nontrivial_root_cell():
    cells,proof=complete_library(3,[0,3,5,6])
    assert proof['coefficient_representations_complete']and cells==[]


def test_rank_deficient_codes_never_get_a_complete_coefficient_claim():
    with pytest.raises(ValueError,match='full affine rank'):complete_library(2,[0,3])


def test_pentagon_inverse_has_a_verified_solver_free_complete_root_network():
    parent=compile_shared_inverse_leaf(13);row=analyze(parent)
    assert row['fixed_code_frustration_free_root_network_exists']
    assert row['candidate']['variables']==5
    assert row['candidate']['coefficient_solver_used']is False
    assert verify_shared_leaf(row['candidate'])['unit_pairs']==12


def test_numeric_cone_answers_need_exact_integer_certificates():
    A=np.asarray([[1,0],[0,1]],dtype=np.int64)
    assert exact_cone_certificate(A,[1,2],[1,2])['integer_cell_weights']==[1,2]
    assert exact_cone_certificate(A,[1,2],[1,2.01])is None
    dual=exact_cone_certificate(A,[-1,2],[1,0],dual=True)
    assert dual['negative_target_product']==-1
    assert min(dual['nonnegative_cell_products'])>=0


def test_complete_six_literal_extension_preserves_all_new_19_source_zeros():
    from tests.shared_inverse_ancestor_fixtures import ancestor19_Q2_8_variables
    parent=ancestor19_Q2_8_variables();roots=analyze(parent)
    report=literal_facet_completion(roots)
    assert report['all_six_axis_subsets_tested']==28
    assert report['complete_library_enumeration']
    assert report['undetectable_invalid_words']==[]
    assert verify_shared_leaf(report['candidate'])['unit_pairs']==18


def test_root_diagnostic_uses_the_explicit_verified_source_not_the_current_primary(tmp_path):
    import json
    from scripts.analyze_complete_affine_root_network import run
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    parent=compile_shared_inverse_leaf(13)
    parent=dict(parent,coefficients=[2*q for q in parent['coefficients']])
    source=tmp_path/'source.json';source.write_text(json.dumps(dict(records=[dict(candidate=parent)])))
    output=tmp_path/'roots.json';run(output,[13],source=source)
    result=json.loads(output.read_bytes())
    assert result['records'][0]['source_fingerprint']==inverse_leaf_fingerprint(parent)
