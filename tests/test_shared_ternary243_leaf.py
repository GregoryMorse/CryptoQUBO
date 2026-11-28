import numpy as np
import pytest
from scripts.compile_shared_ternary243_leaf import compile_shared,preferred_shared,best_gauge
from scripts.compile_ternary243_merged_leaf import compile_leaf
from sat_qubo.shared_inverse_leaf import quotient_affine_candidate,verify_shared_leaf,residues,complement_shared_leaf,metrics,compile_shared_inverse_leaf
from sat_qubo.ternary_radix_qubo import TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER


def test_shared243_preserves_offsets_and_every_unit():
    leaf=compile_shared()
    assert leaf['variables']<=14 and leaf['auxiliary_bits']==0
    assert leaf['verification']['unit_pairs']==162
    assert leaf['verification']['complete_cube_assignments']==1<<leaf['variables']
    assert leaf['primary_zero_offset_catalog_eligible'] is False
    assert leaf['equivalent_zero_offset_wrapper_variables']==25


def test_independent_cube_rejects_lost_affine_source_offset():
    leaf=compile_shared();bad=dict(leaf,left_offset=(leaf['left_offset']-124)%243)
    with pytest.raises(ValueError):verify_shared_leaf(bad)


def test_quotient_only_proposes_metadata_aliases_not_certifies_them():
    source=compile_leaf(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)
    source['expected_raw_zero_words']=[source['expected_raw_zero_words'][0]]
    candidate=quotient_affine_candidate(source)
    assert candidate['variables']==0
    with pytest.raises(ValueError):verify_shared_leaf(candidate)


def test_reduced_zero_words_lift_to_source_zero_chart_and_same_residues():
    source=compile_leaf(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)
    leaf=compile_shared();expected=set(source['expected_raw_zero_words'])
    for word in leaf['verification']['all_zero_words']:
        bits=tuple((word>>i)&1 for i in range(leaf['variables']))
        old=tuple(base+(sign*bits[index] if index is not None else 0) for index,base,sign in leaf['aliases'])
        assert sum(b<<i for i,b in enumerate(old)) in expected
        x=(source['left_offset']+sum(w*b for w,b in zip(source['left_basis'],old[:9])))%243
        y=(source['right_offset']+sum(w*b for w,b in zip(source['right_basis'],old[9:])))%243
        assert residues(leaf,bits)==(x,y)


def test_preferred_rechart_and_complement_census_retain_complete_units():
    source=preferred_shared();leaf=best_gauge(source)
    assert leaf['variables']==14 and leaf['verification']['unit_pairs']==162
    assert leaf['metrics']['maxQ']<=source['metrics']['maxQ']
    assert leaf['metrics']['maxJ']==source['metrics']['maxJ']
    assert leaf['metrics']['maxh']==source['metrics']['maxh']
    assert leaf['metrics']['quadratic_terms']==source['metrics']['quadratic_terms']


def test_gauge_drops_stale_audits_and_composes_source_aliases():
    source=compile_shared();word=37;leaf=complement_shared_leaf(source,word)
    assert 'verification' not in leaf and 'metrics' not in leaf
    for zero in source['verification']['all_zero_words']:
        new_bits=tuple(((zero^word)>>i)&1 for i in range(source['variables']))
        old_bits=tuple((zero>>i)&1 for i in range(source['variables']))
        assert residues(source,old_bits)==residues(leaf,new_bits)
        old_source=tuple(b+(s*old_bits[i] if i is not None else 0) for i,b,s in source['aliases'])
        new_source=tuple(b+(s*new_bits[i] if i is not None else 0) for i,b,s in leaf['aliases'])
        assert old_source==new_source


def test_published243_compiles_solver_free_and_scales_only_unit_targets():
    leaf=compile_shared_inverse_leaf(243)
    assert leaf['variables']==13 and leaf['auxiliary_bits']==0
    assert leaf['verification']['unit_pairs']==162
    assert metrics(leaf)['maxQ']<=9 and metrics(leaf)['nnz']<=60
    scaled=compile_shared_inverse_leaf(243,7)
    assert tuple(scaled['coefficients'])==tuple(leaf['coefficients'])
    for word in leaf['verification']['all_zero_words']:
        bits=tuple((word>>i)&1 for i in range(leaf['variables']))
        x,y=residues(scaled,bits)
        assert x*y%243==7
    with pytest.raises(ValueError):compile_shared_inverse_leaf(243,3)
