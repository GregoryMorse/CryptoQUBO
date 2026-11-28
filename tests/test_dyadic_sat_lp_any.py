import numpy as np
import pytest
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict,recover_farkas_conflict,recover_support_kernel_conflict,selection_cnf,verify_rup_proof,RUPChecker


def test_signed_equality_multipliers_are_not_replaced_with_absolute_values():
    matrix=np.asarray([[1,0],[1,1],[0,1]],dtype=np.int64);bounds=np.asarray([1,0,0]);semantic=matrix
    proof=dict(gap_rows=[0],gap_weights=[1],zero_rows=[1,2],zero_weights=[-1,1])
    assert verify_farkas_conflict(matrix,bounds,semantic,proof)==1
    bad=dict(proof,zero_weights=[1,1])
    with pytest.raises(ValueError,match='coefficient'):
        verify_farkas_conflict(matrix,bounds,semantic,bad)


def test_float_ray_recovers_checked_integer_conflict():
    matrix=np.asarray([[1,0],[1,1],[0,1]],dtype=np.int64);bounds=np.asarray([1,0,0])
    proof=recover_farkas_conflict(matrix,bounds,matrix,np.asarray([1,2]),np.asarray([-1.,0,0]),np.asarray([1.,-1.]))
    assert proof is not None and proof['zero_weights']==[-1,1]
    assert verify_farkas_conflict(matrix,bounds,matrix,proof)==1


@pytest.mark.parametrize('scale',[1.,.125,1e9])
def test_ray_normalization_does_not_destroy_simple_rational_scale(scale):
    # The denominator after max-normalizing exceeds the old 65536 bound.
    # Coefficients need not be Boolean for this generic certificate verifier.
    matrix=np.asarray([[1,0],[582,167476],[0,1]],dtype=np.int64)
    bounds=np.asarray([1,0,0])
    proof=recover_farkas_conflict(matrix,bounds,matrix,np.asarray([1,2]),
        scale*np.asarray([-1.,0,0]),scale*np.asarray([1/582,-167476/582]))
    assert proof is not None
    assert proof['gap_weights']==[582] and proof['zero_weights']==[-1,167476]
    assert verify_farkas_conflict(matrix,bounds,matrix,proof)==582


def test_basic_ray_support_has_exact_integer_kernel_certificate():
    matrix=np.asarray([[1,0],[3,7],[0,1]],dtype=np.int64)
    bounds=np.asarray([1,0,0]);selected=np.asarray([1,2])
    proof=recover_support_kernel_conflict(matrix,bounds,matrix,selected,np.asarray([0,3,4]))
    assert proof['recovery_method']=='exact_integer_support_kernel'
    assert proof['gap_weights']==[3] and proof['zero_weights']==[-1,7]
    assert verify_farkas_conflict(matrix,bounds,matrix,proof)==3


def test_ambiguous_or_oversized_support_does_not_claim_infeasibility():
    matrix=np.asarray([[1],[1],[1]],dtype=np.int64)
    assert recover_support_kernel_conflict(matrix,np.asarray([1,0,0]),matrix,
        np.asarray([1,2]),np.asarray([0,3,4])) is None
    assert recover_support_kernel_conflict(matrix,np.asarray([1,0,0]),matrix,
        np.asarray([1,2]),np.arange(81)) is None


def test_bad_gap_sign_and_no_strict_contradiction_fail_closed():
    matrix=np.asarray([[1],[1]],dtype=np.int64);semantic=matrix
    proof=dict(gap_rows=[0],gap_weights=[-1],zero_rows=[1],zero_weights=[1])
    with pytest.raises(ValueError,match='positive'):
        verify_farkas_conflict(matrix,np.asarray([1,0]),semantic,proof)
    proof=dict(proof,gap_weights=[1],zero_weights=[-1])
    with pytest.raises(ValueError,match='strict'):
        verify_farkas_conflict(matrix,np.asarray([0,0]),semantic,proof)


def test_selection_cnf_allows_one_selected_zero_and_additional_actual_zeros():
    variables,clauses=selection_cnf([np.asarray([5,2]),np.asarray([9])])
    assert clauses==[[variables[5],variables[2]],[-variables[5],-variables[2]],[variables[9]]]
    assert len(variables)==3


def test_rup_checker_proves_empty_clause_and_safely_ignores_deletions():
    result=verify_rup_proof([[1,2],[-1],[-2]],['d -1 0','0'])
    assert result['independent_RUP_replay']


def test_rup_checker_rejects_fabricated_unsat_and_missing_empty_clause():
    with pytest.raises(ValueError,match='not RUP'):
        verify_rup_proof([[1,2],[-1]],['2 0','0'])
    with pytest.raises(ValueError,match='empty'):
        verify_rup_proof([[1,2],[-1]],['2 0'])


def test_propagation_handles_binary_chains_and_tautological_assumptions():
    checker=RUPChecker([[1],[-1,2],[-2,3]])
    assert checker.propagates_conflict([-3])
    assert not checker.propagates_conflict([3])
    assert checker.propagates_conflict([4,-4])


@pytest.mark.parametrize('power',[54,80])
def test_large_exact_ray_is_checked_without_overflow_or_arbitrary_rejection(power):
    matrix=np.asarray([[1],[1]],dtype=np.int64);weight=1<<power
    proof=dict(gap_rows=[0],gap_weights=[weight],zero_rows=[1],zero_weights=[-weight])
    assert verify_farkas_conflict(matrix,np.asarray([1,0]),matrix,proof)==weight
    with pytest.raises(ValueError,match='coefficient sum'):
        verify_farkas_conflict(matrix,np.asarray([1,0]),matrix,dict(proof,gap_weights=[weight+1]))


def test_large_feature_products_are_audited_with_python_integers():
    matrix=np.asarray([[1,1<<60],[1,1<<60]],dtype=np.int64)
    proof=dict(gap_rows=[0],gap_weights=[128],zero_rows=[1],zero_weights=[-128])
    assert verify_farkas_conflict(matrix,np.asarray([1,0]),matrix,proof)==128
    with pytest.raises(ValueError,match='bounded big-integer'):
        verify_farkas_conflict(matrix,np.asarray([1,0]),matrix,
            dict(proof,gap_weights=[1<<1025],zero_weights=[-(1<<1025)]))
