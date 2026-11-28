import numpy as np
import pytest
from compiler.quaternary_carry_fit import verify_form,relaxed_fit,threshold_diagnostic,verify_threshold_obstruction,recover_threshold_dual
from compiler.affine_root_qubo import adjacent_root_penalty
from compiler.zero_chart_dyadic_lift import energy


def test_three_majority_tetrahedron_outputs_have_one_quaternary_count_form():
    # XOR of three faces is the fourth majority; no inverse-specific care.
    B=np.asarray([[w>>i&1 for i in range(4)]for w in range(16)],dtype=np.int64)
    target=np.asarray([int(a+b+c>=2)^int(a+b+d>=2)^int(a+c+d>=2)for a,b,c,d in B],dtype=np.int64)
    assert verify_form(B,target,(0,0,1,1,1))
    result=relaxed_fit(B,target,seconds=1)
    assert result['form']is not None and verify_form(B,target,tuple(result['form']))


def test_parity_of_three_independent_bits_is_not_misreported_as_an_exact_root():
    B=np.asarray([[w>>i&1 for i in range(3)]for w in range(8)],dtype=np.int64);target=B.sum(axis=1)%2
    result=relaxed_fit(B,target,seconds=1)
    assert result['form']is None and not result['exact_unsatisfiability_proved']


def test_general_integer_root_is_safe_even_when_total_is_not_Boolean_off_care():
    q=adjacent_root_penalty(1,(3,-1,-2))
    for word in range(8):
        S=1+3*(word&1)-(word>>1&1);z=word>>2&1;E=energy(q,3,word)
        assert E>=0 and (E==0)==(S-2*z in(0,1))


def test_float_forms_nonBoolean_data_and_overflow_inputs_are_rejected():
    B=np.asarray([[0],[1]],dtype=np.int64);z=np.asarray([0,1],dtype=np.int64)
    with pytest.raises(ValueError):verify_form(B,z,(0,2.0))
    with pytest.raises(ValueError):verify_form(B,z,(0,2**41))
    with pytest.raises(ValueError):relaxed_fit(np.asarray([[2]],dtype=np.int64),[0])


def test_threshold_dual_is_an_exact_one_output_obstruction_not_an_LP_guess():
    B=np.asarray([[w>>i&1 for i in range(3)]for w in range(8)],dtype=np.int64);z=B.sum(axis=1)%2
    result=threshold_diagnostic(B,z,seconds=1)
    assert result['status']=='exact_one_output_quadratic_obstruction'
    assert verify_threshold_obstruction(B,z,result['certificate'])['exact_one_output_quadratic_relation_obstruction']
    bad=dict(rows=[r.copy()for r in result['certificate']['rows']]);bad['rows'][0][1]+=1
    with pytest.raises(ValueError):verify_threshold_obstruction(B,z,bad)


def test_threshold_positive_has_no_unwarranted_quadratic_certificate_claim():
    B=np.asarray([[w>>i&1 for i in range(3)]for w in range(8)],dtype=np.int64);z=(B.sum(axis=1)>=2).astype(np.int64)
    result=threshold_diagnostic(B,z,seconds=1)
    assert result['status']=='exact_threshold_possible_NOT_a_QUBO_certificate'
    A=np.column_stack((np.ones(8,dtype=np.int64),B))
    assert np.all((1-2*z)*(A@np.asarray(result['integer_separator']))>0)


def test_exact_dual_support_recovery_does_not_depend_on_float_denominators():
    B=np.asarray([[0,0,0],[1,1,1],[1,0,0],[0,1,0],[0,0,1]],dtype=np.int64)
    z=np.asarray([0,0,1,1,1],dtype=np.int64)
    cert=recover_threshold_dual(B,z,list(range(5)))
    assert cert=={'rows':[[0,2],[1,1],[2,1],[3,1],[4,1]]}
    assert verify_threshold_obstruction(B,z,cert)['support_rows']==5


def test_two_output_binary_count_fit_and_complement_sum_are_exact():
    B=np.asarray([[w>>i&1 for i in range(7)]for w in range(128)],dtype=np.int64)
    K=B.sum(axis=1)//2
    result=relaxed_fit(B,K,seconds=1,outputs=2,complement_sum=7)
    assert result['form']is not None and verify_form(B,K,tuple(result['form']),outputs=2)
    assert 2*result['form'][0]+sum(result['form'][1:])==7
    with pytest.raises(ValueError):verify_form(B,K,tuple(result['form']))
