import time

import numpy as np

from compiler.quotient_witness_separator import (parity_conflicts,replay_parity_clause,search,
    seed_parity_conflicts,separate_chart)


def test_exact_trades_and_lp_duals_exclude_fixed_parity_witnesses():
    good=[0,3,5,6];labels=np.full(8,-1,dtype=np.int64);labels[good]=0
    cuts=list(parity_conflicts(good,labels,3));assert cuts
    assert set(cuts[0]['required_zero_points'])==set(good)
    d=separate_chart(3,labels,good,time.monotonic()+5,trades=False)
    assert d['status']=='exact_infeasible_chart' and d['reason']=='rational_dual'


def test_complete_separator_accepts_redundant_valid_words():
    decoder=dict(variables=3,modulus=3,left_offset=1,right_offset=1,
                 left_weights=[1,0,0],right_weights=[0,1,0])
    a=search(decoder,[0,7],seconds=5)
    assert a['status']=='integer_verified_separator'
    assert a['arithmetic_valid_words']==4 and a['semantics']==2


def test_seed_first_preserves_the_inherited_arithmetic_chart():
    decoder=dict(variables=3,modulus=3,left_offset=1,right_offset=1,
                 left_weights=[1,0,0],right_weights=[0,1,0])
    a=search(decoder,[0,7],seconds=5,seed_limit=500,try_seed_first=True)
    assert a['status']=='integer_verified_separator'
    assert a['witnesses']==[0,7] and a['changed_witnesses']==0
    assert any(reason.startswith('inherited_seed:') for reason in a['reasons'])


def test_vectorized_trades_have_exact_quadratic_moments():
    labels=np.array([0,-1,-1,1,-1,2,3,-1]);clauses=list(seed_parity_conflicts(labels,time.monotonic()+4))
    assert clauses==[(0,3,5,6)]
    assert replay_parity_clause(3,labels,clauses[0])['contradicting_positive_points']==[1,2,4,7]


def test_sparse_float_support_is_reconstructed_as_an_exact_dual():
    from compiler.quotient_witness_separator import _exact_dual_support
    F=np.array([[2,3,0],[0,7,9],[1,0,0]],dtype=np.int8)
    y=next(_exact_dual_support(F,np.array([.9999999,-.6666667,.5185185])))
    assert tuple(F@np.array(y,dtype=np.int64))==(0,0,y[0]) and y[0]>0


def test_fraction_free_recovery_preserves_nonintegral_free_directions():
    from fractions import Fraction
    from compiler.quotient_witness_separator import _exact_affine_solution
    A=np.array([[3,2],[6,4]],dtype=np.int64)
    sol=_exact_affine_solution(A,np.array([1,2]),np.array([.2,.2]))
    assert sol==[Fraction(1,5),Fraction(1,5)]
    assert _exact_affine_solution(A,np.array([1,3]),np.array([.2,.2])) is None


def test_deferred_charts_do_not_turn_inconclusive_trials_into_unsat(monkeypatch):
    import compiler.quotient_witness_separator as module
    decoder=dict(variables=3,modulus=3,left_offset=1,right_offset=1,
                 left_weights=[1,0,0],right_weights=[0,1,0])
    monkeypatch.setattr(module,'separate_chart',lambda *a,**kw:dict(status='unknown_numerical_or_budget',detail='control'))
    a=module.search(decoder,[0,7],seconds=5,defer_unknown=6)
    assert a['status']=='unknown_deferred_charts' and a['deferred_unknown_charts']==4
    assert not a['exact_conflicts']
