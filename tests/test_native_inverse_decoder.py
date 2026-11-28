from itertools import product
import numpy as np
from compiler.native_inverse_decoder import rephase,valid_core_words,thresholds


def test_semantic_decoder_builder_module_imports():
    from scripts.build_native_semantic_decoder import run
    assert callable(run)


def test_phase_relabelling_uses_XOR_and_preserves_both_affine_residues():
    old=dict(modulus=16,target=1,left_offset=1,right_offset=1,left_weights=[2,4,8],right_weights=[14,12,0])
    new,difference=rephase(old,0,6,2,2)
    assert difference==6 and new['left_weights']==[10,12,8]
    for bits in product((0,1),repeat=3):
        old_bits=[bits[0],bits[1],bits[2]^bits[0]^bits[1]]
        for side in('left','right'):
            a=(old[side+'_offset']+sum(v*b for v,b in zip(old[side+'_weights'],old_bits)))%16
            b=(new[side+'_offset']+sum(v*b for v,b in zip(new[side+'_weights'],bits)))%16
            assert a==b


def test_valid_extra_minterms_are_nonnegative_not_forced_positive():
    decoder=dict(modulus=16,target=1,left_offset=1,right_offset=1,left_weights=[8,8,8],right_weights=[0,0,0])
    assert valid_core_words(range(8),decoder,3).tolist()==[True,False,False,True,False,True,True,False]
    assert thresholds([0,3,5,6],decoder,3).tolist()==[0,0,0,0]


def test_all_free_high_assignments_must_be_semantically_valid_for_zero_energy():
    decoder=dict(modulus=16,target=1,left_offset=1,right_offset=1,left_weights=[0,0],right_weights=[0,1])
    assert not np.any(valid_core_words([0,1],decoder,1))


def test_semantic_cut_selection_accepts_valid_zero_but_rejects_invalid_zero():
    from scripts.solve_semantic_native_neighborhood import choose_semantic_rows
    W=np.array([[3,7,1]]);E=np.array([[0,0,-1]]);R=np.array([[0,1,0]])
    assert set(choose_semantic_rows(W,E,R,set()))=={7,1}


def test_extra_valid_zeros_are_not_semantic_counterexamples():
    from scripts.audit_native_zero_witnesses import semantic_failure
    assert not semantic_failure(0,[1]*8)
    assert semantic_failure(0,[1]*7+[3])
    assert semantic_failure(-1,[1]*8)


def test_large_finite_label_family_keeps_and_checks_the_final_batch():
    import pytest
    decoder=dict(modulus=16,target=1,left_offset=1,right_offset=1,left_weights=[8,8,8],right_weights=[0,0,0])
    words=np.zeros(65539,dtype=np.int64);words[-3:]=[1,3,7]
    out=thresholds(words,decoder,3)
    assert len(out)==len(words)and out[-3:].tolist()==[1,0,1]
    words[-1]=8
    with pytest.raises(ValueError):thresholds(words,decoder,3)
