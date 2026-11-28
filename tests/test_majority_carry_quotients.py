from itertools import product
import numpy as np
from scripts.find_majority_carry_quotients import fingerprint,search


def test_fingerprint_is_linear_even_when_not_injective():
    assert fingerprint(0b110010^0b101101,[0,2,5])==fingerprint(0b110010,[0,2,5])^fingerprint(0b101101,[0,2,5])


def test_majority_replaces_two_carries_and_collisions_are_rechecked():
    bits=np.asarray(list(product((0,1),repeat=4)),dtype=np.int64)
    A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits]);majority=(bits[:,:3].sum(axis=1)>=2).astype(np.int64)
    old=np.column_stack([majority^bits[:,3],bits[:,3]])
    forms=np.eye(5,dtype=np.int64).tolist()
    # One fingerprint bit forces collisions: they must never become hits
    # without the full 16-row truth identity and exact affine witness.
    result=search(A,old,forms,seconds=3,fingerprint_bits=1)
    assert result['status']=='majority_carry_quotient_dictionary_complete'
    assert result['triple_candidates']==4
    assert len(result['matches'])==1
    match=result['matches'][0]
    assert match['removed_outputs']==[0,1]and match['remaining_carry_states']==1
    F=np.asarray(match['majority_forms'],dtype=np.int64)
    got=((A@F.T).sum(axis=1)>=2).astype(np.int64)
    phase=np.zeros(len(A),dtype=np.int64)
    for i in range(A.shape[1]):
        if match['phase_mask']>>i&1:phase^=A[:,i]
    assert np.array_equal(got^phase,old[:,0]^old[:,1])
