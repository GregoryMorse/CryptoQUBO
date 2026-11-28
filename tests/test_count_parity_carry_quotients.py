from itertools import product
import numpy as np
from scripts.find_count_parity_carry_quotients import candidates,xor_span


def test_teacher_parity_span_is_complete():
    assert xor_span([3,5])==[0,3,5,6]


def test_parity_polarization_finds_collective_count_with_affine_phase():
    bits=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits])
    T=np.asarray([[0,1,1,1],[0,0,0,0]],dtype=np.int64)
    majority=(bits.sum(axis=1)//2)&1;old=np.column_stack([majority^bits[:,2],bits[:,2]])
    out=candidates(A,old,T,np.eye(4,dtype=np.int64).tolist(),seconds=2)
    assert out['complete']and any(c['odd_weight_mask']==7 and 3 in c['removed_output_masks']for c in out['candidates'])
    two=candidates(A,old,T,np.eye(4,dtype=np.int64).tolist(),seconds=2,root_terms=2)
    assert two['complete']and {c['odd_weight_mask']for c in out['candidates']}<={c['odd_weight_mask']for c in two['candidates']}


def test_two_root_fingerprints_match_direct_small_complete_search():
    from scripts.find_carry_product_quotients import Quotient,bit_column
    bits=np.asarray(list(product((0,1),repeat=4)),dtype=np.int64);A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits])
    T=np.asarray([[0,1,1,0,0],[0,0,1,1,0]],dtype=np.int64)
    old=np.column_stack([((bits[:,:3].sum(axis=1)//2)&1)^bits[:,3],bits[:,3]])
    forms=np.eye(5,dtype=np.int64).tolist();got=candidates(A,old,T,forms,seconds=2,root_terms=2)
    space=Quotient([bit_column(A[:,j])for j in range(5)])
    wanted=space.reduce(bit_column(old[:,0]^old[:,1]))[0];expected=set()
    for seed in xor_span([3,6]):
        for a in (0,1,2,4,8):
            for b in (0,1,2,4,8):
                mask=seed^a^b;v=np.asarray([mask>>j&1 for j in range(4)],dtype=np.int64)
                if space.reduce(bit_column(((bits@v)//2)&1))[0]==wanted:expected.add(mask)
    assert got['complete']and {c['odd_weight_mask']for c in got['candidates']}==expected
