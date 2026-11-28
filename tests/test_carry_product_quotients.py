from itertools import product
import numpy as np
from scripts.find_carry_product_quotients import Quotient,bit_column,search


def test_quotient_reduction_keeps_missing_high_pivots_and_exact_phase():
    space=Quotient([0b0011,0b0101])
    target=0b1000^0b0011^0b0101;residual,phase=space.reduce(target)
    assert residual==0b1000 and phase==3


def test_whole_carry_parity_can_remove_an_affine_phase_without_XOR_gadget():
    bits=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits])
    old=np.column_stack([(bits[:,0]*bits[:,1])^bits[:,2],bits[:,2]])
    forms=[[0,1,0,0],[0,0,1,0],[0,0,0,1]]
    result=search(A,old,forms,seconds=2)
    full=[c for c in result['one_product_rewrites']if c['removed_outputs']==[0,1]]
    assert full and full[0]['remaining_carry_states']==1
    assert bit_column(old[:,0]^old[:,1])==bit_column(bits[:,0]*bits[:,1])
