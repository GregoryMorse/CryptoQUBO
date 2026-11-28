from itertools import product
import numpy as np
from scripts.find_short_range_carry_rewrites import search


def test_complementary_majorities_have_an_affine_carry_parity_and_need_no_new_digit():
    bits=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);A=np.column_stack([np.ones(len(bits),dtype=np.int64),bits])
    teachers=np.asarray([[0,1,1,1],[1,1,1,-1]],dtype=np.int64);old=A@teachers.T//2
    roots=[[0,1,0,0],[0,0,1,0],[0,0,0,1]]
    result=search(A,old,teachers,roots,seconds=2)
    assert result['best_rewrite']['remaining_carry_states']==0
    assert result['best_rewrite']['removed_outputs']==[0,1]
    assert result['best_rewrite']['new_count_states']==0
