from itertools import product
import numpy as np
from compiler.integer_count_range import prepare
from compiler.fixed_branch_gray_band import fit


def native():
    B=np.asarray(list(product((0,1),repeat=7)),dtype=np.int64)
    S=B.sum(axis=1); H=((S//2)^(S//4))&1
    return B,S,H,prepare(B)


def test_fixed_spectral_branch_recovers_the_full_seven_input_counter():
    B,S,H,problem=native(); result=fit(problem,H,(S>=4).astype(np.int64))
    assert result['form']==[0,1,1,1,1,1,1,1]
    assert result['physical_output_cost']==2
    for i,count in enumerate(S):
        zeros=[]
        for u,v in product((0,1),repeat=2):
            residual=int(count)-2*u-4*v; energy=residual*(residual-1)//2
            assert energy>=0
            if not energy:
                zeros.append((u,v)); assert (u^v)==H[i]
        assert len(zeros)==1


def test_wrong_outer_branch_is_not_called_a_global_negative():
    B,S,H,problem=native(); branches=(S>=4).astype(np.int64); branches[0]=1
    result=fit(problem,H,branches)
    assert result['form'] is None and result['LP_status']==2
    assert result['status']=='native_fixed_branch_LP_screen_NOT_global_exclusion'


def test_gapped_two_output_weights_replay_all_native_zero_codes():
    B=np.asarray(list(product((0,1),repeat=3)),dtype=np.int64);problem=prepare(B)
    H=B[:,1]^B[:,2]
    for q in (4,6,8,16):
        result=fit(problem,H,B[:,2],large_weight=q,fix_inner_branches=True)
        assert result['form'] is not None
        S=problem['A']@np.asarray(result['form'],dtype=np.int64)
        for i,count in enumerate(S):
            zeros=[]
            for u,v in product((0,1),repeat=2):
                residual=int(count)-2*u-q*v;energy=residual*(residual-1)//2
                assert energy>=0
                if not energy:zeros.append((u,v));assert (u^v)==H[i]
            assert len(zeros)==1
