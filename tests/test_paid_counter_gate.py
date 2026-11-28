from itertools import combinations,product

import numpy as np

from scripts.probe_paid_counter_gate import (
    ADDRESS_ORDER,Mod32Basis,combine,gate_fit,majority_word,planes32,two_gate_pairs,
)
from scripts.certify_dyadic_affine_alias import energy,exact_affine_dependency,guarded_elimination


def test_joining_word_chunks_gates_exactly_the_requested_addresses():
    vals = np.array([(i+1)%2 for i in range(32)],dtype=np.int64)
    adr = np.repeat(np.array(ADDRESS_ORDER),4)
    slope = 8 * (adr%4)
    chunks = []
    for j in range(8):
        v = vals[j*4:(j+1)*4]
        chunks.append(tuple(tuple(s<<(j*4) for s in planes32(z))
                            for z in (v,v*slope[j*4:j*4+4])))
    for mask in range(256):
        g = vals*(mask>>adr&1)
        assert combine(chunks,mask)==(planes32(g),planes32(g*slope))


def test_paid_module_extension_can_help_without_mutating_base():
    span = Mod32Basis()
    span.insert(planes32(np.array([1,1,1,1],dtype=np.int64)))
    target = planes32(np.array([0,0,16,0],dtype=np.int64))
    state = planes32(np.array([0,0,1,0],dtype=np.int64))
    assert not gate_fit(span,(),target)
    assert gate_fit(span,(state,),target)
    assert not gate_fit(span,(),target)


def test_signed_majority_is_one_bit_with_exact_nonnegative_quadratic():
    rows = np.array(list(product((0,1),repeat=4)),dtype=np.int64)
    for signs in product((0,1),repeat=3):
        d,a,b = (rows[:,:3]^signs).T
        w = majority_word(d,a,b)
        U = d+a+b-2*rows[:,3]
        Q = U*(U-1)//2
        assert np.all(Q>=0)
        assert np.array_equal(Q==0,w==rows[:,3])


def test_two_gate_quotient_join_agrees_with_direct_modules():
    span = Mod32Basis()
    col = lambda a: planes32(np.array(a,dtype=np.int64))
    span.insert(col([0,0,0,4]))
    target = col([16,24,0,2])
    options = [(col(x),col(y)) for x,y in [
        ([2,0,0,0],[0,0,0,0]),([0,2,0,2],[0,0,0,0]),
        ([0,0,2,0],[0,0,0,0]),([0,0,0,0],[0,0,1,2]),
        ([4,0,0,6],[0,0,0,0]),([0,4,0,0],[0,0,0,2]),
    ]]
    expected = [(i,j) for i,j in combinations(range(len(options)),2)
                if gate_fit(span,(*options[i],*options[j]),target)]
    assert expected
    assert two_gate_pairs(span,options,target)[0]==expected


def test_guarded_affine_elimination_blocks_negative_off_cube_interpolation():
    # Old w>=0, but substitute w=a+b-1; w=-1 must not get a new zero.
    old = {(0,):1}
    new,_,certificate = guarded_elimination(old,3,0,-1,{1:1,2:1})
    cube = np.array(list(product((0,1),repeat=2)),dtype=np.int64)
    observed = energy(new,cube)
    assert certificate=={'delta_range':(1,1),'guard_scale':1}
    assert np.all(observed>=0)
    assert np.array_equal(observed==0,cube.sum(axis=1)==1)


def test_exact_affine_rank_carries_unit_identity_on_every_row():
    B = np.array(list(product((0,1),repeat=3)),dtype=np.int64)
    w = 1-B[:,0]+B[:,1]-B[:,2]
    keep = (0<=w)&(w<=1)
    C = np.c_[B[keep],w[keep]]
    term,rows = exact_affine_dependency(C)
    assert term==[1,-1,1,-1,-1]
    assert len(rows)==4
