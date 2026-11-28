import itertools
import numpy as np
import pytest
from scripts.search_cascaded_carry_cells import cascade_truth,pack_columns,verify_exchange
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def test_two_level_majority_complement_phase_is_replayed_on_every_input():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    roots=A[:,1:];form=np.asarray([0,1,1,0])
    u,v=cascade_truth(A,form,roots,0,2,False)
    uf,vf=cascade_truth(A,form,roots,0,2,True)
    assert np.array_equal(u,roots[:,0]*roots[:,1])
    assert np.array_equal(u,uf)
    assert np.array_equal(u^vf^v,roots[:,2])
    ua,va=cascade_truth(A,form,roots,2,-1,False)
    assert np.array_equal(va,ua*roots[:,2])
    with pytest.raises(ValueError):cascade_truth(A,np.asarray([0,3,3,0]),roots,0,1,False)


def test_cubic_cascade_is_not_mislabeled_as_quadratic_on_full_cube():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    roots=A[:,1:];u,v=cascade_truth(A,np.asarray([0,1,1,0]),roots,0,2,False)
    columns=[bit_column(A[:,i])for i in range(4)]
    quadratic=BinarySpan([*columns,*(columns[i]&columns[j]for i in range(1,4)for j in range(i+1,4))])
    assert quadratic.reduce(bit_column(u^v))[0]!=0
    _,same=cascade_truth(A,np.asarray([0,1,1,0]),roots,0,1,False)
    assert quadratic.reduce(bit_column(u^same))[0]==0


def test_truth_packing_handles_fortran_layout_and_partial_words():
    values=np.asfortranarray(np.asarray([[(i>>j)&1 for j in range(7)]for i in range(130)],dtype=np.uint8))
    packed=pack_columns(values)
    assert packed.shape==(7,3)
    for j,row in enumerate(packed):
        assert sum(int(v)<<(64*k)for k,v in enumerate(row))==bit_column(values[:,j])


def test_cascade_reuses_retained_first_state_and_checks_full_carry():
    # Repeated teacher states deliberately make an easy arithmetic control.
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=3)],dtype=np.int64)
    minor=[0,4,2,1];N=np.asarray([[1,0,0,0],[-1,1,0,0],[-1,0,1,0],[-1,0,0,1]],dtype=np.int64)
    form=np.asarray([0,1,1,0]);bank={'scalar_forms':np.asarray([form]*5)}
    root_forms=np.asarray([[0,1,0,0],[0,0,1,0]],dtype=np.int64)
    carry=(A@form)//2
    # Keep teacher0,3,4;remove1,2;v=Maj(u,x,y)=u;the new carry has four states.
    # Its parity is0,so select a zero carry target for this synthetic example.
    audit=verify_exchange(A,N,minor,np.zeros(len(A),dtype=np.int64),bank,list(range(5)),root_forms,(0,0,1,False),6,reuse=True)
    assert audit['outputs']==4 and audit['retained_first_state_reused_without_duplication']
    assert audit['integer_equation_terms'][-1]['output_terms']==[(0,1),(3,-2)]
    with pytest.raises(ValueError):verify_exchange(A,N,minor,carry,bank,list(range(5)),root_forms,(0,0,1,False),6,reuse=True)
