from itertools import product
import numpy as np
from sat_qubo.modular_qubo import qubo_energy
from scripts.decompose_verified_root_cells import root_penalty,inverse_expressions,transfer_root,span_certificate


def test_integer_root_polynomial_is_nonnegative_and_vanishes_exactly_at_adjacent_roots():
    for constant,row in ((0,(1,1,1,-2)),(-2,(1,1,2,-1)),(1,(-3,2,1,0))):
        q=root_penalty(constant,row)
        for bits in product((0,1),repeat=len(row)):
            u=constant+sum(a*b for a,b in zip(row,bits))
            assert qubo_energy(q,bits)==u*(u-1)//2>=0
            assert (qubo_energy(q,bits)==0)==(u in (0,1))


def test_transferred_root_is_a_global_integer_affine_identity_up_to_complement():
    forms=((0,(1,1,-1)),(0,(1,0,0)))
    derivation=dict(pivots=(0,1),forms=forms,kept_old_axes=(2,0,1),retired_axes=())
    inverse=inverse_expressions(3,derivation);original=(-1,(2,-1,1));new=transfer_root(original,inverse)
    old_values=[];new_values=[]
    for bits in product((-1,0,1,2),repeat=3):
        forward=list(bits)
        for axis,(c,row) in zip(derivation['pivots'],forms):forward[axis]=c+sum(a*b for a,b in zip(row,bits))
        forward=[forward[i] for i in derivation['kept_old_axes']]
        assert tuple(c+sum(a*b for a,b in zip(row,forward)) for c,row in inverse)==bits
        old_values.append(original[0]+sum(a*b for a,b in zip(original[1],bits)))
        new_values.append(new[0]+sum(a*b for a,b in zip(new[1],forward)))
    assert new_values==old_values or new_values==[1-v for v in old_values]


def test_exact_span_separator_annihilates_every_cell_but_not_the_target():
    C=np.asarray(((1,0,0),(0,1,0)),dtype=np.int64)
    proof,rank=span_certificate(C,(0,0,1))
    assert rank==2 and proof['target_product']!=0 and proof['cell_products']==[0,0]
    assert span_certificate(C,(2,-1,0))==(None,2)


def test_integer_semantic_scan_can_skip_zero_storage_without_dropping_assignments():
    from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
    case=dict(width=3,modulus=64,left_offset=1,right_offset=1,left_weights=(0,0,0),right_weights=(0,0,0))
    oracle=HalfCubeOracle(case);q=(0,)*7
    _,full=oracle.scan(q,exact=True);_,small=oracle.scan(q,exact=True,collect_zero_words=False)
    assert full['assignments']==small['assignments']==8 and full['all_zero_words']==list(range(8))
    assert small['all_zero_words']==[] and small['zero_words_NOT_collected']
