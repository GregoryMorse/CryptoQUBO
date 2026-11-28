import numpy as np
import pytest

from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.five_input_arithmetic_cells import solve_five,transported_signed_implications


def test_signed_rule_transport_requires_all_moment_rows_on_care():
    # Use only the first two input bits and one output bit in a parity trade.
    words=tuple((i&3)|((i>>2)<<5) for i in range(8))
    negative=[w for w in words if w.bit_count()%2==0]
    positive=[w for w in words if w.bit_count()%2]
    cut=dict(certificate={**{str(w):-1 for w in negative},**{str(w):1 for w in positive}},
             required_zero_points=negative,implied_zero_points=positive)
    assert not transported_signed_implications([0,1,2], [cut])
    assert len(transported_signed_implications(range(4),[cut],use_orbits=False))==4
    assert len(transported_signed_implications(range(4),[cut]))>4
    damaged=dict(cut,certificate={**cut['certificate'],str(positive[0]):2})
    with pytest.raises(ValueError,match='moment'):
        transported_signed_implications(range(4),[damaged])


def test_exact_five_input_lane_on_a_partial_arithmetic_graph():
    pytest.importorskip('z3')
    bits=np.arange(32,dtype=np.int64)[:,None]>>np.arange(5)&1
    A=np.column_stack((np.ones(32,dtype=np.int64),bits))
    target=bits[:,0]*bits[:,1]+2*bits[:,2]*bits[:,4]
    data=dict(inputs=list(range(5)),effective_modulus=16,present=list(range(31)),
              local_affine_table=A,target_table=target,
              within_pattern_differences=np.empty((0,A.shape[1]),dtype=np.int64))
    a=solve_five(data,FiniteRelationCellCatalog(),seconds=12)
    assert a['status']=='integer_verified_five_input_relation'
    assert a['relation']['full_cube_assignments_checked']==128
    for w in range(128):
        if w&31==31 or not a['relation']['zero_truth_mask']>>w&1:continue
        x=w&31;y=w>>5
        assert (A[x]@a['local_affine_coefficients']+(y&1)*a['output_weights'][0]
                +(y>>1)*a['output_weights'][1]-target[x])%16==0
