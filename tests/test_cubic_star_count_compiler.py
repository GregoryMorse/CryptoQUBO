from itertools import product
import numpy as np
from compiler.cubic_star_count_compiler import search
from compiler.current_care_technology import pack


def replay(B,target,point):
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));S=A@np.asarray(point['count_form'])
    expected=(A@np.asarray(point['phase']))&1;zeros=0
    for i in range(len(B)):
        row_zeros=[]
        for code in range(1<<len(point['weights'])):
            t=int(S[i])-sum(w*(code>>j&1) for j,w in enumerate(point['weights']))
            energy=t*(t-1)//2
            assert energy>=0
            if not energy:
                row_zeros.append(code);parity=int(expected[i])
                for j,mask in enumerate(point['output_mask']):parity^=mask*(code>>j&1)
                assert parity==(target>>i&1)
        assert len(row_zeros)==1;zeros+=1
    assert zeros==len(B)


def test_common_pair_majority3_is_compiled_without_a_solver():
    B=np.asarray(list(product((0,1),repeat=5)),dtype=np.int64)
    H=B[:,0]^B[:,1]^(B[:,2:].sum(axis=1)>=2).astype(np.int64)
    result=search(B,pack(H),maximum_count_bits=2)
    assert result['common_coordinates']==[0,1]
    assert result['point']['physical_output_cost']==1
    replay(B,pack(H),result['point'])


def test_count_readout_reuse_removes_a_real_output_instead_of_relabeling_it():
    B=np.asarray(list(product((0,1),repeat=7)),dtype=np.int64)
    H=B[:,0]^B[:,1]^(B[:,2:].sum(axis=1)>=3).astype(np.int64)
    ordinary=search(B,pack(H),maximum_count_bits=2)
    assert ordinary['point']['physical_output_cost']==2
    lower=((B[:,2:].sum(axis=1)+1)//2)&1;augmented=np.column_stack((B,lower))
    # Adding a coordinate changes its cubic Chow vector. Transfer the
    # already discovered count as an explicit lineage seed,not an assumed
    # invariant of the spectral discovery heuristic.
    seed=[*ordinary['point']['source_aggregate_weights'],0]
    reused=search(augmented,pack(H),maximum_count_bits=2,aggregate_seeds=[seed])
    assert reused['point'] is not None
    assert reused['point']['physical_output_cost']<=1
    assert reused['point']['reused_integer_Boolean_readouts']
    replay(augmented,pack(H),reused['point'])
