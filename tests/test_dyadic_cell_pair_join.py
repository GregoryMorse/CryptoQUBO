from itertools import product
import numpy as np
from scripts.probe_three_state_two_cells import pair_join


def test_syndrome_join_keeps_every_pair_with_compatible_low_coefficients():
    rng=np.random.default_rng(2530)
    for modulus in(4,16):
        for scale in(1,2):
            R=rng.integers(0,modulus,size=(9,16));wanted=rng.integers(0,modulus//scale,size=(9,2))
            wanted[0,0]|=1;T=wanted*scale
            pairs,actual,reduced,U=pair_join(R,T,modulus)
            assert actual==scale and np.array_equal(U,wanted)
            # The join is a necessary filter for one chosen target port,
            # not a sufficient arithmetic or two-port membership decision.
            expected=set()
            for i in range(16):
                for j in range(i+1,16):
                    if any(np.array_equal((R[:,i]*a+R[:,j]*b)&1,wanted[:,0]&1)
                           for a,b in((1,0),(0,1),(1,1))):expected.add((i,j))
            assert set(pairs)==expected


def test_normalized_join_keeps_all_actual_spans_including_lower_ideal_cancellation():
    from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
    rng=np.random.default_rng(2532)
    for m in(4,8,16):
        R=rng.integers(0,m,size=(7,12));R[:,3:6]=2*(R[:,3:6]//2)
        # Force a pair that cancels in its lowest bit but reaches a higher
        # target ideal. Also test ordinary and nonunit target coefficients.
        R[:,1]=(R[:,0]+2*rng.integers(0,m//2,size=7))%m
        for a,b in((1,m-1),(m//2,2),(0,m//2)):
            T=np.column_stack(((a*R[:,0]+b*R[:,1])%m,np.zeros(7,dtype=int)))
            if not np.any(T):continue
            pairs,*_=pair_join(R,T,m,full_span=True)
            for i in range(12):
                for j in range(i+1,12):
                    matrix=np.column_stack((R[:,i],R[:,j])).tolist()
                    if all(solve_power_of_two_modular_linear_system(matrix,T[:,p].tolist(),m)is not None for p in range(2)):
                        assert (i,j)in pairs


def test_intrinsic_column_divisibility_does_not_hide_a_non_cancelling_solution():
    R=np.array([[2,0],[0,4],[2,4],[0,0]],dtype=np.int64)
    T=np.column_stack((R[:,0]+R[:,1],np.zeros(4,dtype=int)))%8
    pairs,*_=pair_join(R,T,8,full_span=True)
    assert (0,1)in pairs
