from itertools import permutations,product

import numpy as np

from compiler.prime_orbit_readout import fit
from sat_qubo.modular_qubo import solve_prime_modular_linear_system


def test_negation_switch_matches_brute_force_on_all_four_corner_labelings():
    A=np.array([[1,a,b] for a,b in product((0,1),repeat=2)])
    for x in permutations((1,2,3,4)):
        T=np.array([[a,pow(a,-1,5)] for a in x]);rows=np.array([a in (2,3) for a in x])
        expected=[]
        for toggle in (0,1):
            wanted=T.copy()
            if toggle:wanted[rows]=(-wanted[rows])%5
            if all(solve_prime_modular_linear_system(A.tolist(),w.tolist(),5) for w in wanted.T):
                expected.append([2] if toggle else [])
        result=fit(A,T,5,'negation')
        assert [s['switched'] for s in result['solutions']]==expected


def test_klein_decomposition_matches_independent_brute_group_action():
    p=7;A=np.column_stack((np.ones(6,dtype=np.int64),[(i>>np.arange(3))&1 for i in range(6)]))
    rng=np.random.default_rng(57)
    for _ in range(15):
        x=rng.permutation(np.arange(1,p));T=np.array([[i,pow(int(i),-1,p)] for i in x])
        orbits=np.minimum.reduce((T[:,0],T[:,1],(-T[:,0])%p,(-T[:,1])%p));valid=False
        for choices in product(range(4),repeat=len(set(orbits))):
            W=T.copy()
            for orbit,code in zip(sorted(set(orbits)),choices):
                block=T[orbits==orbit]
                if code&1:block=block[:,::-1]
                W[orbits==orbit]=(-block if code&2 else block)%p
            if all(solve_prime_modular_linear_system(A.tolist(),w.tolist(),p) for w in W.T):valid=True
        assert bool(fit(A,T,p,'klein')['solutions'])==valid
