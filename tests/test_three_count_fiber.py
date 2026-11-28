from itertools import product

from compiler.three_count_fiber import exact_count_fiber
from sat_qubo.modular_cache import _zero_auxiliary_vector
from scripts.audit_partial_alias_candidate import scalar_energy


def test_exchangeable_triples_are_exact_two_digit_minima_with_affine_offsets():
    for m,weight in ((32,16),(41,6)):
        q=list(map(int,_zero_auxiliary_vector(6,[2,2,2,3],
            {(0,1):3,(0,2):3,(1,2):3,(0,3):-1,(1,3):-1,(2,3):-1})))
        source=dict(variables=4,modulus=m,left_offset=3,right_offset=7,
                    left_weights=[weight]*3+[9],right_weights=[weight]*3+[4],coefficients=q)
        a=exact_count_fiber(source,[0,1,2]);assert a['status']=='quadratic_count_fiber'
        for child in a['candidates']:
            code=child['count_fiber']['count_at_new_codes']
            for new in range(8):
                k=code[new>>1];outside=new&1
                words=[sum(b<<j for j,b in enumerate(x))+(outside<<3)
                       for x in product((0,1),repeat=3) if sum(x)==k]
                assert scalar_energy(child['coefficients'],3,new)==min(scalar_energy(q,4,w) for w in words)
                for s in ('left','right'):
                    want=(source[s+'_offset']+k*weight+outside*source[s+'_weights'][3])%m
                    assert (child[s+'_offset']+sum(a*(new>>j&1) for j,a in enumerate(child[s+'_weights'])))%m==want
