from itertools import product
import pytest
from compiler.exact_local_min_projection import eliminate
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def energy(q,n,w):
    c,L,P=_zero_auxiliary_terms(q,n)
    return c+sum(v*(w>>i&1)for i,v in enumerate(L))+sum(v*(w>>i&1)*(w>>j&1)for(i,j),v in P.items())


def test_every_small_zero_field_three_neighbor_star_has_exact_quadratic_minimum():
    for incident in product(range(-2,3),repeat=3):
        if sum(incident)%2:continue
        q=list(map(int,_zero_auxiliary_vector(7,[-sum(incident)//2,1,-2,3],
            {(0,i+1):v for i,v in enumerate(incident)}|{(1,3):2})))
        p=eliminate(q,4,0)
        assert p['status']=='exact_local_minimum_quadratic_identity'
        for w in range(8):assert energy(p['coefficients'],3,w)==min(energy(q,4,w<<1),energy(q,4,(w<<1)|1))


def test_general_two_neighbor_fields_remain_quadratic_with_correct_index_shift():
    q=list(map(int,_zero_auxiliary_vector(3,[1,-2,5,-1],{(0,2):3,(1,2):-4,(0,3):2})))
    p=eliminate(q,4,2)
    for w in range(8):
        raw=(w&3)|((w>>2)<<3)
        assert energy(p['coefficients'],3,w)==min(energy(q,4,raw),energy(q,4,raw|4))


def test_nonquadratic_local_minimum_is_not_silently_truncated():
    q=list(map(int,_zero_auxiliary_vector(0,[-1,0,0,0],{(0,1):2,(0,2):2,(0,3):2})))
    p=eliminate(q,4,0)
    assert p['coefficients']is None and p['nonquadratic_terms']
    assert p['semantic_readout_and_coverage_verified_here']is False


def test_unbounded_neighborhoods_fail_closed():
    q=list(map(int,_zero_auxiliary_vector(0,[0]*8,{(0,i):1 for i in range(1,8)})))
    with pytest.raises(ValueError):eliminate(q,8,0)


def test_joint_projection_matches_scalar_minima_on_random_small_blocks():
    import random
    from compiler.exact_local_min_projection import eliminate_block
    rng=random.Random(2538)
    for _ in range(30):
        q=list(map(int,_zero_auxiliary_vector(rng.randrange(-3,4),[rng.randrange(-3,4)for _ in range(5)],
             {(i,j):rng.randrange(-3,4)for i in range(5)for j in range(i+1,5)})))
        p=eliminate_block(q,5,[1,3]);kept=[0,2,4]
        for word in range(8):
            raw=sum((word>>j&1)<<i for j,i in enumerate(kept))
            expected=min(energy(q,5,raw|((u&1)<<1)|((u>>1&1)<<3))for u in range(4))
            if p['coefficients']is not None:assert energy(p['coefficients'],3,word)==expected
            # Re-add Q_rest to the independently enumerated boundary table.
            raw_local=sum((raw>>i&1)<<j for j,i in enumerate(p['boundary']))
            rest=energy(q,5,raw)
            assert rest+p['local_minimum_table'][raw_local]==expected


def test_joint_counter_minimum_can_be_quadratic_despite_sequential_obstruction():
    from compiler.exact_local_min_projection import eliminate_block
    # Four input bits, three binary population outputs, and one copy.
    weights=[1,1,1,1,-1,-2,-4,0];L=[w*w for w in weights]
    P={(i,j):2*a*b for i,a in enumerate(weights)for j,b in enumerate(weights)if i<j and a*b}
    L[5]+=1;L[7]+=1;P[5,7]=-2
    q=list(map(int,_zero_auxiliary_vector(0,L,P)))
    p=eliminate_block(q,8,[4,5,6,7])
    assert p['coefficients']==[0]*11 and p['local_assignments_checked']==256
    with pytest.raises(ValueError):eliminate(q,8,5)  # seven incident neighbors
