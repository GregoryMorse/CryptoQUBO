import itertools
import random
from compiler.zero_chart_dyadic_lift import energy


def test_cached_sparse_scalar_energy_matches_literal_integer_polynomial():
    rng=random.Random(1984)
    for n in range(1,11):
        for _ in range(20):
            q=[rng.choice((0,0,0,-17,-2,1,4,37))for _ in range(1+n*(n+1)//2)]
            pairs=list(itertools.combinations(range(n),2))
            for word in (0,(1<<n)-1,rng.randrange(1<<n)):
                expected=q[-1]+sum(q[i]*(word>>i&1)for i in range(n))
                expected+=sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in zip(pairs,q[n:-1]))
                assert energy(q,n,word)==expected


def test_mutated_coefficient_list_does_not_reuse_stale_cached_material():
    q=[1,0,0,0]
    assert energy(q,2,1)==1
    q[0]=7
    assert energy(q,2,1)==7
    q[-1]=-3
    assert energy(q,2,1)==4
