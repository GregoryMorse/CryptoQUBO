from itertools import combinations
from compiler.quadratic_obstruction_gauge import anchored_cubic_moments,xor_gauge_word


def moments(points,width):
    masks=[0,*(1<<i for i in range(width)),*((1<<i)|(1<<j)for i,j in combinations(range(width),2))]
    return [sum(a for w,a in points if w&m==m)for m in masks]


def test_cubic_moment_condition_exactly_predicts_quadratic_obstruction_transfer():
    # Alternating cube signs cancel every monomial of degree<3.
    for active in((0,1,2),(0,1,3),(0,2,3)):
        points=[]
        for subset in range(8):
            w=sum((subset>>j&1)<<i for j,i in enumerate(active));points.append((w,(-1)**subset.bit_count()))
        assert not any(moments(points,4))
        M=anchored_cubic_moments(points,3,4,3)
        for axis in range(3):
            changed=[(xor_gauge_word(w,axis,3),a)for w,a in points]
            assert (not any(moments(changed,4)))==(not any(M[axis]))
