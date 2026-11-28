from itertools import combinations
import pytest
from compiler.binary_rank_symmetrizer import discover,verify


def skew_problem(n):
    pairs=list(combinations(range(n),2));lookup={p:i for i,p in enumerate(pairs)}
    columns=[0 if i==j else 1 << lookup[tuple(sorted((i,j)))] for i in range(n) for j in range(n)]
    target=sum(1 << lookup[i,i+1] for i in range(0,n-1,2))
    return columns,target


@pytest.mark.parametrize('n',[2,3,4,5])
def test_fixed_skew_part_yields_portable_rank_lower_bound(n):
    columns,target=skew_problem(n)
    result=discover(columns,target,n,n)
    assert result['rank_lower_bound']==n//2
    assert verify(columns,target,n,n,result['symmetrizer'])['rank_lower_bound']==n//2


def test_mutated_symmetrizer_that_does_not_annihilate_kernel_is_rejected():
    columns,target=skew_problem(4)
    with pytest.raises(ValueError,match='kernel'):verify(columns,target,4,4,1)


def test_an_unrestricted_matrix_has_only_trivial_verified_lower_bound():
    assert discover([0]*6,0,2,3)['rank_lower_bound']==0
