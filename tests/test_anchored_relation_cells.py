from itertools import combinations
from compiler.anchored_relation_cells import canonical_anchored_cell


def test_anchored_canonicalization_preserves_distinguished_coordinate_and_free_symmetry():
    q=(1,2,3,0,-1,1,1,-2,0,1,0,2,1,-1,0,0,1,2,1,-1,2,3)
    positions={ij:6+k for k,ij in enumerate(combinations(range(6),2))}
    reference,_=canonical_anchored_cell(q,3)
    for order in((3,0,1,2,4,5),(1,4,3,5,0,2),(5,4,3,2,1,0)):
        permuted=(*(q[i]for i in order),*(q[positions[tuple(sorted((order[i],order[j])))]]for i,j in combinations(range(6),2)),q[-1])
        result,chosen=canonical_anchored_cell(permuted,order.index(3))
        assert result==reference and chosen[0]==order.index(3)
