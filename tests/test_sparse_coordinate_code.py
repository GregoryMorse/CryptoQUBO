from random import Random
from itertools import product
from compiler.sparse_coordinate_code import compact_coordinates,sparse_checks


def test_compact_coordinate_and_sparse_row_equivalence_on_every_selector():
    rng=Random(920);columns=[rng.randrange(1,256)for _ in range(8)];target=columns[0]^columns[3]^columns[7]
    basis,compact,t=compact_coordinates(columns,target);rows,rhs,proof=sparse_checks(compact,t,len(basis))
    assert proof['nonzeros_after']<=proof['nonzeros_before']and proof['exact_equivalence_replayed']
    for selected in product((0,1),repeat=len(columns)):
        original=0
        for take,column in zip(selected,columns):
            if take:original^=column
        code=sum(take<<j for j,take in enumerate(selected))
        assert (original==target)==all((code&row).bit_count()%2==r for row,r in zip(rows,rhs))
