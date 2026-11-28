from itertools import combinations
import numpy as np
from scripts.match_nonroot_relation_moments import complement,quadratic_moments,score


def test_switching_and_exact_aggregate_moment_objective():
    q=(0,0,0,0,1,1,1,1,1,-1,0,1,1,-1,0,1,0,-1,0,-1,-1,0)
    B=np.asarray([[w>>i&1 for i in range(6)]for w in range(64)],dtype=np.int64)
    F=np.column_stack([B,*(B[:,i]*B[:,j]for i,j in combinations(range(6),2)),np.ones(64,dtype=np.int64)])
    for mask in(0,1,16,37,63):
        changed=complement(q,mask)
        assert np.array_equal(F@np.asarray(changed),(F@np.asarray(q))[np.arange(64)^mask])
    good=B[(F@np.asarray(q))==0];sums,gram=quadratic_moments(good)
    assert score(q,sums,gram,list(range(6)),len(good))==0
