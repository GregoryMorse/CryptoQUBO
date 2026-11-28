import itertools
import numpy as np
from scripts.verify_full_retained_fanout_bank import CanonicalProjection,echelon,remainder,column
from scripts.search_short_count_counter_exchanges import PackedAffineReducer


def test_independent_projection_matches_every_full_truth_unit_column():
    A=np.asarray([[1,*bits]for bits in itertools.product((0,1),repeat=4)],dtype=np.int64)
    affine=echelon(column(A[:,j])for j in range(A.shape[1]))
    all_space=echelon(remainder(1<<i,affine)for i in range(len(A)));P=sorted(all_space)
    coder=CanonicalProjection(A,P);values=np.eye(len(A),dtype=np.uint8)
    actual=coder.encode(coder.pack(values[coder.rows]));full=PackedAffineReducer(A).reduce(values)
    expected=np.asarray([[sum((int(row[p//64])>>(p%64)&1)<<j for j,p in enumerate(P))]for row in full],dtype=np.uint64)
    assert np.array_equal(actual,expected)
