import numpy as np
from scripts.close_sat_lp_repair_rounds import gray_energies
from scripts.polish_streaming_fixed_leaf import features


def test_gray_energy_updates_match_direct_quadratic_features():
    left,right=[1,3],[2,4]
    coefficients=[2,-3,7,5,-4,2,3,-1,8,-2,11]
    rows=list(gray_energies(left,right,coefficients));words=[row[0] for row in rows]
    assert len(set(words))==16
    _,matrix=features(words,4)
    assert [row[1] for row in rows]==list(matrix.astype(np.int64) @ np.asarray(coefficients,dtype=np.int64))
    for word,energy,x,y in rows:
        assert x==sum(weight*((word>>i)&1) for i,weight in enumerate(left))
        assert y==sum(weight*((word>>(i+2))&1) for i,weight in enumerate(right))
