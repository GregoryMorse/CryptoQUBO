from itertools import product
import numpy as np
from scripts.repair_rounded_prime_coefficients import critical_rows
from scripts.polish_streaming_fixed_leaf import features,thresholds,side_residues
from scripts.solve_integer_box_cp_sat import check_delta
import pytest


def test_interval_screen_never_discards_a_row_that_can_fail_in_the_box():
    n=2;left=side_residues((1,),2);right=side_residues((1,),2);base=(10,-1,-20,10);radius=1
    words,energy,lower,checked=critical_rows(base,n,left,right,2,radius)
    assert checked==4 and len(words)<4
    allwords=np.arange(4,dtype=np.uint64);_,F=features(allwords,n);required=thresholds(allwords,left,right,1,2,1)
    for delta in product(range(-radius,radius+1),repeat=4):
        q=np.asarray([a+b for a,b in zip(base,delta)],dtype=np.int64);energies=F@q
        assert all(energies[w]>=required[w] for w in range(4) if w not in set(map(int,words)))


def test_alternate_backend_point_is_rechecked_as_integers_not_a_trusted_flag():
    F=np.asarray([[1,0],[0,1]],dtype=np.int8);Z=np.asarray([[1,-0]],dtype=np.int8);base=np.asarray([2,3]);lower=np.asarray([0,0])
    assert check_delta(F,Z,lower,base,[0,1],1)==(2,4)
    with pytest.raises(ValueError):check_delta(F,Z,lower,base,[1,0],1)
    with pytest.raises(ValueError):check_delta(F,Z,lower,base,[0,-1],1)
    with pytest.raises(ValueError):check_delta(F,Z,lower,base,[0,2],1)
    with pytest.raises(ValueError):check_delta(F,Z,lower,base,[0,1.5],1)
