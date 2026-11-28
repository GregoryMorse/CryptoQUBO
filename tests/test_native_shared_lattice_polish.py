from itertools import product
import numpy as np
import pytest
from scripts.polish_native_shared_zero_lattice import coordinate_bounds,run
from scripts.probe_small_NAE_merge_charts import lex_stage_resolved
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics


def test_exact_lattice_coordinate_bounds_cover_every_small_bounded_native_vector():
    B=np.array([[1,1,0],[0,1,1]],dtype=np.int64)
    pivots,inverse,bounds=coordinate_bounds(B,3)
    for a in product(range(-4,5),repeat=2):
        q=np.asarray(a)@B
        if max(map(abs,q))<=3:assert all(abs(x)<=bound for x,bound in zip(a,bounds))


def test_secondary_objectives_wait_for_the_higher_priority_optimum():
    assert lex_stage_resolved(2,4.,4)
    assert not lex_stage_resolved(9,1.,197)
    assert not lex_stage_resolved(2,float('nan'),4)
    assert not lex_stage_resolved(2,3.,4)


def test_saturated_native_lattice_control_preserves_a_verified_nonzero_leaf(tmp_path):
    p=compile_shared_inverse_leaf(13);r=run(p,tmp_path/'control.json',seconds=1,use_lll=False)
    assert r['full_integer_kernel_proof']['full_integer_kernel']
    assert metrics(r['candidate'])['maxQ']<=2
    assert r['candidate']['verification']['unit_pairs']==12
