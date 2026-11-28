import numpy as np
import pytest
from scripts.search_feasible_catalog_fiber_polish import geometry,cone
from scripts.search_dyadic_sat_lp_any import recover_support_kernel_conflict,verify_farkas_conflict


def test_known_feasible_seed_before_complete_fibre_coefficient_envelope():
    case=geometry();semantic=case['matrix'];seed=case['seed'];selected=list(case['selected'])
    assert semantic.shape==(32768,121)
    assert np.all(semantic@seed>=case['bounds']) and not np.any(semantic[selected]@seed)
    assert len(case['groups'])==64 and all(len(group)==16 for group in case['groups'])
    assert set(w for group in case['groups'] for w in group)==set(map(int,np.flatnonzero(case['bounds']==0)))
    assert max(map(abs,map(int,case['T']@seed+case['shift'])))==3
    matrix,bounds=cone(case)
    assert np.array_equal(matrix[:len(semantic)],semantic)
    assert np.array_equal(bounds[:len(semantic)],case['bounds'])
    # Radius2 rejects this old witness, not every possible arithmetic section.
    assert np.any(matrix@seed<bounds)


def test_exact_basic_ray_with_121_features_and_finite_128_guard():
    matrix=np.zeros((2,121),dtype=np.int64);matrix[:,0]=1
    bounds=np.asarray([1,0],dtype=np.int64);selected=np.asarray([1],dtype=np.int64)
    positions=np.asarray([0,2],dtype=np.int64)
    ray=recover_support_kernel_conflict(matrix,bounds,matrix,selected,positions,
        maximum_support=128,maximum_features=128)
    assert ray is not None
    assert verify_farkas_conflict(matrix,bounds,matrix,ray)==1
    with pytest.raises(ValueError,match='bounded'):
        recover_support_kernel_conflict(matrix,bounds,matrix,selected,positions,
            maximum_support=128,maximum_features=129)
