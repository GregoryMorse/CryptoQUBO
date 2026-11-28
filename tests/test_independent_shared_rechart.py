import itertools
import time
import numpy as np
import pytest
from scripts.search_independent_shared_rechart import binary_system, binary_particular, modular_kernel_vectors, closure_geometry, decode, search
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf, verify_shared_leaf


@pytest.mark.parametrize('modulus', [2,4,8])
def test_dyadic_kernel_lifting_matches_exhaustive_small_ring(modulus):
    matrix = np.asarray([[1,2,3],[2,0,2]], dtype=np.int64)
    found = {tuple(map(int,v)) for v in modular_kernel_vectors(matrix,modulus,time.monotonic()+5)}
    expected = {v for v in itertools.product(range(modulus),repeat=3) if np.all(matrix @ np.asarray(v) % modulus == 0)}
    assert found == expected


def test_binary_rhs_inconsistency_is_not_silently_dropped():
    system = binary_system(np.asarray([[1,1],[1,1]],dtype=np.int64))
    assert binary_particular(system,[0,1]) is None
    answer = binary_particular(system,[1,1])
    assert answer is not None and answer.bit_count()%2 == 1


@pytest.mark.parametrize('modulus,base', [(256,16),(512,16),(512,32),(1024,32),(2048,64)])
def test_zero_bilateral_phase_retains_exact_complete_semantics(modulus,base):
    source = compile_shared_inverse_leaf(modulus); geometry = closure_geometry(source,base)
    candidate = decode(source,geometry,np.zeros(geometry['A'].shape[1],dtype=np.int64))
    assert verify_shared_leaf(candidate)['unit_pairs'] == modulus//2
    assert candidate['auxiliary_bits'] == 0 and candidate['coefficients'] == source['coefficients']


@pytest.mark.parametrize('modulus,base', [(256,16),(512,32)])
def test_full_bilateral_kernel_scan_verifies_second_order_term_when_needed(modulus,base,tmp_path):
    result = search(compile_shared_inverse_leaf(modulus),tmp_path/f'{modulus}.json',C=base,seconds=5)
    assert result['exact_enumeration_complete'] and result['bijective_charts'] > 0
    assert result['second_order_inverse_term_included'] == (modulus == 512)
    assert not result['numerical_solver_invoked']


def test_third_order_needed_case_is_rejected():
    with pytest.raises(ValueError):
        closure_geometry(compile_shared_inverse_leaf(256),32)
