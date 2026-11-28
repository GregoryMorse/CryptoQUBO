from itertools import product
import numpy as np
import pytest
from scripts.compile_sector_trace_mobius_leaf import class_problem, compile_leaf, homogenize, verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from scripts.search_free_orbit_fiber_rechart import copied_quality


def test_common_xor_homogenization_preserves_every_quadratic_energy():
    q = (2,-3,1,4,-2,3,7)
    words = np.arange(16, dtype=np.uint64); bits, F = features(words,4)
    transformed = homogenize(q,3)
    original = bits[:,:3] ^ bits[:,3:]
    original_words = original @ np.asarray((1,2,4),dtype=np.int64)
    _, oldF = features(original_words,3)
    assert np.array_equal(F.astype(np.int64) @ np.asarray(transformed),oldF.astype(np.int64) @ np.asarray(q))


@pytest.mark.parametrize('exponent',[7,8,9,10,11])
def test_trace_product_dag_has_no_zero_weight_states_and_covers_all_units(exponent):
    problem = class_problem(exponent)
    for gauge in (0,(1 << len(problem['masks']))-1):
        for orientations in product((0,1),repeat=2):
            leaf = compile_leaf(problem,gauge,orientations)
            assert leaf['auxiliary_bits'] == 0
            assert verify_sector_witnesses(problem,leaf)['unit_pairs'] == (1 << exponent)//2


def test_independent_full_cube_of_initial_sector_leaf():
    leaf = compile_leaf(class_problem(8),5,(1,0))
    audit = verify_shared_leaf(leaf)
    assert audit['unit_pairs'] == 128


@pytest.mark.parametrize('exponent',[7,8,9,10,11])
def test_folded_high_trace_chart_has_complete_integer_unit_transport(exponent):
    problem = class_problem(exponent,folded_high=True)
    for gauge in (0,(1 << len(problem['masks']))-1):
        leaf = compile_leaf(problem,gauge)
        assert leaf['auxiliary_bits'] == 0
        assert verify_sector_witnesses(problem,leaf)['unit_pairs'] == (1 << exponent)//2


@pytest.mark.parametrize('exponent,count',[(7,15),(8,18),(9,22),(10,26)])
def test_folded_compiler_counts_actual_COPY_ports(exponent,count):
    leaf = compile_leaf(class_problem(exponent,folded_high=True))
    assert copied_quality(leaf)[0] == count


def test_folded_512_passes_the_independent_full_cube_oracle():
    leaf = compile_leaf(class_problem(9,folded_high=True),37)
    assert verify_shared_leaf(leaf)['unit_pairs'] == 256
