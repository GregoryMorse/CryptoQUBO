from itertools import combinations
import numpy as np
import pytest
from compiler.prime_inverse_cube_geometry import (
    prime_inverse_variable_lower_bound,support_cuts,replay_support_cut,audit_prime_leaf_collisions)
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


@pytest.mark.parametrize('p',[5,7,11,13,17,19])
def test_harmless_hyperbola_quartets_are_exactly_two_opposite_pairs(p):
    for xs in combinations(range(1,p),4):
        ys=[pow(x,-1,p)for x in xs]
        A=sum(xs)*pow(2,-1,p)%p;B=sum(ys)*pow(2,-1,p)%p
        harmless=all((A-x)*(B-y)%p==1 for x,y in zip(xs,ys))
        antipodal=set(xs)=={(-x)%p for x in xs}
        assert harmless==antipodal==((sum(xs)%p==0)and(sum(ys)%p==0))


@pytest.mark.parametrize('p,lower',[ (3,1),(5,2),(7,3),(11,5),(13,5),(19,7)])
def test_global_pair_bound_is_attained_by_independently_verified_catalog_points(p,lower):
    leaf=compile_shared_inverse_leaf(p);audit=audit_prime_leaf_collisions(leaf)
    assert prime_inverse_variable_lower_bound(p)==lower
    assert audit['exact_variable_count_optimum_certified']


def test_semantic_support_cuts_preserve_a_known_good_non_Sidon_code():
    from scripts.propose_minimum_support_dictionary import source_dictionary
    parent=compile_shared_inverse_leaf(13)
    bits,C,truth,T,scales,metadata=source_dictionary(parent)
    labels=(np.array([parent['left_offset'],parent['right_offset']])+bits@
        np.column_stack((parent['left_weights'],parent['right_weights'])))%13
    cuts,report=support_cuts(truth,labels,13,maximum=32)
    assert cuts and report['harmless_antipodal_quartets']>0
    for cut in cuts:assert replay_support_cut(truth,labels,13,cut)['decoded_invalid_completions']>0
    assert audit_prime_leaf_collisions(parent)['antipodal_XOR_buckets']==1


def test_empty_resolution_mask_is_an_exact_obstruction_not_a_feasible_dictionary():
    xs=[1,2,3,4];labels=np.array([(x,pow(x,-1,13))for x in xs])
    truth=np.array([[1,0,0],[0,1,0],[0,0,1],[1,1,1]])
    cuts,report=support_cuts(truth,labels,13)
    assert len(cuts)==1 and cuts[0]['resolving_dictionary_indices']==[]
    assert replay_support_cut(truth,labels,13,cuts[0])['exact_support_family_cut']


def test_dynamic_collision_cuts_preserve_the_known_source_code():
    from compiler.prime_inverse_cube_geometry import coordinate_conflicts,replay_coordinate_cut
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    parent=compile_shared_inverse_leaf(13);words=verify_shared_leaf(parent)['all_zero_words']
    bits=((np.array(words)[:,None]>>np.arange(5))&1)
    labels=(np.array([parent['left_offset'],parent['right_offset']])+bits@
        np.column_stack((parent['left_weights'],parent['right_weights'])))%13
    assert not coordinate_conflicts(bits,labels,list(range(5)),13)
    for size in range(5):
        for S in combinations(range(5),size):
            cuts=coordinate_conflicts(bits,labels,S,13)
            assert cuts
            for cut in cuts:
                replay_coordinate_cut(bits,labels,13,cut)
                assert not set(S)&set(cut['resolving_dictionary_indices'])
