"""Full and malformed decoder cubes, and a constructive energy control."""
from itertools import product

from compiler.joint_subset_sum_cube import encoded_points,exact_fiber_energy,pair_bases,project_block,recover_cube,two_hole_completions
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf


def test_complete_affine_cube_is_recovered_under_translation():
    for m,o,W in [(11,(3,10),((1,0),(2,0),(4,0),(0,1))),
                  (49,(48,47),((3,3),(1,5),(0,4))),
                  (9,(8,7),((1,0),(2,0),(0,1)))]:
        C=encoded_points(o,W,m)
        result=recover_cube(list(reversed(C)),len(W),m)
        assert result is not None and set(encoded_points(*result,m))==set(C)


def test_odd_cycles_and_isolated_points_are_not_matched():
    assert pair_bases(((0,0),(3,0),(6,0),(2,1)),(3,0),9) is None
    assert recover_cube(((0,0),(1,0),(0,1),(2,2)),2,11) is None


def test_full_energy_and_both_decoder_outputs_survive_duplicate_local_fibers():
    leaf=dict(modulus=17,target=1,variables=4,auxiliary_bits=0,
              left_offset=7,right_offset=10,left_weights=[1,1,2,5],right_weights=[2,2,4,9],
              coefficients=_zero_auxiliary_vector(0,[0,0,0,0],{(0,1):1,(2,3):1}))
    axes=(0,1,2);new=((1,2),(2,4));origin=(0,0)
    old=[w for w in range(16) if ((w&1)+(w>>1&1)+2*(w>>2&1))<=3]
    candidate,words=project_block(leaf,old,axes,origin,new)
    assert len(words)==8
    for w in old:
        _,(z,)=project_block(leaf,[w],axes,origin,new)
        for side in ('left','right'):
            def residue(r,t):return (r[side+'_offset']+sum(x*(t>>i&1) for i,x in enumerate(r[side+'_weights'])))%17
            assert residue(leaf,w)==residue(candidate,z)
    proof=exact_fiber_energy(leaf,axes,origin,new)
    assert proof['status']=='exact_quadratic_fiber_minimum'
    assert proof['coefficients']==_zero_auxiliary_vector(0,[0,0,0],{(0,2):1})


def test_all_small_injective_three_generator_examples_on_two_residue_ports():
    bank=((1,0),(2,0),(0,1),(0,2),(1,1),(2,2),(1,2))
    for W in product(bank,repeat=3):
        C=set(encoded_points((1,3),W,7))
        if len(C)==8:
            result=recover_cube(C,3,7)
            assert result is not None and set(encoded_points(*result,7))==C


def test_two_hole_completion_recovers_original_and_shifted_centers():
    cases=[(17,(3,6),((1,0),(2,0),(4,0))),(19,(17,13),((1,0),(0,1),(2,3),(4,0)))]
    for m,o,W in cases:
        C=encoded_points(o,W,m);last=len(C)-1
        for i in range(len(C)//2):
            S=set(C)-{C[i],C[last^i]}
            results={frozenset(encoded_points(*p,m)) for p in two_hole_completions(S,len(W),m)}
            assert frozenset(C) in results and all(S<=x for x in results)
    # Support with a different center: the six middle points fit multiple
    # eight-point cyclic intervals, including a one-sided completion.
    S={(i,0) for i in range(1,7)}
    C={frozenset(encoded_points(*p,17)) for p in two_hole_completions(S,3,17)}
    assert frozenset((i,0) for i in range(1,9)) in C


def test_exact_compression_recovers_a_true_unit_leaf_after_splitting_a_visible_bit():
    from sat_qubo.modular_cache import _zero_auxiliary_terms
    source=compile_shared_inverse_leaf(7)
    c,L,P=_zero_auxiliary_terms(source['coefficients'],3)
    # Replace x0 by x0+x3, and penalize both copies being one. Both decoder
    # columns remain visible, so this is not just deletion of a hidden bit.
    poly={**P,(0,3):1+4*sum(map(abs,source['coefficients']))}
    for j in (1,2):poly[j,3]=P[0,j]
    expanded=dict(source,variables=4,coefficients=_zero_auxiliary_vector(c,[*L,L[0]],poly))
    for side in ('left','right'):
        w=source[side+'_weights'];expanded[side+'_weights']=[*w,w[0]]
    zero=verify_shared_leaf(expanded)['all_zero_words']
    block=(0,3);W=((source['left_weights'][0],source['right_weights'][0]),)
    child,words=project_block(expanded,zero,block,(0,0),W)
    e=exact_fiber_energy(expanded,block,(0,0),W)
    assert e['status']=='exact_quadratic_fiber_minimum'
    child['coefficients']=e['coefficients']
    a=verify_shared_leaf(child)
    assert child['variables']==3 and a['unit_pairs']==6 and set(words)==set(a['all_zero_words'])
