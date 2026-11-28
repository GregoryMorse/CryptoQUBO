import numpy as np
import pytest
from compiler.translated_inverse_cells import cyclic_key,cyclic_multiplier,many_target_span,targets
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def test_cyclic_keys_identify_unit_multiples_including_nonunit_pivot_ideals():
    rng=np.random.default_rng(2552)
    for m in(4,8,16,64):
        for _ in range(12):
            V=rng.integers(0,m,size=9)
            for u in range(1,m,2):assert cyclic_key(V,m)==cyclic_key(V*u%m,m)
    assert cyclic_key(np.zeros(6,dtype=np.int64),64)==('zero',)
    assert cyclic_key(np.array([2,4]),8)!=cyclic_key(np.array([2,0]),8)


def test_many_target_module_membership_matches_every_independent_Howell_solve():
    rng=np.random.default_rng(2553)
    for m in(4,8,16):
        A=rng.integers(0,m,size=(7,6));B=rng.integers(0,m,size=(7,6));T=rng.integers(0,m,size=(6,9))
        A[0]=0;B[0]=0;T[:,0]=0;T[:,1]=(A[2]*2+B[2]*3)%m
        got=many_target_span(A,B,T,m)
        expected=np.asarray([[solve_power_of_two_modular_linear_system(np.column_stack((a,b)).tolist(),T[:,j].tolist(),m)is not None
            for j in range(T.shape[1])]for a,b in zip(A,B)])
        assert np.array_equal(got,expected)


def test_fractional_translation_is_a_complete_unit_permutation_not_an_arbitrary_label_choice():
    for m in(16,32,64,128):
        units=list(range(1,m,2))
        for shift in range(0,m,2):
            pairs=[(pow((pow(x,-1,m)+shift)%m,-1,m),(pow(x,-1,m)+shift)%m)for x in units]
            assert sorted(x for x,y in pairs)==units and all(x*y%m==1 for x,y in pairs)


def test_real_unit_relabeling_removes_a_state_that_original_label_preservation_cannot_remove():
    from compiler.unit_power_charts import project
    from compiler.dyadic_affine_cell_fit import prepare
    from compiler.semantic_cell_replacement import gate_penalty,candidate
    from compiler.exact_local_min_projection import eliminate
    from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
    from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf
    base=compile_shared_inverse_leaf(128);c,L,P=_zero_auxiliary_terms(base['coefficients'],7)
    inherited=_zero_auxiliary_vector(c,[*L,0],P);gate=gate_penalty(7,[0,1],'AND',0)
    parent=dict(modulus=128,target=1,variables=8,auxiliary_bits=0,
        left_offset=23,left_weights=[126,36,56,16,32,64,64,64],
        right_offset=39,right_weights=[*base['right_weights'],0],
        coefficients=[int(a+b)for a,b in zip(inherited,gate)])
    parent['verification']=verify_shared_leaf(parent)
    projection=project(parent,[7]);bits=projection['bits'];A=projection['A']
    original=[]
    for word in projection['source_words']:
        original.append([(parent[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(parent[s+'_weights'])))%128 for s in('left','right')])
    projection['prepared']=prepare(A,np.asarray(original,dtype=np.int64),128)
    assert np.any(projection['prepared']['residual_targets'][:,0])  # No original-label affine recovery.
    energy=eliminate(parent['coefficients'],8,7)
    assert energy['coefficients']==list(base['coefficients'])
    projection.update(energy_coefficients=energy['coefficients'],eliminations=[energy])
    pool=targets(projection,128);chosen=next(t for t in pool['affine_targets']if t['shift']==124)
    prepared=projection['prepared'];Y=(prepared['T'][:,1]+124)%128
    C=prepared['inverse']@np.column_stack((chosen['X'][prepared['pivots']],Y[prepared['pivots']]))%128
    point=candidate(parent,projection,dict(base_coefficients=C.tolist(),new_column_coefficients=[0,0]))
    assert point['variables']==7 and verify_shared_leaf(point)['unit_pairs']==64
    assert cyclic_multiplier(np.array([2,4]),np.array([6,4]),8)==3
