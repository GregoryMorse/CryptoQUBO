import numpy as np
import pytest
from compiler.six_cell_pair_graphs import (truth_table,graph_mask,code_from_mask,literal_map,operations,
    input_orbit,verify_graph)
from compiler.zero_field_relation_cells import material
from compiler.semantic_cell_replacement import gate_penalty
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def nested_and():
    code=sum(((x&1)*(x>>1&1)+2*(x&1)*(x>>1&1)*(x>>2&1))<<(2*x)for x in range(16))
    c,L,P=_zero_auxiliary_terms(gate_penalty(4,[0,1],'AND',0),5)
    q=list(map(int,_zero_auxiliary_vector(c,[*L,0],P)))
    q=[a+b for a,b in zip(q,gate_penalty(5,[4,2],'AND',0))]
    return dict(code=code,coefficients=q)


def test_arbitrary_field_graphs_are_not_misread_as_complement_symmetric_codes():
    seed=nested_and();F=truth_table(seed['code'])
    assert np.array_equal(F[:,0],np.asarray([(x&1)*(x>>1&1)for x in range(16)]))
    assert code_from_mask(graph_mask(seed['code']))==seed['code']
    assert verify_graph(seed['code'],seed['coefficients'])['graph_zero_words']==16
    row=material(seed['code'],seed['coefficients'],truth_table=F)
    assert row['M']==row['B']*row['X']and row['B']==row['M']*row['Y']


def test_input_literal_orbit_replays_every_polynomial_and_native_word():
    seed=nested_and();seen=set()
    for code,q in input_orbit(seed):
        assert code not in seen;seen.add(code);verify_graph(code,q)
    assert len(seen)==96


def test_literal_mask_operations_are_involutions_and_nonfunctional_masks_rejected():
    mask=graph_mask(nested_and()['code'])
    for op in operations():assert literal_map(literal_map(mask,op),op)==mask
    with pytest.raises(ValueError):code_from_mask(mask|1|(1<<16))
    with pytest.raises(ValueError):truth_table(1<<32)


def test_unrestricted_nested_output_replacement_is_a_real_complete_modular_control():
    from compiler.relation_cell_replacement import candidate
    from compiler.semantic_cell_replacement import prepare_projection
    from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
    from sat_qubo.shared_inverse_leaf import verify_shared_leaf
    from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
    seed=nested_and();c,L,P=_zero_auxiliary_terms(seed['coefficients'],6)
    # Move the two outputs past an independent free-high coordinate.
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    q=restrict_coefficients(seed['coefficients'],[(i,0,1)for i in(0,1,2,3,5,6)],8)
    c,L,P=_zero_auxiliary_terms(q,8);L[5]+=1;L[7]+=1;P[5,7]=P.get((5,7),0)-2
    parent=dict(modulus=64,target=1,variables=8,auxiliary_bits=0,left_offset=37,right_offset=45,
        left_weights=[2,60,8,16,32,32,32,32],right_weights=[42,52,56,48,32,32,32,32],
        coefficients=list(map(int,_zero_auxiliary_vector(c,L,P))))
    parent['verification']=verify_shared_leaf(parent)
    projection=prepare_projection(parent,[5,6,7],joint=True);P=projection['prepared']
    F=truth_table(seed['code'])[(projection['bits'][:,:4]*(1<<np.arange(4))).sum(axis=1)]
    residual=(F-P['K']@F[P['pivots']])%64
    solutions=[solve_power_of_two_modular_linear_system(residual.tolist(),P['residual_targets'][:,j].tolist(),64)for j in range(2)]
    extra=np.column_stack([s.particular for s in solutions]);C=P['inverse']@(P['T'][P['pivots']]-F[P['pivots']]@extra)%64
    entry=dict(id='nested_AND_control_NOT_catalog_gain',native_graph_kind='six-native-unrestricted-pair-facet',
        graph_code=seed['code'],coefficients=seed['coefficients'])
    point=candidate(parent,projection,C,extra,[0,1,2,3],entry)
    point['verification']=verify_shared_leaf(point)
    assert point['variables']==7 and point['verification']['unit_pairs']==32
    point=absorb_unused_by_free_high_orbit(point)
    assert point['auxiliary_bits']==0 and verify_shared_leaf(point)['unit_pairs']==32
