import numpy as np
from compiler.affine_relation_ports import root_bank,candidate
from compiler.six_cell_pair_graphs import truth_table
from compiler.semantic_cell_replacement import prepare_projection
from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from tests.test_six_cell_pair_graphs import nested_and
from tests.test_relation_cell_replacement import nested,extend


def test_root_bank_discovers_free_majority_remainders_without_new_variables():
    words=[]
    for w in range(16):
        a,b,c,d=[w>>j&1 for j in range(4)];words.append([a,b,c,d,int(a+b+c>=2)])
    B=np.asarray(words,dtype=np.int64);roots,native=root_bank(B)
    assert native==5 and len(roots)>native
    wanted=B[:,0]+B[:,1]-B[:,4]
    assert any(np.array_equal(r['values'],wanted)or np.array_equal(1-r['values'],wanted)for r in roots)
    for r in roots:assert np.array_equal(r['values'],r['offset']+B@np.asarray(r['weights']))


def test_integer_safe_virtual_ports_preserve_complete_unit_coverage_and_charge_outputs():
    from compiler.semantic_cell_replacement import gate_penalty
    from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
    # The control uses an actual affine NOT as a virtual input;the compiled
    # domain penalties also guard arbitrary integer values off the care.
    entry=nested_and();from sat_qubo.shared_inverse_leaf import restrict_coefficients
    q=restrict_coefficients(entry['coefficients'],[(0,1,-1),(1,0,1),(2,0,1),(3,0,1),(5,0,1),(6,0,1)],8)
    c,L,P=_zero_auxiliary_terms(q,8);L[5]+=1;L[7]+=1;P[5,7]=P.get((5,7),0)-2
    parent=dict(modulus=64,target=1,variables=8,auxiliary_bits=0,left_offset=37,right_offset=45,
        left_weights=[2,60,8,16,32,32,32,32],right_weights=[42,52,56,48,32,32,32,32],
        coefficients=list(map(int,_zero_auxiliary_vector(c,L,P))))
    parent['verification']=verify_shared_leaf(parent);projection=prepare_projection(parent,[5,6,7],joint=True);P=projection['prepared']
    forms=[(1,[-1,0,0,0,0]),(0,[0,1,0,0,0]),(0,[0,0,1,0,0]),(0,[0,0,0,1,0])]
    values=np.column_stack([c+projection['bits']@np.asarray(r)for c,r in forms])
    F=truth_table(entry['code'])[(values*(1<<np.arange(4))).sum(axis=1)]
    R=(F-P['K']@F[P['pivots']])%64
    sols=[solve_power_of_two_modular_linear_system(R.tolist(),P['residual_targets'][:,j].tolist(),64)for j in range(2)]
    extra=np.column_stack([s.particular for s in sols]);C=P['inverse']@(P['T'][P['pivots']]-F[P['pivots']]@extra)%64
    cell=dict(id='integer_safe_affine_positive_control',graph_code=entry['code'],coefficients=entry['coefficients'])
    child=candidate(parent,projection,C,extra,forms,cell);child['verification']=verify_shared_leaf(child)
    assert child['variables']==7 and child['verification']['unit_pairs']==32
    assert child['relation_cell']['integer_substitution_verification']['integer_lattice_positivity_bound_verified']
    child=absorb_unused_by_free_high_orbit(child);assert child['auxiliary_bits']==0
