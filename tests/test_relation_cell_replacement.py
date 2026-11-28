import numpy as np
from compiler.relation_cell_replacement import candidate
from compiler.zero_field_relation_cells import graph_truths,verify_cell
from compiler.semantic_cell_replacement import gate_penalty,prepare_projection
from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf
from sat_qubo.modular_qubo import solve_power_of_two_modular_linear_system


def extend(q,n):
    old=int(((8*(len(q)-1)+1)**.5-1)//2);c,L,P=_zero_auxiliary_terms(q,old)
    return list(map(int,_zero_auxiliary_vector(c,[*L,*([0]*(n-old))],P)))


def nested():
    first=extend(gate_penalty(4,[0,1,2],'MAJ',0),6)
    second=gate_penalty(5,[4,2,3],'MAJ',0);q=[int(a+b)for a,b in zip(first,second)]
    code=0
    for i in range(8):
        bits=[0,*[i>>j&1 for j in range(3)]];u=int(sum(bits[:3])>=2);v=int(u+bits[2]+bits[3]>=2)
        code|=(u+2*v)<<(2*i)
    return dict(id='nested_majority_positive_control',graph_code=code,coefficients=q)


def test_nested_multioutput_cell_is_a_globally_valid_zero_field_graph():
    entry=nested();proof=verify_cell(entry['graph_code'],entry['coefficients'])
    assert proof['graph_zero_words']==16 and proof['zero_Ising_fields']


def test_joint_nested_cell_replacement_preserves_all_units_with_no_hidden_output_count():
    q=extend(gate_penalty(5,[0,1,2],'MAJ',0),8)
    second=extend(gate_penalty(6,[5,2,3],'MAJ',0),8);q=[a+b for a,b in zip(q,second)]
    c,L,P=_zero_auxiliary_terms(q,8);L[5]+=1;L[7]+=1;P[5,7]=P.get((5,7),0)-2
    parent=dict(modulus=64,target=1,variables=8,auxiliary_bits=0,left_offset=37,right_offset=45,
        left_weights=[2,60,8,16,32,32,32,32],right_weights=[42,52,56,48,32,32,32,32],
        coefficients=list(map(int,_zero_auxiliary_vector(c,L,P))))
    parent['verification']=verify_shared_leaf(parent)
    projection=prepare_projection(parent,[5,6,7],joint=True);P=projection['prepared'];F=graph_truths(nested()['graph_code'])[
        (projection['bits'][:,:4]*(1<<np.arange(4))).sum(axis=1)]
    residual=(F-P['K']@F[P['pivots']])%64
    solution=[solve_power_of_two_modular_linear_system(residual.tolist(),P['residual_targets'][:,j].tolist(),64)for j in range(2)]
    extra=np.column_stack([r.particular for r in solution]);C=P['inverse']@(P['T'][P['pivots']]-F[P['pivots']]@extra)%64
    point=candidate(parent,projection,C,extra,[0,1,2,3],nested());point['verification']=verify_shared_leaf(point)
    assert point['variables']==7 and point['verification']['unit_pairs']==32
    activated=absorb_unused_by_free_high_orbit(point)
    assert activated['auxiliary_bits']==0 and verify_shared_leaf(activated)['unit_pairs']==32

    # Lift the same cell by a fifth input that is independent of the penalty.
    # This exercises the seven-native composition path, including rechecking
    # every zero against the two original modular readouts.
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    entry=nested();table=graph_truths(entry['graph_code'])
    code=sum((int(u)+2*int(v))<<(2*x) for x,(u,v) in enumerate(table));code|=code<<32
    q7=restrict_coefficients(entry['coefficients'],[(j,0,1) for j in (0,1,2,3,5,6)],7)
    mask=sum(1<<(x+32*((code>>(2*x))&3)) for x in range(32))
    leaf7=candidate(parent,projection,C,extra,[0,1,2,3,4],dict(id='lifted_five_input_control',graph_code=code,
        coefficients=q7,zero_truth_mask=mask,native_graph_kind='seven-native-partial-pair-LP'))
    assert leaf7['coefficients']==point['coefficients']
    assert verify_shared_leaf(leaf7)['unit_pairs']==32


def test_grounded_interface_encodes_an_arbitrary_field_nested_AND_graph():
    from compiler.zero_field_relation_cells import facets,graph_mask,polynomial_for
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    code=49216  # u=a*b,v=u*c on all eight three-input assignments.
    fs=facets();mask=graph_mask(code);containing=[i for i,e in enumerate(fs)if e['zero_cut_mask']&mask==mask]
    q,used,divisor=polynomial_for(mask,containing,fs)
    local=restrict_coefficients(q,[(None,0,0),*( (i,0,1)for i in range(5))],5)
    for word in range(32):
        c,L,P=_zero_auxiliary_terms(local,5)
        energy=c+sum(v*(word>>i&1)for i,v in enumerate(L))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in P.items())
        a,b,c=word&1,word>>1&1,word>>2&1;expected=(a*b)+2*(a*b*c)
        assert energy>=0 and(energy==0)==(word>>3==expected)
