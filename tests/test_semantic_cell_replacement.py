from itertools import combinations
import numpy as np
from compiler.semantic_cell_replacement import gate_penalty,prepare_projection,candidate
from sat_qubo.modular_cache import _zero_auxiliary_vector,_zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def scalar(q,n,w):
    c,L,P=_zero_auxiliary_terms(q,n)
    return c+sum(a*(w>>i&1)for i,a in enumerate(L))+sum(a*(w>>i&1)*(w>>j&1)for(i,j),a in P.items())


def test_every_cell_input_negation_is_nonnegative_and_has_exact_graph_zeros():
    for kind,size in(('AND',2),('MAJ',3)):
        for flips in range(4):
            q=gate_penalty(size,list(range(size)),kind,flips)
            for w in range(1<<(size+1)):
                bits=[(w>>i&1)^(flips>>i&1)for i in range(size)]
                wanted=int(all(bits))if kind=='AND'else int(sum(bits)>=2)
                e=scalar(q,size+1,w)
                assert e>=0 and(e==0)==((w>>size&1)==wanted)


def test_two_redundant_majorities_eliminate_with_complete_arithmetic_labels():
    # MAJ(a,b,c)+MAJ(a,b,~c)=a+b. Both state ports have real
    # decoder weights, but disappear collectively without a fake readout.
    q1=gate_penalty(3,[0,1,2],'MAJ',0);q2=gate_penalty(3,[0,1,2],'MAJ',4)
    c1,L1,P1=_zero_auxiliary_terms(q1,4);c2,L2,P2=_zero_auxiliary_terms(q2,4)
    outL=[L1[0]+L2[0],L1[1]+L2[1],L1[2]+L2[2],L1[3],L2[3]]
    pairs={}
    for P,mapping in((P1,[0,1,2,3]),(P2,[0,1,2,4])):
        for(i,j),v in P.items():
            key=(mapping[i],mapping[j]);pairs[key]=pairs.get(key,0)+v
    parent=dict(modulus=16,target=1,variables=5,auxiliary_bits=0,left_offset=1,right_offset=1,
        left_weights=[0,2,8,2,2],right_weights=[6,8,8,4,4],
        coefficients=list(map(int,_zero_auxiliary_vector(c1+c2,outL,pairs))))
    parent['verification']=verify_shared_leaf(parent)
    projected=prepare_projection(parent,[3,4]);assert projected['status']=='exact_energy_and_affine_quotient_prepared'
    p=projected['prepared'];assert not np.any(p['residual_targets'])
    base=p['inverse']@p['T'][p['pivots']]%16
    point=candidate(parent,projected,dict(base_coefficients=base.tolist(),new_column_coefficients=[0,0]))
    assert point['variables']==3 and point['auxiliary_bits']==0
    assert verify_shared_leaf(point)['unit_pairs']==8


def test_three_majority_triangle_states_replace_by_one_cell_with_real_unit_coverage():
    # Over GF(2), MAJ(a,b,c)+MAJ(a,b,d)+MAJ(a,c,d)=MAJ(b,c,d).
    # A common16*Boolean shift of BOTH odd operands preserves xy=1 mod32.
    # The new majority depends only on low inputs, so all16 units survive.
    L=[30,28,8,16,16,16,16];R=[22,20,24,16,16,16,16];n=7
    total=[0]*len(_zero_auxiliary_vector(0,[0]*n,{}))
    for output,inputs in zip((4,5,6),((3,0,1),(3,0,2),(3,1,2))):
        small=gate_penalty(4,list(inputs),'MAJ',0)
        from sat_qubo.shared_inverse_leaf import restrict_coefficients
        aliases=[(i,0,1)for i in range(4)]+[(output,0,1)]
        q=restrict_coefficients(small,aliases,n);total=[a+b for a,b in zip(total,q)]
    parent=dict(modulus=32,target=1,variables=n,auxiliary_bits=0,left_offset=7,right_offset=23,
                left_weights=L,right_weights=R,coefficients=total)
    parent['verification']=verify_shared_leaf(parent)
    projected=prepare_projection(parent,[4,5,6]);p=projected['prepared']
    truth=(projected['bits'][:,0]+projected['bits'][:,1]+projected['bits'][:,2]>=2).astype(np.int64)
    from compiler.dyadic_affine_cell_fit import fit
    answer=fit(p,truth[:,None])[0]
    point=candidate(parent,projected,answer,dict(kind='MAJ',inputs=[0,1,2],flips=0),truth)
    assert point['variables']==5 and point['auxiliary_bits']==0
    assert verify_shared_leaf(point)['unit_pairs']==16


def test_two_cell_outputs_have_distinct_physical_wires_and_truthful_auxiliary_count():
    from compiler.semantic_cell_replacement import candidate_cells
    bits=np.asarray([[(w>>i)&1 for i in range(3)]for w in range(8)],dtype=np.int64)
    projection=dict(bits=bits,words=list(range(8)),energy_coefficients=[0]*7,eliminations=[],kept=[0,1,2])
    gates=[dict(kind='AND',inputs=[0,1],flips=0),dict(kind='MAJ',inputs=[0,1,2],flips=0)]
    truths=[bits[:,0]*bits[:,1],(bits.sum(axis=1)>=2).astype(np.int64)]
    point=candidate_cells(dict(modulus=16),projection,[[1,1],[2,10],[4,12],[8,8]],[[0,0],[0,0]],gates,truths)
    assert point['variables']==5 and point['auxiliary_bits']==2
    assert verify_shared_leaf(point)['unit_pairs']==8


def test_input_negation_variants_have_the_same_affine_readout_span():
    from compiler.dyadic_affine_cell_fit import prepare,fit
    bits=np.asarray([[(w>>i)&1 for i in range(3)]for w in range(8)],dtype=np.int64)
    A=np.column_stack((np.ones(8,dtype=int),bits))
    for kind,size in(('AND',2),('MAJ',3)):
        canonical=(bits[:,0]*bits[:,1])if kind=='AND'else(bits.sum(axis=1)>=2).astype(np.int64)
        for flips in range(1<<size):
            changed=bits[:,:size]^np.array([(flips>>i)&1 for i in range(size)])
            target=changed.prod(axis=1)if kind=='AND'else(changed.sum(axis=1)>=2).astype(np.int64)
            wanted=np.column_stack((target,np.zeros(8,dtype=int)))
            assert fit(prepare(A,wanted,8),canonical[:,None])
