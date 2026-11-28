"""Compose a verified two-output relation cell with an exact joint minimum."""
import math
import numpy as np
from compiler.zero_field_relation_cells import graph_truths,verify_cell
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def candidate(parent,projection,base_coefficients,extra_coefficients,inputs,entry):
    m=parent['modulus'];base=projection['bits'].shape[1];n=base+2
    physical=[i for i in inputs if i is not None]
    signed=entry.get('native_graph_kind')=='seven-native-care-signed-LP'
    five=signed or entry.get('native_graph_kind')=='seven-native-partial-pair-LP'
    if(len(inputs)!=(5 if five else 4) or len(set(physical))!=len(physical)or len(physical)not in((5,) if five else (3,4))
            or len(physical)==3 and inputs[0]is not None
            or any(type(i)is not int or not 0<=i<base for i in physical)):
        raise ValueError('four distinct retained inputs,or a grounded first port and three retained inputs,required')
    partial=five or entry.get('native_graph_kind')=='six-native-partial-pair-facet'
    unrestricted=partial or entry.get('native_graph_kind')=='six-native-unrestricted-pair-facet'
    if unrestricted:
        from compiler.six_cell_pair_graphs import truth_table,verify_graph
        if len(physical)!=len(inputs):raise ValueError('unrestricted cells need literal physical inputs')
        table=(np.array([[(entry['graph_code']>>(2*x+bit))&1 for bit in range(2)] for x in range(32)],dtype=np.int64)
               if five else truth_table(entry['graph_code']))
        if not partial:verify_graph(entry['graph_code'],entry['coefficients'])
    else:
        verify_cell(entry['graph_code'],entry['coefficients']);table=graph_truths(entry['graph_code'])
    C=np.asarray(base_coefficients,dtype=np.int64)%m;extra=np.asarray(extra_coefficients,dtype=np.int64)%m
    if C.shape!=(base+1,2)or extra.shape!=(2,2):raise ValueError('two exact operand readouts required')
    words=np.zeros(len(projection['bits']),dtype=np.int64)
    for j,i in enumerate(inputs):
        if i is not None:words+=projection['bits'][:,i]*(1<<j)
    F=table[words]
    if np.any((projection['prepared']['A']@C+F@extra-projection['prepared']['T'])%m):
        raise ValueError('relation replacement fails original complete arithmetic labels')
    if partial:
        # Recompute the whole zero set, not only the master's selected chart.
        q0,L0,P0=_zero_auxiliary_terms(entry['coefficients'],len(inputs)+2);zero_mask=0;size=1<<len(inputs)
        care=set(map(int,words));minimum=0
        for w in range(4*size):
            E=q0+sum(v*(w>>i&1) for i,v in enumerate(L0))+sum(
                v*(w>>i&1)*(w>>j&1) for (i,j),v in P0.items())
            if E<0 and (not signed or w%size in care):raise ValueError('partial cell is negative on a required input')
            minimum=min(minimum,E)
            if E==0:zero_mask|=1<<w
        if (any(not (zero_mask>>(int(w)+size*(int(F[j,0])+2*int(F[j,1])))&1) for j,w in enumerate(words))
                or zero_mask!=entry['zero_truth_mask']):
            raise ValueError('partial cell does not support its required witness chart')
        labels=projection['prepared']['A']@C-projection['prepared']['T']
        for code in range(4):
            allowed=np.asarray([bool(zero_mask>>(int(w)+size*code)&1) for w in words])
            if np.any((labels[allowed]+(code&1)*extra[0]+(code>>1)*extra[1])%m):
                raise ValueError('partial cell has a spurious arithmetic zero')
    c,L,P=_zero_auxiliary_terms(projection['energy_coefficients'],base)
    inherited=_zero_auxiliary_vector(c,[*L,0,0],P)
    aliases=[(i,0,int(i is not None))for i in inputs]+[(base,0,1),(base+1,0,1)]
    local=restrict_coefficients(entry['coefficients'],aliases,n)
    # Every absent input word has strictly positive inherited integer energy.
    # Pay only a coefficient multiplier, not an extra variable, to absorb
    # all negative local values on those words.
    inherited_multiplier=1-minimum if signed else 1
    q=[int(inherited_multiplier*a+b)for a,b in zip(inherited,local)];d=math.gcd(*q)or 1;q=[v//d for v in q]
    left=[*map(int,C[1:,0]),*map(int,extra[:,0])];right=[*map(int,C[1:,1]),*map(int,extra[:,1])]
    care=[int(w)|sum(int(F[j,k])<<(base+k)for k in range(2))for j,w in enumerate(projection['words'])]
    return dict(modulus=m,target=1,variables=n,auxiliary_bits=sum(not a and not b for a,b in zip(left,right)),
        left_offset=int(C[0,0]),right_offset=int(C[0,1]),left_weights=left,right_weights=right,coefficients=q,
        mapped_source_zero_words=sorted(care),separator_required_zero_words_before_final_complement=sorted(care),
        exact_minimum_certificates=projection['eliminations'],original_retained_coordinates=projection['kept'],
        relation_cell=dict(class_id=entry['id'],graph_code=entry['graph_code'],inputs=list(inputs),physical_outputs=2,
                           zero_truth_mask=zero_mask if partial else None,inherited_energy_multiplier=int(inherited_multiplier)),
        construction_type=('exact_joint_minimum_plus_verified_seven_native_multi_output_relation_cell' if five
                           else'exact_joint_minimum_plus_verified_six_native_multi_output_relation_cell'if unrestricted
                           else'exact_joint_minimum_plus_verified_zero_field_multi_output_relation_cell'),
        original_arithmetic_labels_preserved=True,coefficient_solver_used=False,
        source_polynomial_restriction_claimed=False,uniform_linear_compiler_proved=False,global_minimality_proved=False)
