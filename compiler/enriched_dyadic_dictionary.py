"""One explicit nonlinear Boolean enrichment of a finite source dictionary.

The extra basis dimension is used only during arithmetic discovery. It is
NOT an emitted auxiliary: a candidate still counts only its selected visible
decoder coordinates. Keep the enrichment row in every eliminated-window
system, so both decoded outputs cancel it exactly.
"""
import hashlib
import numpy as np
from compiler.dyadic_boolean_dictionary import scaled_Boolean_dyadic_family
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from sat_qubo.shared_inverse_leaf import verify_shared_leaf


def enriched_dictionary(parent,spec,*,extra_columns=64):
    n=parent['variables'];m=parent['modulus'];axes=spec['axes'];kind=spec['kind']
    if(not 3<=n<=15 or m&(m-1)or not 4<=m<=4096 or not 4<=extra_columns<=128 or
       kind not in('majority3','AND2','parity3')or len(axes)!=(2 if kind=='AND2' else 3)or
       len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<n for i in axes)):
        raise ValueError('bounded explicit nonlinear source coordinate required')
    audit=verify_shared_leaf(parent)
    bits=(np.asarray(audit['all_zero_words'],dtype=np.int64)[:,None]>>np.arange(n))&1
    h=((bits[:,axes].sum(axis=1)>=2).astype(np.int64)if kind=='majority3'else
       np.bitwise_xor.reduce(bits[:,axes],axis=1)if kind=='parity3'else np.prod(bits[:,axes],axis=1))
    h=h^h[0];augmented=np.column_stack((bits,h));B=np.column_stack((np.ones(len(bits),dtype=np.int64),augmented))
    old_basis=B[:,:-1];old_quotient=compile_full_rank_power_two_quotient(old_basis.tolist(),m)
    residual=(h-old_basis@np.asarray(old_quotient.coefficients(h.tolist()),dtype=np.int64))%m
    combined=int(np.bitwise_or.reduce(residual));nonprimitive=combined!=0 and not combined&1
    if nonprimitive:
        from compiler.cyclic_dyadic_enrichment import scaled_boolean_cyclic_extension
        family,full_metadata,B,quotient=scaled_boolean_cyclic_extension(bits,h,m)
    else:
        quotient=compile_full_rank_power_two_quotient(B.tolist(),m)
        family,full_metadata=scaled_Boolean_dyadic_family(augmented,m)
    old,_=scaled_Boolean_dyadic_family(bits,m)
    key=lambda truth:np.packbits(np.asarray(truth,dtype=np.uint8)).tobytes()
    old_scales={key(row[1]):row[2]for row in old};positions={key(row[1]):i for i,row in enumerate(family)}
    native=[positions[key(column^column[0])]for column in (bits.T if nonprimitive else augmented.T)]
    if len(set(native))!=(n if nonprimitive else n+1)or any(family[i][2]!=1 for i in native):
        raise AssertionError('independent native/enrichment coordinates not full precision')
    def priority(index):
        coefficients,truth,scale,support=family[index];prior=old_scales.get(key(truth))
        category=0 if prior is not None and scale<prior else 1 if prior is None and scale<=m//4 else 2
        return category,scale,support,int(np.count_nonzero(coefficients)),index
    fresh=sorted((i for i in range(len(family))if i not in set(native)),key=priority)[:extra_columns if nonprimitive else extra_columns-1]
    chosen=[*native,*fresh];C=np.column_stack([family[i][0]for i in chosen])
    truth=np.column_stack([family[i][1]for i in chosen]);scales=np.asarray([family[i][2]for i in chosen])
    T=np.asarray([[parent['left_offset'],parent['right_offset']],*zip(parent['left_weights'],parent['right_weights']),[0,0]],dtype=np.int64)%m
    if np.any(B@C%m!=truth*scales[None,:]%m):raise AssertionError('enriched scaled Boolean identity failed')
    decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@
             np.column_stack((parent['left_weights'],parent['right_weights'])))%m
    if np.any(B@T%m!=decoded):raise AssertionError('enrichment changed source arithmetic labels')
    upgrades=[i for i,row in enumerate(family)if key(row[1])in old_scales and row[2]<old_scales[key(row[1])]]
    metadata=dict(enrichment_spec=spec,h_truth_sha256=hashlib.sha256(h.tobytes()).hexdigest(),
        additional_source_basis_dictionary_indices=[]if nonprimitive else[n],all_source_module_dictionary_columns_included=False,
        full_enriched_scaled_dictionary_functions=len(family),selected_dictionary_columns=len(chosen),
        old_functions_with_strictly_improved_precision=len(upgrades),
        selected_precision_upgrades=sum(i in upgrades for i in chosen),
        odd_minor_pivot_rows=list(quotient.pivot_rows),inverse_pivot_matrix=[list(r)for r in quotient.inverse_pivot_matrix],
        full_enumeration_metadata=full_metadata,
        enrichment_basis_dimension_is_NOT_an_emitted_auxiliary=True)
    if nonprimitive:
        metadata['additional_source_basis_coefficient_columns']=[[0]*n+[1]]
        metadata['source_basis_has_nonBoolean_primitive_torsion_direction']=True
    return(bits,C,truth,T,scales,metadata)
