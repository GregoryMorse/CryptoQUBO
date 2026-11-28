"""Exact scaled Boolean dictionary for one cyclic dyadic module extension.

An old odd-minor module B plus Boolean h need not be free. Write
  h = B*a + d*g (mod 2**r),
where g is the primitive normalized old-module remainder. [B,g] has an
odd minor; the actual module [B,h] consists exactly of [B,g] coefficient
vectors whose last entry is divisible by d. Boolean pivot enumeration
therefore remains complete, with one extra divisibility condition.

This is arithmetic discovery on finite source rows, NOT a QUBO gadget or
a free emitted auxiliary. g itself need not be Boolean.
"""
import math
import numpy as np
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient


def scaled_boolean_cyclic_extension(bits,h,modulus,*,batch=256):
    bits=np.asarray(bits);h=np.asarray(h)
    if(type(modulus)is not int or not 4<=modulus<=4096 or modulus&(modulus-1)or
       bits.ndim!=2 or not 1<=bits.shape[1]<=15 or not 1<=len(bits)<=4096 or
       h.shape!=(len(bits),)or bits.dtype.kind not in 'biu'or h.dtype.kind not in 'biu'or
       np.any((bits!=0)&(bits!=1))or np.any((h!=0)&(h!=1))or not 1<=batch<=1024):
        raise ValueError('bounded Boolean source and one cyclic dyadic extension required')
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));old=compile_full_rank_power_two_quotient(B.tolist(),modulus)
    coefficients=np.asarray(old.coefficients(h.tolist()),dtype=np.int64)
    residual=(h-B@coefficients)%modulus;combined=int(np.bitwise_or.reduce(residual))
    if not combined:raise ValueError('enrichment already belongs to the full old dyadic module')
    divisor=combined&-combined;primitive=residual//divisor;E=np.column_stack((B,primitive))
    new=compile_full_rank_power_two_quotient(E.tolist(),modulus)
    inverse=np.asarray(new.inverse_pivot_matrix,dtype=np.int64);evaluation=E@inverse%modulus
    rank=E.shape[1];answers=[]
    for start in range(0,1<<rank,batch):
        patterns=((np.arange(start,min(start+batch,1<<rank),dtype=np.int64)[:,None]>>np.arange(rank))&1).T
        values=evaluation@patterns%modulus;truth=values&1
        keep=(truth[0]==0)&np.any(truth!=0,axis=0);values=values[:,keep];truth=truth[:,keep]
        C=inverse@patterns[:,keep]%modulus;errors=np.bitwise_or.reduce((values-truth)%modulus,axis=0)
        for j in range(truth.shape[1]):
            error=int(errors[j]);free_scale=1 if not error else modulus//(error&-error)
            divisibility_scale=divisor//math.gcd(divisor,int(C[-1,j]));scale=max(free_scale,divisibility_scale)
            vector=C[:,j]*scale%modulus
            if scale>=modulus or vector[-1]%divisor or np.any(E@vector%modulus!=scale*truth[:,j]%modulus):
                raise AssertionError('cyclic-extension Boolean identity or divisibility failed')
            answers.append((vector,truth[:,j].astype(np.int8),scale,int(np.count_nonzero(C[1:,j]&1))))
    answers.sort(key=lambda row:(row[2],row[3],int(np.count_nonzero(row[0])),tuple(row[0])))
    if len(answers)!=(1<<(rank-1))-1:raise AssertionError('complete extended source-parity count changed')
    metadata=dict(coefficient_ring_modulus=modulus,free_supermodule_rank=rank,
        actual_extension_divisor=divisor,actual_extension_cyclic_order=modulus//divisor,
        actual_extension_is_nonfree_over_the_dyadic_ring=divisor>1,
        normalized_remainder_values=primitive.tolist(),old_affine_coefficients=coefficients.tolist(),
        pivot_rows=list(new.pivot_rows),inverse_pivot_matrix=[list(row)for row in new.inverse_pivot_matrix],
        scaled_Boolean_functions_up_to_NOT=len(answers),
        minimum_scale_counts={s:sum(row[2]==s for row in answers)for s in sorted({row[2]for row in answers})},
        scaled_source_module_dictionary_complete=True,minimum_dyadic_scales_exact=True,
        primitive_basis_direction_is_NOT_an_emitted_coordinate=True,
        quadratic_separator_feasibility_NOT_implied=True)
    return answers,metadata,E,new
