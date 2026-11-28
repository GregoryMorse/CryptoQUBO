"""Complete Boolean functions in a full-mod-2-rank affine dyadic module.

Reuses the existing odd-minor quotient. Enumerate 2**rank Boolean values on
the pivot rows, not modulus**rank coefficients. Rank-deficient modules are
explicitly unsupported here; no claim that a chosen representative lifts.
Dictionary membership is arithmetic, NOT a quadratic-separator theorem.
"""
import numpy as np
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient


def Boolean_dyadic_affine_family(bits,modulus,*,batch=256):
    bits=np.asarray(bits)
    if type(modulus)is not int or not 2<=modulus<=4096 or modulus&(modulus-1):
        raise ValueError('power-of-two modulus through4096 required')
    if (bits.ndim!=2 or not len(bits)or len(bits)>4096 or bits.shape[1]>15 or
            bits.dtype.kind not in 'biu' or np.any((bits!=0)&(bits!=1))or not 1<=batch<=1024):
        raise ValueError('bounded exact Boolean source rows required')
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));rank=B.shape[1]
    quotient=compile_full_rank_power_two_quotient(B.tolist(),modulus)
    inverse=np.asarray(quotient.inverse_pivot_matrix,dtype=np.int64)
    E=B@inverse%modulus;answer=[]
    for start in range(0,1<<rank,batch):
        patterns=((np.arange(start,min(start+batch,1<<rank),dtype=np.int64)[:,None]>>np.arange(rank))&1).T
        values=E@patterns%modulus
        keep=np.all((values==0)|(values==1),axis=0)&(values[0]==0)&np.any(values!=0,axis=0)
        C=inverse@patterns[:,keep]%modulus
        for j,truth in enumerate(values[:,keep].T):
            coefficients=C[:,j].copy()
            if not np.array_equal(B@coefficients%modulus,truth):raise AssertionError('dyadic dictionary identity failed')
            answer.append((coefficients,truth.astype(np.int8)))
    answer.sort(key=lambda r:(int(np.count_nonzero(r[0][1:])),int(np.minimum(r[0],(-r[0])%modulus).sum()),tuple(r[0])))
    return answer,dict(affine_span_rank=rank,pivot_rows=list(quotient.pivot_rows),
        inverse_pivot_matrix=inverse.tolist(),source_coordinate_basis_columns=list(range(rank)),
        coefficient_denominator=1,coefficient_ring_modulus=modulus,
        Boolean_functions_up_to_NOT=len(answer),pivot_Boolean_patterns=1<<rank,
        Boolean_function_enumeration_complete_in_source_affine_module=True,
        coefficient_representations_complete=True,full_mod2_column_rank_verified=True,
        quadratic_separator_feasibility_NOT_implied=True)


def scaled_Boolean_dyadic_family(bits,modulus,*,batch=256):
    """Every source-GF2-affine Boolean function, at its MINIMUM dyadic scale.

    If 2**s*f=B*c and B has an odd minor, then c is divisible by 2**s;
    equivalently f belongs to image(B) modulo modulus/2**s. Enumerating
    Boolean pivot assignments modulo2 therefore covers all such functions.
    The existing full-modulus syndrome gives the exact strongest precision.
    Constants are omitted, and functions are normalized up to output NOT.
    """
    bits=np.asarray(bits)
    if type(modulus)is not int or not 2<=modulus<=4096 or modulus&(modulus-1):
        raise ValueError('power-of-two modulus through4096 required')
    if (bits.ndim!=2 or not len(bits)or len(bits)>4096 or bits.shape[1]>16 or
            bits.dtype.kind not in 'biu'or np.any((bits!=0)&(bits!=1))or not 1<=batch<=1024):
        raise ValueError('bounded exact Boolean source rows required')
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));d=B.shape[1]
    compiled=compile_full_rank_power_two_quotient(B.tolist(),modulus)
    inverse=np.asarray(compiled.inverse_pivot_matrix,dtype=np.int64);E=B@inverse%modulus;answer=[]
    for start in range(0,1<<d,batch):
        patterns=((np.arange(start,min(start+batch,1<<d),dtype=np.int64)[:,None]>>np.arange(d))&1).T
        values=E@patterns%modulus;truth=values&1
        keep=(truth[0]==0)&np.any(truth!=0,axis=0)
        values=values[:,keep];truth=truth[:,keep];C=inverse@patterns[:,keep]%modulus
        residual=np.bitwise_or.reduce((values-truth)%modulus,axis=0)
        for j in range(truth.shape[1]):
            residue=int(residual[j]);scale=1 if residue==0 else modulus//(residue&-residue)
            coefficient=C[:,j]*scale%modulus
            if not np.array_equal(B@coefficient%modulus,scale*truth[:,j]%modulus):
                raise AssertionError('scaled dyadic Boolean identity failed')
            xor_support=int(np.count_nonzero(C[1:,j]&1))
            answer.append((coefficient,truth[:,j].astype(np.int8),scale,xor_support))
    answer.sort(key=lambda r:(r[2],r[3],int(np.count_nonzero(r[0])),tuple(r[0])))
    expected=(1<<bits.shape[1])-1
    if len(answer)!=expected:raise AssertionError('full-rank GF2 Boolean-function count changed')
    return answer,dict(affine_span_rank=d,source_coordinate_basis_columns=list(range(d)),
        coefficient_ring_modulus=modulus,scaled_Boolean_functions_up_to_NOT=len(answer),
        minimum_scale_counts={s:sum(row[2]==s for row in answer)for s in sorted({row[2]for row in answer})},
        scaled_source_module_dictionary_complete=True,minimum_dyadic_scales_exact=True,
        arbitrary_nonlinear_coordinates_NOT_enumerated=True,
        quadratic_separator_feasibility_NOT_implied=True)
