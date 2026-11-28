"""Solver-free elimination of integer-affine Boolean coordinates.

Assume the input QUBO is nonnegative on its Boolean cube. Substitute the
integer affine forms T_i(z), and add K*sum(T_i*(T_i-1)). Each summand is
nonnegative on integer T_i, vanishing precisely for Boolean values. On
the remaining domain the old energy is nonnegative; outside it a finite
coefficient-L1 bound gives a constructive K. No new variables are added.
Completeness requires the caller to prove every desired old zero has an
image under the chosen reconstruction; that is NOT automatic.
"""
import math
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def _expanded(variables,constant=0):
    return [constant,[0]*variables,{}]


def _add_form(out,form,weight):
    out[0]+=weight*form[0]
    for i,a in enumerate(form[1:]):out[1][i]+=weight*a


def _add_product(out,A,B,weight):
    for i,a in enumerate(A):
        if not a:continue
        for j,b in enumerate(B):
            value=weight*a*b
            if not value:continue
            if not i and not j:out[0]+=value
            elif not i:out[1][j-1]+=value
            elif not j or i==j:out[1][i-1]+=value
            else:
                key=tuple(sorted((i-1,j-1)))
                out[2][key]=out[2].get(key,0)+value


def _vector(out):
    return tuple(map(int,_zero_auxiliary_vector(*out)))


def _energy(vector,bits):
    import numpy as np
    c,linear,pairs=_zero_auxiliary_terms(vector,bits.shape[1])
    energy=np.full(len(bits),c,dtype=np.int64)
    for i,a in enumerate(linear):
        if a:energy+=a*bits[:,i]
    for(i,j),a in pairs.items():
        if a:energy+=a*bits[:,i]*bits[:,j]
    return energy


def eliminate_integer_affine_coordinates(coefficients,old_variables,reconstruction,*,exact_multiplier=False):
    """Reconstruction row i is (constant, coefficients of new bits) for b_i."""
    if len(reconstruction)!=old_variables or not reconstruction:raise ValueError('one reconstruction per old bit required')
    n=len(reconstruction[0])-1
    if not 0<=n<old_variables<=24:raise ValueError('strict finite coordinate elimination required')
    if any(len(row)!=n+1 or any(type(v)is not int for v in row)for row in reconstruction):
        raise ValueError('integer affine reconstruction required; rational roots need different domain penalties')
    if any(type(v)is not int for v in coefficients):raise ValueError('integer QUBO coefficients required')
    c,linear,pairs=_zero_auxiliary_terms(coefficients,old_variables)
    substituted=_expanded(n,c);penalty=_expanded(n)
    for a,row in zip(linear,reconstruction):_add_form(substituted,row,a)
    for(i,j),a in pairs.items():_add_product(substituted,reconstruction[i],reconstruction[j],a)
    for row in reconstruction:
        _add_product(penalty,row,row,1);_add_form(penalty,row,-1)
    q=_vector(substituted);P=_vector(penalty)
    if max(sum(map(abs,q)),sum(map(abs,P)))>=2**50:raise ValueError('unsafe exact-energy envelope')
    K=1+sum(map(abs,q));method='symbolic_L1_bound_no_cube_enumeration'
    if exact_multiplier:
        import numpy as np
        if n>20:raise ValueError('finite minimum-repair audit limited to20 coordinates')
        K=0
        for start in range(0,1<<n,4096):
            bits=((np.arange(start,min(start+4096,1<<n),dtype=np.int64)[:,None]>>np.arange(n))&1)
            energy=_energy(q,bits);root=_energy(P,bits)
            if np.any(root<0)or np.any((root==0)&(energy<0)):
                raise ValueError('old QUBO nonnegativity assumption fails on the reconstructed Boolean domain')
            outside=root>0
            if np.any(outside):K=max(K,int(((1-energy[outside]+root[outside]-1)//root[outside]).max()))
        method='streamed_exact_minimum_integer_domain_repair'
    result=tuple(int(a+K*b)for a,b in zip(q,P))
    divisor=math.gcd(*result)or 1;result=tuple(a//divisor for a in result)
    return dict(variables=n,coefficients=result,substituted_coefficients=q,
        Boolean_domain_penalty_coefficients=P,domain_penalty_multiplier=K,
        common_coefficient_gcd_removed=divisor,integer_affine_reconstruction=reconstruction,
        multiplier_method=method,new_auxiliaries=0,coefficient_solver_used=False,
        old_zero_coverage_requires_independent_caller_check=True)
