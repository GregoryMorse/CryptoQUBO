"""Exact affine response of a quadratic energy between two local states.

Fix k local bits to v0 or v1, leaving all other bits u as context. Then
Q(u,v1)-Q(u,v0) is AFFINE in u: context-context terms cancel. Hence a
zero witness chosen by minimum energy in a two-state arithmetic fiber is
a linear-threshold choice on that context, separately for each local
state-pair class. For integer Q, score2*(Q1-Q0)+1 breaks ties toward v0
without changing a nonzero sign. If |coeff(Q)|<=C, its context weights
are <=2*k*C and its intercept <=k*(k+1)*C+1. For k3,C2:12 and25.

This is necessary witness-selection geometry, not a sufficient QUBO test,
an arbitrary Boolean-affine restriction, or a uniform inverse compiler.
Independent classifiers per pair class relax their shared-Q origin; any
result still needs the full nonnegative integer energy/coverage audit.
"""
from sat_qubo.modular_cache import _zero_auxiliary_terms


def affine_local_energy_difference(coefficients,variables,local_axes,first,second):
    axes=tuple(local_axes);first=tuple(first);second=tuple(second);q=tuple(coefficients)
    if(type(variables)is not int or not 1<=variables<=24 or not 1<=len(axes)<=variables or
       len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<variables for i in axes)or
       len(first)!=len(axes)or len(second)!=len(axes)or first==second or
       any(type(x)is not int or x not in(0,1)for x in(*first,*second))or
       len(q)!=1+variables+variables*(variables-1)//2 or any(type(x)is not int for x in q)):
        raise ValueError('exact integer QUBO and two distinct fixed local bit patterns required')
    _constant,linear,pairs=_zero_auxiliary_terms(q,variables)
    positions={axis:i for i,axis in enumerate(axes)}
    delta={axis:second[j]-first[j]for j,axis in enumerate(axes)}
    context=[i for i in range(variables)if i not in positions]
    offset=sum(linear[i]*delta[i]for i in axes);weights={i:0 for i in context}
    for (i,j),value in pairs.items():
        if i in positions and j in positions:
            a,b=positions[i],positions[j]
            offset+=value*(second[a]*second[b]-first[a]*first[b])
        elif i in positions:weights[j]+=value*delta[i]
        elif j in positions:weights[i]+=value*delta[j]
    return dict(context_axes=context,difference_constant=offset,
        difference_weights=[weights[i]for i in context])


def strict_integer_response_classifier(coefficients,variables,local_axes,first,second):
    coefficients=tuple(coefficients);local_axes=tuple(local_axes)
    result=affine_local_energy_difference(coefficients,variables,local_axes,first,second)
    k=len(local_axes);cap=max(map(abs,coefficients),default=0)
    result.update(score_constant=2*result['difference_constant']+1,
        score_weights=[2*x for x in result['difference_weights']],
        maximum_abs_weight_bound=2*k*cap,maximum_abs_intercept_bound=k*(k+1)*cap+1,
        negative_score_selects_second=True,positive_score_selects_first=True,
        zero_energy_tie_selects_first=True)
    if(abs(result['score_constant'])>result['maximum_abs_intercept_bound']or
       max(map(abs,result['score_weights']),default=0)>result['maximum_abs_weight_bound']):
        raise AssertionError('affine response coefficient bound failed')
    return result
