"""Exact port identification for factor-ported nonnegative relation cells.

A copied input whose right radix weight is zero can use the EXISTING left
input instead. No auxiliary is introduced. This routine proves a polynomial
restriction identity only; the caller must verify the cell and its decoded
semantic coverage separately. All vectors have constant LAST.
"""
from __future__ import annotations

import itertools

from .integer_qubo_rechart import _width
from .modular_cache import _zero_auxiliary_vector


def copy_shared_cell_coefficients(coefficients,raw_right_weights,state_weights):
    raw_right_weights=tuple(raw_right_weights);state_weights=tuple(state_weights)
    width=_width(coefficients);raw_width=len(raw_right_weights);cell_raw=width-len(state_weights)
    if (not 1<=raw_width<=20 or not 0<=cell_raw<=raw_width or
        any(type(w) is not int or w<0 for w in (*raw_right_weights,*state_weights)) or
        any(not w for w in state_weights)):
        raise ValueError('finite raw input ports and nonzero exposed state weights required')
    retained=tuple(i for i,w in enumerate(raw_right_weights) if w)
    raw_nodes={i:raw_width+j for j,i in enumerate(retained)}
    begin=raw_width+len(retained);total=begin+len(state_weights)
    nodes=(*(raw_nodes.get(i,i) for i in range(cell_raw)),*range(begin,total))
    linear=[0]*total;pairs={}
    for i,j in raw_nodes.items():linear[i]+=1;linear[j]+=1;pairs[i,j]=-2
    for i,v in zip(nodes,coefficients[:width]):linear[i]+=v
    for (i,j),v in zip(itertools.combinations(nodes,2),coefficients[width:-1]):
        key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+v
    result=tuple(_zero_auxiliary_vector(coefficients[-1],linear,pairs))
    return result,dict(total_variables=total,cell_nodes=nodes,retained_raw_right_ports=retained,
        removed_copy_ports=tuple(i for i,w in enumerate(raw_right_weights) if not w),
        variables_added=0,removed_copies_identified_with_existing_left_bits=True,
        polynomial_restriction_identity=True,requires_separately_verified_nonnegative_cell=True,
        semantic_coverage_requires_separate_check=True,uniform_linear_recurrence_proved=False)
