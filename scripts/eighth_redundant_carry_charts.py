"""Source-aware five-digit Z/8 charts using a redundant carry code.

Keep the two odd-weight source functions a,b, choose odd new weights,
and encode the even residual through c+g+2h=r mod4, where c is an existing
source function, g=c XOR r0 and h=r1 XOR(c AND g). These are chart
proposals only, not automatically nonnegative quadratic gadgets.
"""
from scripts.eighth_state_geometry import EIGHTH_AXES,EIGHTH_WEIGHTS,eighth_code_fibers
from scripts.fold_required_chart import fold_required_chart
from scripts.search_routed_copy_inverse_leaf import rows
import numpy as np


def redundant_code(window_word,context,odd_weights):
    wa,wb=tuple(odd_weights)
    if wa not in (1,3) or wb not in (1,3) or context not in (0,1) or not 0<=window_word<256:
        raise ValueError('two normalized odd weights,one context bit,and eight source bits required')
    bits={i:window_word >> j & 1 for j,i in enumerate(EIGHTH_AXES)}
    total=sum(w*bits[i] for i,w in zip(EIGHTH_AXES,EIGHTH_WEIGHTS)) % 8
    a,b=bits[10],bits[14];even=(total-wa*a-wb*b) % 8
    if even%2:raise AssertionError('odd source and output contributions lost parity')
    residue=even//2;c=int(context);g=c^(residue&1);h=(residue>>1)^(c&g)
    roles=((wa,'a'),(wb,'b'),(2,'context'),(2,'sum'),(4,'carry'))
    values=dict(a=a,b=b,context=c,sum=g,carry=h)
    roles=tuple(sorted(roles,key=lambda p:(p[0],('a','b','context','sum','carry').index(p[1]))))
    result=tuple(values[name] for weight,name in roles)
    if sum(w*v for (w,name),v in zip(roles,result)) % 8!=total:
        raise AssertionError('redundant carry code changed its decoded residue')
    return roles,result


def redundant_carry_case(base,context_axis,odd_weights=(1,1)):
    if type(context_axis) is not int or not 0<=context_axis<20:
        raise ValueError('context must be one existing source coordinate')
    roles,_=redundant_code(0,0,odd_weights);digits=tuple(w for w,name in roles)
    case,_=eighth_code_fibers(base,digits);kept=case['kept_axes'];selected=[]
    for word in base['selected']:
        window=sum((word >> i & 1) << j for j,i in enumerate(EIGHTH_AXES))
        _,bits=redundant_code(window,word >> context_axis & 1,odd_weights)
        selected.append(sum((word >> i & 1) << j for j,i in enumerate(kept))+
                        sum(b << (len(kept)+j) for j,b in enumerate(bits)))
    case=dict(case,selected=tuple(sorted(selected)),eighth_carry_context_source_axis=context_axis,
              eighth_carry_odd_weights=tuple(odd_weights),eighth_carry_roles=roles,
              representative_rule='two_odd_anchors_plus_redundant_even_carry')
    if len(set(selected))!=256 or np.any(rows(case,selected)[2]):
        raise AssertionError('redundant carry chart lost inverse truth or coverage')
    return fold_required_chart(case)
