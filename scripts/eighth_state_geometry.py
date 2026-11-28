"""Counted Z/8-state replacements of the frozen4096 inverse decoder.

Only radix proposals and honest arithmetic fibers are constructed here.
No quadratic feasibility, global minimality, or uniform family follows.
"""
from itertools import combinations_with_replacement
from scripts.search_routed_copy_inverse_leaf import rows
import numpy as np


EIGHTH_AXES=(10,11,13,14,15,16,17,18)
EIGHTH_WEIGHTS=(5,2,6,3,6,4,4,4)


def eighth_code_fibers(base,digits,*,affine_phase=0):
    digits=tuple(digits);m=4096;unit=512
    if (base['modulus']!=m or base['width']!=20 or not 3<=len(digits)<=5 or
            tuple(sorted(digits))!=digits or any(type(w) is not int or w not in (1,2,3,4) for w in digits) or
            type(affine_phase) is not int or not 0<=affine_phase<8):
        raise ValueError('frozen4096 chart,3..5normalized eighth digits,and phase0..7 required')
    if any((base['left_weights'][i],base['right_weights'][i])!=(unit*w,0)
           for i,w in zip(EIGHTH_AXES,EIGHTH_WEIGHTS)):
        raise ValueError('source eight-state geometry changed')
    kept=tuple(i for i in range(20) if i not in EIGHTH_AXES)
    codes=tuple(tuple(word for word in range(1 << len(digits))
                      if (affine_phase+sum(w*(word >> i & 1) for i,w in enumerate(digits))) % 8==residue)
                for residue in range(8))
    if not all(codes):raise ValueError('proposed digits do not cover all eight state residues')
    selected=[];local_groups=[]
    for word in base['selected']:
        residue=sum(w*(word >> i & 1) for i,w in zip(EIGHTH_AXES,EIGHTH_WEIGHTS)) % 8
        prefix=sum((word >> i & 1) << j for j,i in enumerate(kept))
        group=tuple(prefix|(code << len(kept)) for code in codes[residue])
        local_groups.append(group);selected.append(group[0])
    case=dict(base,width=len(kept)+len(digits),kept_axes=kept,merged_axes=EIGHTH_AXES,
              left_offset=(base['left_offset']+unit*affine_phase) % m,
              left_weights=tuple(base['left_weights'][i] for i in kept)+tuple(unit*w for w in digits),
              right_weights=tuple(base['right_weights'][i] for i in kept)+(0,)*len(digits),
              selected=tuple(sorted(selected)),eighth_output_digits=digits,eighth_affine_phase=affine_phase,
              state_group_order=8,representative_rule='ANY_per_retained_source_prefix')
    case.pop('seed')
    pool=tuple(w for group in local_groups for w in group)
    if len(set(selected))!=256 or len(set(pool))!=len(pool) or np.any(rows(case,pool)[2]):
        raise AssertionError('eighth-state recoding lost unit coverage or arithmetic truth')
    return case,tuple(local_groups)


def eighth_radix_grammar(*,all_complement_phases=False):
    """Targeted repeated/mixed extensions of(1,2,4),not all radices.

Every pattern contains4. Complementing that output preserves its weight
mod8 and changes phase by4,so phases0..3 cover feasibility up to a Boolean
gauge. Bounded-coefficient polishing must still consider both gauges.
"""
    seen=set()
    for extra in range(3):
        for tail in combinations_with_replacement((1,2,3,4),extra):
            digits=tuple(sorted((1,2,4)+tail))
            if digits in seen:continue
            seen.add(digits)
            for phase in range(8 if all_complement_phases else 4):
                yield digits,phase
