"""Normalize and integer-replay a fixed charged-prefix/suffix identity.

No truth function is free: each prefix is one physical head and each
remaining suffix high-bit class is another.  This is a discovery adapter;
only the separate streamed sequential compiler proves the whole QUBO.
"""
import numpy as np
from compiler.current_care_technology import pack


def normalize(context,augmented,prefixes,point):
    old=context['B'].shape[1];k=len(prefixes);A=augmented['A']
    if (not 1<=k<=2 or A.shape!=(len(context['A']),old+k+1)
            or not np.array_equal(A[:,:old+1],context['A'])
            or any(len(f)!=old+1 or any(type(v) is not int for v in f) for f in prefixes)):
        raise ValueError('one/two explicitly charged, original-parent prefix forms required')
    S=context['A']@np.asarray(prefixes,dtype=np.int64).T
    if np.any((S<0)|(S>3)) or not np.array_equal(A[:,old+1:],S//2):
        raise ValueError('ordered identity lost complete original prefix graph')
    groups={}
    for raw in point['count_forms']:
        if len(raw)!=A.shape[1] or any(type(v) is not int for v in raw) or sum(map(abs,raw))>=2**20:
            raise ValueError('bounded original augmented suffix form required')
        values=A@np.asarray(raw,dtype=np.int64)
        if np.any((values<0)|(values>3)):raise ValueError('ordered suffix outside COMPLETE0..3 range')
        label=augmented['affine'].reduce(pack(values//2))[0]
        if label:groups.setdefault(label,[]).append(list(raw))
    score=lambda f:(max(map(abs,f)),sum(map(abs,f)),tuple(f))
    forms=[min(v,key=score) for v in groups.values() if len(v)%2]
    truth=context['carry']
    for f in forms:truth^=pack((A@np.asarray(f,dtype=np.int64))//2)
    rem,code=augmented['affine'].reduce(truth)
    if rem or not 1<=k+len(forms)<=8:
        raise ValueError('ordered identity failed full carry or eight-head physical budget')
    phase=[code >> i&1 for i in range(old+k+1)]
    blocks=[dict(form=[*f,*([0]*i)],weights=[2]) for i,f in enumerate(prefixes)]
    blocks.extend(dict(form=[*f,*([0]*i)],weights=[2]) for i,f in enumerate(forms))
    modes=['carry' if bit else 'orbit' for bit in phase[old+1:]]+['carry']*len(forms)
    return dict(kind='FULL_CARE_ordered_count_identity_NEEDS_sequential_QUBO_certificate',
        blocks=blocks,phase=phase[:old+1],head_modes=modes,
        charged_count_outputs=k+len(forms),prefix_forms=[list(f) for f in prefixes],suffix_forms=forms,
        prefix_reused_by_suffix=any(any(f[old+1:]) for f in forms),
        full_integer_ranges_and_carry_replayed=True,
        orbit_twisted_internal_state_count=sum(mode=='orbit' and any(f[old+1+j] for f in forms)
            for j,mode in enumerate(modes[:k])),
        explicit_physical_state_cost_includes_ALL_prefixes=True)
