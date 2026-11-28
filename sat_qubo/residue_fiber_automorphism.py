"""Local Boolean involutions preserving affine residue decoders.

Conditional swaps of equal decoder columns work for any modulus. In a
dyadic decoder, simultaneously flipping two half-modulus digits preserves
their residue. A single half-modulus XOR shear instead adjusts the control
column by the target column. None introduces a variable. These identities
do NOT say that a transformed zero transversal has a quadratic separator.
"""
from itertools import product


def transform_word(word,config,width):
    if type(word) is not int or not 0<=word<1<<width:raise ValueError('bounded exact Boolean word required')
    control=config['control'];targets=tuple(config['targets']);mode=config['mode']
    if (type(control) is not int or not 0<=control<width or
        any(type(i) is not int or not 0<=i<width for i in targets) or
        len(set(targets))!=len(targets) or control in targets or
        (mode in ('paired-flip','swap') and len(targets)!=2) or
        (mode=='shear' and len(targets)!=1) or mode not in ('paired-flip','swap','shear')):
        raise ValueError('distinct counted local involution ports required')
    if not (word>>control&1):return word
    if mode=='swap':
        a,b=targets
        return word^((1<<a)|(1<<b)) if (word>>a&1)!=(word>>b&1) else word
    return word^sum(1<<i for i in targets)


def rechart_decoders(case,config):
    n=case['width'];m=case['modulus'];control=config['control'];targets=tuple(config['targets']);mode=config['mode']
    transform_word(0,config,n)
    if control>=n-2 or any(i>=n-2 for i in targets):raise ValueError('offset ports must stay counted and unchanged')
    changed=dict(case)
    for side in ('left','right'):
        weights=tuple(case[side+'_weights']);selected=tuple(weights[i] for i in targets)
        if mode=='swap' and selected[0]!=selected[1]:raise ValueError('swapped decoder columns must agree')
        if mode=='paired-flip' and (m%2 or selected[0]!=selected[1] or 2*selected[0]%m):
            raise ValueError('equal order-two decoder columns required')
        if mode=='shear' and 2*selected[0]%m:raise ValueError('order-two XOR target required')
        updated=list(weights)
        if mode=='shear':updated[control]=(updated[control]+updated[targets[0]])%m
        changed[side+'_weights']=tuple(updated)
    if any(not a and not b for a,b in zip(changed['left_weights'],changed['right_weights'])):
        raise ValueError('a rechart must not turn a counted radix digit into a hidden auxiliary')
    # Check the local identity on at most three ports. Unchanged columns and
    # offsets cancel, so this proves equality on the complete Boolean cube.
    ports=(control,*targets)
    for bits in product((0,1),repeat=len(ports)):
        word=sum(bit<<port for bit,port in zip(bits,ports));new=transform_word(word,config,n)
        if transform_word(new,config,n)!=word:raise AssertionError('local map is not an involution')
        for side in ('left','right'):
            old=sum(case[side+'_weights'][i]*(word>>i&1) for i in ports)%m
            value=sum(changed[side+'_weights'][i]*(new>>i&1) for i in ports)%m
            if old!=value:raise AssertionError('local residue identity failed')
    if 'selected' in case:
        changed['selected']=tuple(sorted(transform_word(int(w),config,n) for w in case['selected']))
    if 'unpinned_case' in case:
        core=dict(case['unpinned_case']);width=core['width']
        split=core['left_active']
        if (any(changed['left_weights'][i] for i in range(split,width)) or
            any(changed['right_weights'][i] for i in range(split))):
            raise ValueError('the counted wrapper requires disjoint operand digit blocks')
        core['left_weights']=changed['left_weights'][:width]
        core['right_weights']=changed['right_weights'][:width]
        changed['unpinned_case']=core
    changed['reference_seed_not_verified_for_recharted_teacher']=True
    changed['residue_automorphism']=dict(config)
    changed['local_decoder_involution_identity_verified']=True
    return changed
