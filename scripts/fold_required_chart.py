"""Fold constant/equal/complement columns BEFORE quadratic feasibility search.

For a fixed required zero chart this loses no unbounded quadratic encoding:
substituting binary literals in any valid old quadratic gives a quadratic
on the restricted cube with identical decoded semantics and witness coverage.
Do not merge a class into a decoder-absent auxiliary coordinate.
"""


def fold_required_chart(case):
    n=case['width'];m=case['modulus'];words=tuple(case['selected']);full=(1 << len(words))-1
    if not words or len(set(words))!=len(words) or any(type(w) is not int or not 0<=w<1 << n for w in words):
        raise ValueError('distinct bounded required Boolean words needed')
    groups={};constants=[]
    for i in range(n):
        signature=sum((word >> i & 1) << j for j,word in enumerate(words))
        if signature in (0,full):constants.append((i,int(signature==full)));continue
        key=min(signature,signature^full)
        if key not in groups:groups[key]=dict(reference=signature,members=[])
        groups[key]['members'].append((i,int(signature!=groups[key]['reference'])))
    aliases=[None]*n;lw=[];rw=[];lo=case['left_offset'];ro=case['right_offset'];skipped=[]
    for i,base in constants:
        aliases[i]=(None,base,0);lo+=case['left_weights'][i]*base;ro+=case['right_weights'][i]*base
    for group in groups.values():
        members=group['members']
        weights=[sum(case[side+'_weights'][i]*(1-2*base) for i,base in members) % m for side in ('left','right')]
        if not any(weights):
            # An existential logical state might still be useful. Preserve
            # these real radix ports rather than silently creating an aux.
            skipped.append(tuple(i for i,_ in members))
            for i,_ in members:
                j=len(lw);aliases[i]=(j,0,1);lw.append(case['left_weights'][i]);rw.append(case['right_weights'][i])
            continue
        j=len(lw);lw.append(weights[0]);rw.append(weights[1])
        for i,base in members:
            aliases[i]=(j,base,1-2*base);lo+=case['left_weights'][i]*base;ro+=case['right_weights'][i]*base
    selected=[]
    for word in words:
        bits=[None]*len(lw)
        for i,(j,base,sign) in enumerate(aliases):
            old=word >> i & 1
            if j is None:
                if old!=base:raise AssertionError('nonconstant required column')
                continue
            value=old^base
            if bits[j] is not None and bits[j]!=value:raise AssertionError('inconsistent literal alias')
            bits[j]=value
        selected.append(sum(bit << j for j,bit in enumerate(bits)))
    child=dict(case,width=len(lw),left_weights=tuple(lw),right_weights=tuple(rw),
               left_offset=lo % m,right_offset=ro % m,selected=tuple(sorted(set(selected))),
               state_chart_folding=dict(original_width=n,aliases=tuple(aliases),
                                        constants_removed=len(constants),
                                        decoder_absent_merges_skipped=tuple(skipped),
                                        lossless_for_fixed_chart_unbounded_quadratic_feasibility=True))
    if len(child['selected'])!=len(words):raise AssertionError('folding collapsed distinct inverse-prefix witnesses')
    if any(not a and not b for a,b in zip(lw,rw)):raise AssertionError('folding introduced a hidden auxiliary')
    for name in ('eighth_output_digits','eighth_affine_phase'):
        if name in child:child['proposal_'+name]=child.pop(name)
    child.pop('seed',None)
    for word in words:
        new=sum(((word >> i & 1)^base) << j for i,(j,base,sign) in enumerate(aliases)
                if j is not None and next(k for k,a in enumerate(aliases) if a[0]==j)==i)
        for side in ('left','right'):
            before=(case[side+'_offset']+sum(v*(word >> i & 1) for i,v in enumerate(case[side+'_weights']))) % m
            after=(child[side+'_offset']+sum(v*(new >> i & 1) for i,v in enumerate(child[side+'_weights']))) % m
            if before!=after:raise AssertionError('affine decoder changed under required-chart restriction')
    return child
