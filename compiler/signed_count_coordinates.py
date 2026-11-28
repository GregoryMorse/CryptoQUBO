"""Reuse joint-column count quotients, with signed and bounded count charts.

Arithmetic only: no QUBO energy is inherited. Bounded count digits sum to
the maximum count. A source-literal tie resolves the even middle count so
the code can commute with full Boolean complementation.
"""
import hashlib
import json
from compiler.decoder_count_quotient import quotient as binary_quotient,project_word


def count_basis(maximum,mode):
    if type(maximum)is not int or not 1<=maximum<=20 or mode not in('binary','bounded_paired'):
        raise ValueError('explicit small count code required')
    b=maximum.bit_length()
    if mode=='binary':return tuple(1<<i for i in range(b))
    return tuple(sorted([*(1<<i for i in range(b-1)),maximum-((1<<(b-1))-1)]))


def encode_count(value,maximum,mode,anchor=0,phase=0):
    basis=count_basis(maximum,mode);mask=(1<<len(basis))-1
    if type(value)is not int or not 0<=value<=maximum or anchor not in(0,1)or phase not in(0,1):
        raise ValueError('literal bounded count and Boolean anchor required')
    if mode=='binary':return value
    low=min(value,maximum-value)
    code=min(w for w in range(1<<len(basis))if sum(v*(w>>i&1)for i,v in enumerate(basis))==low)
    if value>maximum-value or(value*2==maximum and(anchor^phase)):code^=mask
    if sum(v*(code>>i&1)for i,v in enumerate(basis))!=value:raise ValueError('bounded count code arithmetic failed')
    return code


def groups(chart):
    m=chart['modulus'];out={}
    for i,(a,b)in enumerate(zip(chart['left_weights'],chart['right_weights'])):
        column=(a%m,b%m);key=min(column,((-a)%m,(-b)%m))
        if key!=(0,0):out.setdefault(key,[]).append(i)
    return [axes for axes in out.values()if len(axes)>=2]


def project(chart,axes,*,mode='binary',phase=0):
    n,m=chart['variables'],chart['modulus'];axes=sorted(axes)
    if(not 2<=n<=20 or chart.get('arithmetic_only_NOT_a_QUBO')is not True or'coefficients'in chart
            or len(axes)<2 or len(set(axes))!=len(axes)or any(type(i)is not int or not 0<=i<n for i in axes)):
        raise ValueError('explicit arithmetic-only repeated-column group required')
    columns=[(chart['left_weights'][i]%m,chart['right_weights'][i]%m)for i in axes]
    W=min(columns[0],tuple(-v%m for v in columns[0]));flips=[]
    for col in columns:
        if col==W:flips.append(0)
        elif tuple(-v%m for v in col)==W:flips.append(1)
        else:raise ValueError('joint columns are not equal up to sign')
    gauge=dict(chart)
    for side in('left','right'):
        weights=list(chart[side+'_weights']);off=chart[side+'_offset']
        for i,flip in zip(axes,flips):
            if flip:off+=weights[i];weights[i]=(-weights[i])%m
        gauge[side+'_offset']=off%m;gauge[side+'_weights']=weights
    reduced,mapping=binary_quotient(gauge,n,[axes]);kept=mapping['kept_axes'];basis=count_basis(len(axes),mode)
    for side,v in zip(('left','right'),W):reduced[side+'_weights']=[gauge[side+'_weights'][i]for i in kept]+[v*w%m for w in basis]
    keep=[i for i,(a,b)in enumerate(zip(reduced['left_weights'],reduced['right_weights']))if a or b]
    if not keep or len(keep)>=n:return None
    mask=sum(f<<i for i,f in zip(axes,flips));mapped=[]
    for word in chart['mapped_source_zero_words']:
        gauged=word^mask
        if mode=='binary':new=project_word(gauged,mapping)
        else:
            total=sum(gauged>>i&1 for i in axes)
            code=encode_count(total,len(axes),mode,(gauged>>axes[0])&1,phase)
            new=sum((gauged>>old&1)<<i for i,old in enumerate(kept))|(code<<len(kept))
        packed=sum((new>>old&1)<<i for i,old in enumerate(keep));mapped.append(packed)
        before=[(chart[s+'_offset']+sum(v*(word>>i&1)for i,v in enumerate(chart[s+'_weights'])))%m for s in('left','right')]
        after=[(reduced[s+'_offset']+sum(reduced[s+'_weights'][old]*(new>>old&1)for old in keep))%m for s in('left','right')]
        if before!=after:raise ValueError('signed count chart changed an original decoded pair')
    fields=('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights','mapped_source_zero_words')
    identity={k:chart[k]for k in fields};identity['format']='cryptoqubo.arithmetic-coordinate-chart.v1'
    return dict(modulus=m,source_variables=n,proposed_variables=len(keep),source_is_arithmetic_only=True,
        source_arithmetic_fingerprint=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        original_axes=axes,signed_literal_flips=flips,count_code_mode=mode,count_code_phase=phase,count_basis=list(basis),
        left_offset=reduced['left_offset'],right_offset=reduced['right_offset'],
        left_weights=[reduced['left_weights'][i]for i in keep],right_weights=[reduced['right_weights'][i]for i in keep],
        mapped_source_zero_words=sorted(set(mapped)),dropped_zero_decoder_columns=[i for i in range(len(kept)+len(basis))if i not in keep],
        complement_equivariant_count_code=mode=='bounded_paired'or sum(basis)==len(axes),
        construction_type='signed_joint_column_count_arithmetic_projection',separator_constructed=False,quadraticity_NOT_assumed=True)
