"""Two exact Boolean readouts may jointly retire three or more decoder ports.

For D_l*z_l=a_l0+sum_i a_li*x_i, find decoder vectors W_l such
that C_i=sum_l a_li*W_l on a set of old columns. Replace all those
columns together by D_l*W_l. No denominator is inverted. Only a unit
2x2 numerator pivot is used; this is not an unrestricted chart search.
"""
from itertools import combinations
from math import gcd
import numpy as np
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def project_pair(parent,words,first,second):
    n,m=parent['variables'],parent['modulus']
    if not 3<=n<=18 or not 2<=m<=65536 or not 1<=len(words)<=16384:
        raise ValueError('explicit small two-readout coordinate profile required')
    if any(type(w)is not int or not 0<=w<1<<n for w in words):raise ValueError('original source zero words required')
    B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    forms=(first,second);nums=[];D=[];truth=[]
    for form in forms:
        raw=form['numerator'];den=form['denominator']
        if (len(raw)!=n+1 or any(type(a)is not int for a in raw)or sum(map(abs,raw))>=2**40
                or type(den)is not int or not 1<=den<2**40):
            raise ValueError('bounded literal numerator form required')
        values=raw[0]+B@np.asarray(raw[1:],dtype=np.int64)
        if np.any((values!=0)&(values!=den)):raise ValueError('readout is not Boolean on the complete original care')
        nums.append(np.asarray([v%m for v in raw],dtype=np.int64));D.append(den);truth.append(values//den)
    a,b=nums;columns=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)%m
    offsets=np.asarray([parent['left_offset'],parent['right_offset']],dtype=np.int64)%m
    decoded=(offsets+B@columns)%m
    pivots=np.asarray(list(combinations(range(n),2)),dtype=np.int64);i,j=pivots.T
    determinant=(a[i+1]*b[j+1]-a[j+1]*b[i+1])%m
    units=np.asarray([gcd(int(v),m)==1 for v in determinant],dtype=bool)
    if not np.any(units):return []
    i,j=i[units],j[units];inverse=np.asarray([pow(int(v),-1,m)for v in determinant[units]],dtype=np.int64)
    W0=((b[j+1,None]*columns[i]-b[i+1,None]*columns[j])*inverse[:,None])%m
    W1=((a[i+1,None]*columns[j]-a[j+1,None]*columns[i])*inverse[:,None])%m
    residual=(columns[None,:,:]-a[None,1:,None]*W0[:,None,:]-b[None,1:,None]*W1[:,None,:])%m
    retired=np.all(residual==0,axis=2);eligible=np.flatnonzero(retired.sum(axis=1)>=3)
    seen_maps=set();seen_charts=set();result=[]
    for at in eligible:
        map_key=tuple(map(int,(*W0[at],*W1[at])))
        if map_key in seen_maps:continue
        seen_maps.add(map_key);keep=~retired[at]
        new_columns=np.vstack((residual[at,keep],(D[0]%m)*W0[at]%m,(D[1]%m)*W1[at]%m))
        new_offsets=(offsets-a[0]*W0[at]-b[0]*W1[at])%m
        new_bits=np.column_stack((B[:,keep],*truth));nonzero=np.any(new_columns!=0,axis=1)
        new_columns=new_columns[nonzero];new_bits=new_bits[:,nonzero]
        if not len(new_columns)or len(new_columns)>=n:continue
        if np.any((new_offsets+new_bits@new_columns)%m!=decoded):
            raise ValueError('collective Boolean projection changed a source decoded pair')
        mapped=sorted({sum(int(v)<<k for k,v in enumerate(row))for row in new_bits})
        L,R=new_columns.T.tolist();lo,ro=map(int,new_offsets)
        key=(lo,ro,tuple(L),tuple(R),tuple(mapped))
        if key in seen_charts:continue
        seen_charts.add(key)
        result.append(dict(modulus=m,source_variables=n,source_fingerprint=inverse_leaf_fingerprint(parent),
            proposed_variables=len(new_columns),removed_columns=np.flatnonzero(retired[at]).tolist(),
            readout_forms=[dict(numerator=list(f['numerator']),denominator=f['denominator'])for f in forms],
            unit_pivot=[int(i[at]),int(j[at])],readout_decoder_rows=[W0[at].tolist(),W1[at].tolist()],
            left_offset=lo,right_offset=ro,left_weights=L,right_weights=R,mapped_source_zero_words=mapped,
            denominator_inversion_used=False,separator_constructed=False,quadraticity_NOT_assumed=True,
            construction_type='two_Boolean_numerator_collective_decoder_projection'))
    return result
