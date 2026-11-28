"""Finite exact REAL-affine Boolean readouts and two-port projections.

All Boolean values on an invertible affine row minor are enumerated. The
remaining original rows are tested with exact integers: C*b is either0orD,
not merely in an interval. Coefficients may be rational. This differs from
an integer-root/character census. Projection changes ONLY coordinates;
existence of a quadratic separator is deliberately not assumed.
"""
from itertools import combinations
from math import gcd
from functools import reduce
import hashlib
import json
import numpy as np
from compiler.integer_count_range import _prepare_affine
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint


def enumerate_forms(B,*,batch=2048,maximum_roots=8192):
    return _enumerate_forms(B,batch=batch,maximum_roots=maximum_roots,maximum_variables=18)


def enumerate_wide_forms(B,*,batch=2048,maximum_roots=8192):
    """Explicit20-port MINOR census; the legacy18-port guard is unchanged."""
    return _enumerate_forms(B,batch=batch,maximum_roots=maximum_roots,maximum_variables=20)


def _enumerate_forms(B,*,batch,maximum_roots,maximum_variables):
    B=np.asarray(B,dtype=np.int64)
    if (maximum_variables not in(18,20)or B.ndim!=2 or not 1<=len(B)<=16384 or not 1<=B.shape[1]<=maximum_variables
            or np.any((B!=0)&(B!=1)) or not 64<=batch<=4096 or not 1<=maximum_roots<=8192):
        raise ValueError('explicit small real-affine Boolean census profile required')
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));p=_prepare_affine(A)
    N,D,C=(p[k] for k in ('numerator','denominator','C'));d=A.shape[1]
    if p['minor_rows'][0]!=0:raise ValueError('first care row must be first minor row for complement normalization')
    order=np.argsort(-np.abs(C).sum(axis=1),kind='stable')
    forms=[];tested=0;rejected=0;complete=True
    for start in range(0,1 << (d-1),batch):
        raw=np.arange(start,min(start+batch,1 << (d-1)),dtype=np.uint64)
        b=np.column_stack((np.zeros(len(raw),dtype=np.int64),
            ((raw[:,None] >> np.arange(d-1,dtype=np.uint64))&1).astype(np.int64)))
        tested+=len(raw);initial=len(b)
        for at in range(0,len(order),128):
            values=b@C[order[at:at+128]].T
            b=b[np.all((values==0)|(values==D),axis=1)]
            if not len(b):break
        rejected+=initial-len(b)
        for bits in b:
            numerator=N@bits;divisor=reduce(gcd,(abs(int(v)) for v in numerator),D)
            denominator=D//divisor;f=tuple(int(v)//divisor for v in numerator)
            truth=A@np.asarray(f,dtype=np.int64)
            if np.any((truth!=0)&(truth!=denominator)) or truth[0]:
                raise ValueError('recovered real-affine Boolean readout failed complete original care')
            forms.append(dict(numerator=f,denominator=denominator))
            if len(forms)>=maximum_roots:complete=False;break
        if not complete:break
    if complete and tested!=1 << (d-1):raise ValueError('full minor Boolean cube was not enumerated')
    return dict(complete=complete,forms=forms,minor_rows=p['minor_rows'],inverse_denominator=D,
        inverse_integer_numerator=N.tolist(),native_variables=B.shape[1],complete_care_rows=len(B),
        minor_value_vectors_tested=tested,rejected_by_exact_original_care=rejected,
        rational_noninteger_forms=sum(f['denominator']!=1 for f in forms),
        integer_forms=sum(f['denominator']==1 for f in forms),
        coefficient_cap_used=False,complement_normalization='value0onFIRSToriginalcarerow',
        scope='ALLreal-affineBooleanfunctionsonTHISfull-rankcare,uptocomplement,IFcomplete. '
              'NOTallnonlinearcoordinatesorallQUBOencodings.')


def project(parent,words,form):
    """Use one Boolean affine readout to replace TWO collinear decoder ports."""
    n,m=parent['variables'],parent['modulus'];nums=form['numerator'];D=form['denominator']
    if (not 2<=n<=18 or len(nums)!=n+1 or type(D) is not int or D<=0
            or any(type(v) is not int for v in nums) or gcd(D,m)!=1):
        raise ValueError('small rational readout with UNIT denominator required')
    if any(type(w) is not int or not 0<=w<1 << n for w in words):raise ValueError('literal source zero words required')
    B=((np.asarray(words,dtype=np.uint64)[:,None] >> np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    values=nums[0]+B@np.asarray(nums[1:],dtype=np.int64)
    if np.any((values!=0)&(values!=D)):raise ValueError('projection wire is not exactly Boolean on every source zero')
    z=values//D;inverse=pow(D,-1,m);coeff=np.asarray([(int(v)*inverse)%m for v in nums],dtype=np.int64)
    columns=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)%m
    offsets=np.asarray([parent['left_offset'],parent['right_offset']],dtype=np.int64)%m
    decoded=(offsets+B@columns)%m;result=[];seen=set()
    support=[j for j in range(n) if coeff[j+1]]
    for j,k in combinations(support,2):
        if gcd(int(coeff[j+1]),m)!=1:continue
        W=(columns[j]*pow(int(coeff[j+1]),-1,m))%m
        if not np.array_equal((W*coeff[k+1])%m,columns[k]):continue
        retained=[i for i in range(n) if i not in (j,k)]
        new_columns=np.vstack(((columns[retained]-coeff[np.asarray(retained)+1,None]*W)%m,W))
        new_offsets=(offsets-coeff[0]*W)%m;new_bits=np.column_stack((B[:,retained],z))
        keep=np.any(new_columns!=0,axis=1);new_columns=new_columns[keep];new_bits=new_bits[:,keep]
        if not len(new_columns) or len(new_columns)>=n:continue
        if np.any((new_offsets+new_bits@new_columns)%m!=decoded):
            raise ValueError('rational two-port projection changed an original decoded pair')
        mapped=sorted({sum(int(v) << i for i,v in enumerate(row)) for row in new_bits})
        L,R=new_columns.T.tolist();lo,ro=map(int,new_offsets)
        key=(lo,ro,tuple(L),tuple(R),tuple(mapped))
        if key in seen:continue
        seen.add(key)
        result.append(dict(modulus=m,source_variables=n,source_fingerprint=inverse_leaf_fingerprint(parent),
            proposed_variables=len(new_columns),removed_pair=[j,k],root_numerator=list(nums),root_denominator=D,
            left_offset=lo,right_offset=ro,left_weights=L,right_weights=R,mapped_source_zero_words=mapped,
            dropped_zero_decoder_columns=np.flatnonzero(~keep).tolist(),separator_constructed=False,
            quadraticity_NOT_assumed=True,construction_type='rational_Boolean_wire_two_decoder_port_projection'))
    return result


def project_numerator(parent,words,form):
    """Project D*z=a0+sum(ai*xi) without dividing D modulo the modulus.

    If two old decoder columns equal W*aj and W*ak, substitute their
    numerator contributions together. The new z column is D*W. This remains
    exact when D is a nonunit (notably an even denominator modulo2**r).
    We still require the pivot numerator to be a unit; no unrestricted
    modular-congruence or large-source search is silently introduced.
    """
    return _project_numerator(parent,words,form,maximum_variables=18,allow_arithmetic_source=False)


def project_wide_numerator(parent,words,form):
    """Explicit20-port arithmetic lineage; intermediate charts are NOT QUBOs."""
    return _project_numerator(parent,words,form,maximum_variables=20,allow_arithmetic_source=True)


def _project_numerator(parent,words,form,*,maximum_variables,allow_arithmetic_source):
    n,m=parent['variables'],parent['modulus'];nums=form['numerator'];D=form['denominator']
    if (maximum_variables not in(18,20)or not 2<=n<=maximum_variables or not 2<=m<=65536 or len(nums)!=n+1 or type(D)is not int
            or not 1<=D<2**40 or any(type(v)is not int for v in nums)
            or sum(map(abs,nums))>=2**40 or not 1<=len(words)<=16384):
        raise ValueError('explicit bounded numerator-projection profile required')
    if any(type(w)is not int or not 0<=w<1<<n for w in words):
        raise ValueError('literal source zero words required')
    if 'coefficients'in parent:
        if parent.get('arithmetic_only_NOT_a_QUBO'):raise ValueError('arithmetic-only sources cannot carry fake QUBO coefficients')
        identity=dict(source_fingerprint=inverse_leaf_fingerprint(parent),source_is_arithmetic_only=False)
    elif allow_arithmetic_source and parent.get('arithmetic_only_NOT_a_QUBO')is True:
        if sorted(words)!=sorted(parent['mapped_source_zero_words']):
            raise ValueError('intermediate arithmetic care must bind every mapped source pair')
        fields=('modulus','target','variables','auxiliary_bits','left_offset','right_offset',
                'left_weights','right_weights','mapped_source_zero_words')
        material={k:parent[k]for k in fields};material['format']='cryptoqubo.arithmetic-coordinate-chart.v1'
        identity=dict(source_arithmetic_fingerprint=hashlib.sha256(json.dumps(material,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
                      source_is_arithmetic_only=True)
    else:raise ValueError('verified polynomial source or explicit arithmetic-only lineage required')
    B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    values=nums[0]+B@np.asarray(nums[1:],dtype=np.int64)
    if np.any((values!=0)&(values!=D)):
        raise ValueError('numerator wire is not exactly Boolean on every source zero')
    z=values//D;coeff=np.asarray([v%m for v in nums],dtype=np.int64)
    columns=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)%m
    offsets=np.asarray([parent['left_offset'],parent['right_offset']],dtype=np.int64)%m
    decoded=(offsets+B@columns)%m;result=[];seen=set()
    for j,k in combinations([i for i in range(n)if coeff[i+1]],2):
        pivot=j if gcd(int(coeff[j+1]),m)==1 else k
        if gcd(int(coeff[pivot+1]),m)!=1:continue
        other=k if pivot==j else j
        W=columns[pivot]*pow(int(coeff[pivot+1]),-1,m)%m
        if not np.array_equal(W*coeff[other+1]%m,columns[other]):continue
        retained=[i for i in range(n)if i not in(j,k)]
        new_columns=np.vstack(((columns[retained]-coeff[np.asarray(retained)+1,None]*W)%m,(D%m)*W%m))
        new_offsets=(offsets-coeff[0]*W)%m;new_bits=np.column_stack((B[:,retained],z))
        keep=np.any(new_columns!=0,axis=1);new_columns=new_columns[keep];new_bits=new_bits[:,keep]
        if not len(new_columns)or len(new_columns)>=n:continue
        if np.any((new_offsets+new_bits@new_columns)%m!=decoded):
            raise ValueError('numerator projection changed an original decoded pair')
        mapped=sorted({sum(int(v)<<i for i,v in enumerate(row))for row in new_bits})
        L,R=new_columns.T.tolist();lo,ro=map(int,new_offsets)
        key=(lo,ro,tuple(L),tuple(R),tuple(mapped))
        if key in seen:continue
        seen.add(key)
        result.append(dict(modulus=m,source_variables=n,**identity,
            proposed_variables=len(new_columns),removed_pair=[j,k],root_numerator=list(nums),root_denominator=D,
            denominator_is_unit=gcd(D,m)==1,denominator_inversion_used=False,
            left_offset=lo,right_offset=ro,left_weights=L,right_weights=R,mapped_source_zero_words=mapped,
            dropped_zero_decoder_columns=np.flatnonzero(~keep).tolist(),separator_constructed=False,
            quadraticity_NOT_assumed=True,construction_type='Boolean_numerator_two_decoder_port_projection'))
    return result
