"""Exact unit-pivot coordinate bases for arithmetic-only care charts.

No energy is substituted. Redundant ORIGINAL Boolean coordinates may be
retained to assist a new quadratic separator. Nonunit ring pivots fail
closed rather than silently treating a prime power as a field.
"""
import hashlib
import json
from math import gcd
from itertools import combinations
import numpy as np


def prepare(chart):
    n,m=chart['variables'],chart['modulus'];words=chart['mapped_source_zero_words']
    if not 1<=n<=20 or not 2<=m<=65536 or chart.get('arithmetic_only_NOT_a_QUBO')is not True or'coefficients'in chart:
        raise ValueError('explicit small arithmetic-only chart required')
    B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B))
    selected=[];basis=[];representations=[]
    for j in range(n+1):
        vector=A[:,j].copy()%m;comb=np.zeros(n+1,dtype=np.int64)
        for pivot,b,coeff in basis:
            factor=int(vector[pivot]);vector=(vector-factor*b)%m;comb=(comb+factor*coeff)%m
        if not np.any(vector):representations.append(comb);continue
        choices=[i for i,value in enumerate(vector)if gcd(int(value),m)==1]
        if not choices:raise ValueError('nonunit torsion residual NEEDS separate ring-module profile')
        pivot=choices[0];inverse=pow(int(vector[pivot]),-1,m)
        identity=np.zeros(n+1,dtype=np.int64);identity[j]=1
        coeff=(identity-comb)*inverse%m
        basis.append((pivot,vector*inverse%m,coeff));selected.append(j);representations.append(identity)
    if not selected or selected[0]!=0:raise ValueError('constant column must be in the unit basis')
    U=np.asarray(representations,dtype=np.int64).T[selected]
    if np.any((A[:,selected]@U-A)%m):raise ValueError('modular reconstruction failed the entire original care')
    fields=('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights','mapped_source_zero_words')
    material={k:chart[k]for k in fields};material['format']='cryptoqubo.arithmetic-coordinate-chart.v1'
    return dict(variables=n,modulus=m,basis_columns=selected,basis_variables=len(selected)-1,
        reconstruction_modulus=m,reconstruction_rows=U.tolist(),source_bits=B.tolist(),
        source_arithmetic_fingerprint=hashlib.sha256(json.dumps(material,sort_keys=True,separators=(',',':')).encode()).hexdigest(),
        every_source_coordinate_reconstructed_modulo_m=True,energy_identity_claimed=False)


def quotient(chart,prepared,added=()):
    n,m=chart['variables'],chart['modulus'];base=[j-1 for j in prepared['basis_columns'][1:]]
    extras=sorted(added)
    if len(set(extras))!=len(extras)or any(type(i)is not int or not 0<=i<n or i in base for i in extras):
        raise ValueError('distinct redundant original coordinates required')
    retained=[*base,*extras];removed=[i for i in range(n)if i not in retained]
    if len(retained)>=n:return None
    U=np.asarray(prepared['reconstruction_rows'],dtype=np.int64)
    C=np.asarray(list(zip(chart['left_weights'],chart['right_weights'])),dtype=np.int64)
    offsets=np.asarray([chart['left_offset'],chart['right_offset']],dtype=np.int64)
    new=C[retained].copy();off=(offsets+U[0,np.asarray(removed)+1]@C[removed])%m
    if removed:new[:len(base)]=(new[:len(base)]+U[1:,np.asarray(removed)+1]@C[removed])%m
    B=np.asarray(prepared['source_bits'],dtype=np.int64);bits=B[:,retained]
    keep=np.any(new%m!=0,axis=1);new=new[keep]%m;bits=bits[:,keep]
    if not len(new):return None
    if np.any((off+bits@new)%m!=(offsets+B@C)%m):raise ValueError('arithmetic basis quotient changed a source pair')
    mapped=sorted({sum(int(v)<<i for i,v in enumerate(row))for row in bits})
    L,R=new.T.tolist();lo,ro=map(int,off)
    return dict(modulus=m,source_variables=n,proposed_variables=len(new),source_is_arithmetic_only=True,
        source_arithmetic_fingerprint=prepared['source_arithmetic_fingerprint'],basis_columns=prepared['basis_columns'],
        retained_source_coordinates=retained,added_redundant_coordinates=extras,
        reconstruction_modulus=m,reconstruction_rows=prepared['reconstruction_rows'],
        left_offset=lo,right_offset=ro,left_weights=L,right_weights=R,mapped_source_zero_words=mapped,
        dropped_zero_decoder_columns=np.flatnonzero(~keep).tolist(),separator_constructed=False,
        quadraticity_NOT_assumed=True,energy_identity_claimed=False,
        construction_type='unit_pivot_modular_arithmetic_basis_with_redundant_original_ports')


def proposals(chart,*,maximum_variables=17,maximum=128):
    if not 1<=maximum_variables<=17 or not 1<=maximum<=256:raise ValueError('explicit finite final-profile portfolio required')
    prepared=prepare(chart);n=chart['variables'];base={j-1 for j in prepared['basis_columns'][1:]};other=[i for i in range(n)if i not in base]
    result=[];complete=True
    if len(base)>maximum_variables:return prepared,[],True
    for count in range(min(len(other),maximum_variables-len(base))+1):
        for extra in combinations(other,count):
            point=quotient(chart,prepared,extra)
            if point is not None and point['proposed_variables']<=maximum_variables:result.append(point)
            if len(result)>=maximum:complete=False;break
        if not complete:break
    return prepared,result,complete
