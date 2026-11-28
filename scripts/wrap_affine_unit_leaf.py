#!/usr/bin/env python3
"""Convert a compact affine unit leaf into a full zero-offset radix leaf.

For affine x=a+L.z and y=b+R.w, add radix ports A,B with weights a,b.
Use E_new=E_old+1-A*B. Its zeros force A=B=1, hence preserve the original
decoder exactly. The two new variables are radix ports, NOT auxiliary states.
This is an interface adapter, not an all-width compact inverse construction.

Before certification, independently enumerate the old cube with a sparse
integer oracle, prove the four A/B restriction identities coefficientwise,
and check both new radix interfaces cover every residue. Those checks prove
the entire larger cube without redundantly enumerating its four copies.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import atomic_json,side_residues,score


def exact_sparse_affine_audit(record,*,maximum_width=20,chunk=65536):
    """Full integer cube audit without a dense word-by-feature matrix."""
    p,k=record['modulus'],record.get('target',1)
    left,right=tuple(record['left_basis']),tuple(record['right_basis'])
    width=len(left)+len(right)
    lo,ro=record.get('left_offset',0),record.get('right_offset',0)
    q=tuple(record['coefficients'])
    if (record.get('auxiliary_bits',0) or record.get('mode','product')!='product'
        or not maximum_width in (20,24) or not 1 <= width <= maximum_width
        or not 2 <= p <= 1024 or math.gcd(k,p)!=1
        or any(int(v)!=v for v in (p,k,lo,ro,*left,*right,*q))
        or any(not 0 < w < p for w in (*left,*right))
        or len(q)!=width*(width+1)//2+1 or max(map(abs,q),default=0)>10000
        or not 1 <= chunk <= 262144):
        raise ValueError('finite safe exact aux-free affine unit audit required')
    x=(side_residues(left,p)+lo) % p
    y=(side_residues(right,p)+ro) % p
    units={a for a in range(p) if math.gcd(a,p)==1}
    if not units <= set(map(int,x)) or not units <= set(map(int,y)):
        raise ValueError('affine interfaces omit unit residues')
    constant,linear,pairs=_zero_auxiliary_terms(q,width)
    linear=[(i,v) for i,v in enumerate(linear) if v]
    pairs=[(i,j,v) for (i,j),v in pairs.items() if v]
    covered=set();zeros=[];invalid_gap=None
    for start in range(0,1 << width,chunk):
        words=np.arange(start,min(start+chunk,1 << width),dtype=np.uint64)
        bits=[((words >> i) & 1).astype(np.int8) for i in range(width)]
        energy=np.full(len(words),constant,dtype=np.int64)
        for i,v in linear:
            energy+=np.multiply(bits[i],v,dtype=np.int64)
        for i,j,v in pairs:
            energy+=v*np.multiply(bits[i],bits[j],dtype=np.int64)
        a=x[(words & ((1 << len(left))-1)).astype(np.int64)]
        b=y[(words >> len(left)).astype(np.int64)]
        valid=(a*b % p==k % p)
        if np.any(energy < 0) or np.any(energy[~valid] < 1):
            raise ValueError('source affine leaf failed exhaustive integer energy audit')
        invalid=energy[~valid]
        if len(invalid):
            gap=int(invalid.min())
            invalid_gap=gap if invalid_gap is None else min(invalid_gap,gap)
        for index in np.flatnonzero(energy==0):
            zeros.append(int(words[index]));covered.add((int(a[index]),int(b[index])))
        if len(zeros)>200000:
            raise ValueError('raw zero list exceeds the explicit compact-certificate guard')
    expected={(a,k*pow(a,-1,p) % p) for a in units}
    if covered!=expected:
        raise ValueError('source affine leaf failed complete semantic zero coverage')
    return dict(status='verified',assignments=1 << width,covered_semantics=len(covered),
                minimum_invalid_energy=invalid_gap,all_zero_words=zeros,
                complete_feature_matrix_allocated=False,exact_integer_arithmetic=True)


def restriction_vectors(new_q,left_width,old_width):
    """Independently restrict the new polynomial at all four added-port words."""
    width=old_width+2
    c,linear,pairs=_zero_auxiliary_terms(new_q,width)
    port_a,port_b=0,left_width+1
    originals=[i for i in range(width) if i not in (port_a,port_b)]
    original_map={i:j for j,i in enumerate(originals)}
    restrictions={}
    for a,b in ((0,0),(0,1),(1,0),(1,1)):
        fixed={port_a:a,port_b:b}
        constant=c+sum(linear[i]*v for i,v in fixed.items())
        output_linear=[linear[i] for i in originals]
        output_pairs={}
        for (i,j),v in pairs.items():
            if i in fixed and j in fixed:
                constant+=v*fixed[i]*fixed[j]
            elif i in fixed:
                output_linear[original_map[j]]+=v*fixed[i]
            elif j in fixed:
                output_linear[original_map[i]]+=v*fixed[j]
            else:
                output_pairs[original_map[i],original_map[j]]=v
        restrictions[a,b]=tuple(_zero_auxiliary_vector(constant,output_linear,output_pairs))
    return restrictions


def wrapped_coefficients(record):
    old_width=len(record['left_basis'])+len(record['right_basis'])
    left_width=len(record['left_basis']);width=old_width+2
    c,linear,pairs=_zero_auxiliary_terms(record['coefficients'],old_width)
    positions=[i+1 if i<left_width else i+2 for i in range(old_width)]
    new_linear=[0]*width
    for i,v in enumerate(linear):
        new_linear[positions[i]]=v
    new_pairs={(positions[i],positions[j]):v for (i,j),v in pairs.items()}
    new_pairs[0,left_width+1]=-1
    result=tuple(_zero_auxiliary_vector(c+1,new_linear,new_pairs))
    for (a,b),restriction in restriction_vectors(result,left_width,old_width).items():
        expected=(*record['coefficients'][:-1],record['coefficients'][-1]+1-a*b)
        if restriction!=expected:
            raise AssertionError('added-port polynomial identity failed exact restriction audit')
    return result


def compile_wrapped_affine_leaf(record,*,maximum_source_width=20,independent_source_oracle=False):
    started=time.monotonic()
    source_audit=exact_sparse_affine_audit(record,maximum_width=maximum_source_width)
    if independent_source_oracle:
        from scripts.verify_affine_streaming_leaf import verify_affine_leaf
        independent=verify_affine_leaf(dict(record,status='sat'),maximum_width=maximum_source_width)
        if (independent['all_zero_words']!=source_audit['all_zero_words'] or
            independent['minimum_invalid_energy']!=source_audit['minimum_invalid_energy'] or
            independent['covered_semantics']!=source_audit['covered_semantics']):
            raise AssertionError('independent affine cube oracles disagree')
        source_audit['independent_existing_oracle_agrees']=True
    p,k=int(record['modulus']),int(record.get('target',1))
    lo,ro=int(record.get('left_offset',0)) % p,int(record.get('right_offset',0)) % p
    if not lo or not ro:
        raise ValueError('this two-port wrapper requires nonzero affine offsets')
    left=(lo,*map(int,record['left_basis']))
    right=(ro,*map(int,record['right_basis']))
    if set(map(int,side_residues(left,p)))!=set(range(p)) or set(map(int,side_residues(right,p)))!=set(range(p)):
        raise ValueError('wrapped interfaces must cover every residue, not only units')
    q=wrapped_coefficients(record)
    l=len(record['left_basis']);old_width=l+len(record['right_basis'])
    def map_word(word):
        return (1 | ((word & ((1 << l)-1)) << 1) | (1 << (l+1)) | ((word >> l) << (l+2)))
    zero_words=[map_word(w) for w in source_audit['all_zero_words']]
    values=score(q)
    return dict(status='sat',mode='product',modulus=p,target=k,left_basis=left,right_basis=right,
        left_offset=0,right_offset=0,auxiliary_bits=0,coefficients=q,
        existing_variables=old_width+2,max_abs_coefficient=values[0],nonzero_coefficients=values[1],
        coefficient_l1=values[2],max_abs_programmable_coefficient=max(map(abs,q[:-1]),default=0),
        verification=dict(status='verified',assignments=1 << (old_width+2),
            all_zero_words=zero_words,covered_semantics=source_audit['covered_semantics'],
            minimum_invalid_energy=1,source_cube_audit=source_audit,
            all_four_added_port_restrictions_coefficientwise_verified=True,
            full_residue_interfaces_independently_enumerated=True,
            compositional_integer_proof=True),
        construction='exact affine decoder ports with independent nonnegative 1-A*B penalty',
        source_left_offset=lo,source_right_offset=ro,source_basis_variables=old_width,
        extra_radix_variables=2,coefficient_solver_used=False,uniform_linear_recurrence_proved=False,
        seconds=time.monotonic()-started)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--modulus',type=int,required=True)
    parser.add_argument('--maximum-source-width',type=int,choices=(20,24),default=20)
    parser.add_argument('--independent-source-oracle',action='store_true')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    payload=json.loads(args.source.read_text())
    source=next(row for row in payload['entries'] if row['modulus']==args.modulus)
    result=compile_wrapped_affine_leaf(source,maximum_source_width=args.maximum_source_width,
                                     independent_source_oracle=args.independent_source_oracle)
    result['source']=args.source.as_posix()
    atomic_json(args.output,result)
    print(json.dumps({field:result[field] for field in ('status','modulus','existing_variables',
        'max_abs_coefficient','max_abs_programmable_coefficient','nonzero_coefficients','seconds')}))


if __name__=='__main__':
    main()
