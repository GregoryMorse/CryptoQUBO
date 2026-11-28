"""Discover signed count candidates from an exact common-pair cubic spectrum.

The spectrum proposes at most a few affine counts. Complete range,
integer-affine readout reuse,and GF2 carry replay decide every positive.
This is a finite solver-free heuristic compiler,NOT an all-width theorem.
"""
from itertools import combinations
from math import gcd
from functools import reduce
import numpy as np
from compiler.current_care_technology import pack
from compiler.integer_count_range import prepare
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan


def search(B,target,*,maximum_new_outputs=6,maximum_count_bits=6,aggregate_seeds=()):
    B=np.asarray(B,dtype=np.int64)
    if (B.ndim!=2 or not 1<=len(B)<=8192 or not 3<=B.shape[1]<=40
            or np.any((B!=0)&(B!=1)) or type(target)is not int or not 0<=target<1<<len(B)
            or not 0<=maximum_new_outputs<=6 or not 1<=maximum_count_bits<=6
            or len(aggregate_seeds)>16
            or any(len(f)!=B.shape[1] or any(type(v)is not int for v in f) or sum(map(abs,f))>=2**20 for f in aggregate_seeds)):
        raise ValueError('bounded exact signed-count discovery required')
    rows,n=B.shape;full=(1<<rows)-1;cols=list(map(pack,B.T));spectrum=[]
    for indices in combinations(range(n),3):
        value=target
        for i in indices:value^=cols[i]
        coefficient=rows-2*value.bit_count()
        if coefficient:spectrum.append((indices,coefficient))
    common=set(spectrum[0][0]) if spectrum else set()
    for indices,_ in spectrum:common.intersection_update(indices)
    report=dict(status='cubic_star_signed_count_NO_gain',nonzero_cubic_correlations=len(spectrum),
        common_coordinates=sorted(common),correlation_magnitudes=sorted({abs(c) for _,c in spectrum}),
        aggregates=[],point=None,solver_calls=0,uniform_linear_compiler_proved=False)
    work=[]
    for pair in combinations(sorted(common),2):
        raw=[0]*n
        for indices,coefficient in spectrum:
            other=[i for i in indices if i not in pair]
            if len(other)!=1:raise ValueError('not a genuine common-pair cubic spectrum')
            raw[other[0]]=coefficient
        divisor=reduce(gcd,map(abs,raw)) or 1
        variants={tuple(0 if not v else 1 if v>0 else -1 for v in raw),tuple(v//divisor for v in raw)}
        work.extend((pair,weights) for weights in sorted(variants))
    work.extend(((),tuple(f)) for f in aggregate_seeds)
    if not work:return report
    problem=prepare(B);A=problem['A'];D=problem['denominator'];cache={};best=None
    sample=np.asarray(sorted(set([*problem['minor_rows'],*range(0,rows,max(1,rows//128))])),dtype=int)
    def readout(values,column):
        if column in cache:return cache[column]
        numerator=problem['numerator']@values[problem['minor_rows']]
        form=None
        if not np.any(numerator%D):
            candidate=numerator//D
            if np.array_equal(A[sample]@candidate,values[sample]) and np.array_equal(A@candidate,values):
                form=list(map(int,candidate))
        cache[column]=form;return form
    seen_weights=set()
    for pair,weights in work:
        if weights not in seen_weights:
            seen_weights.add(weights)
            U=B@np.asarray(weights,dtype=np.int64);lo,hi=int(U.min()),int(U.max());spin=2*U-sum(weights)
            aggregate=dict(common_pair=list(pair),weights=list(weights),integer_range=[lo,hi],
                centered_spin_range=[int(spin.min()),int(spin.max())],
                histogram={str(int(v)):int(c) for v,c in zip(*np.unique(spin,return_counts=True))},
                offsets_tested=0)
            grouped={}
            for i,value in enumerate(U):
                key=(*[int(B[i,j]) for j in pair],int(value))
                grouped.setdefault(key,set()).add(target>>i&1)
            aggregate['anchor_and_count_groups']=len(grouped)
            aggregate['ambiguous_anchor_count_groups']=sum(len(v)>1 for v in grouped.values())
            for bits in range(1,maximum_count_bits+1):
                cap=(1<<(bits+1))-1;left,right=-lo,cap-hi
                if left>right:continue
                offsets=sorted(range(left,right+1),key=lambda c:abs(2*c+sum(weights)-cap))
                for offset in offsets:
                    aggregate['offsets_tested']+=1;R=U+offset;root=np.asarray([offset,*weights],dtype=np.int64)
                    fresh=[];reused=[]
                    for j in range(1,bits+1):
                        value=(R>>j)&1;column=pack(value);f=readout(value,column)
                        if f is None:fresh.append((1<<j,column))
                        else:
                            root-=(1<<j)*np.asarray(f,dtype=np.int64)
                            reused.append(dict(weight=1<<j,form=f))
                    if len(fresh)>maximum_new_outputs:continue
                    span=BinarySpan(tuple([full,*cols,*[col for _,col in fresh]]));rem,coordinate=span.reduce(target)
                    if rem:continue
                    phase=[coordinate>>i&1 for i in range(n+1)]
                    active=[coordinate>>(n+1+j)&1 for j in range(len(fresh))]
                    value=A@root;xor=0
                    for coefficient,col in zip(phase,[full,*cols]):
                        if coefficient:xor^=col
                    for mask,(weight,col) in zip(active,fresh):
                        digit=np.asarray([col>>i&1 for i in range(rows)],dtype=np.int64)
                        value-=weight*digit
                        if mask:xor^=col
                    if np.any((value!=0)&(value!=1)) or xor!=target:
                        raise ValueError('signed aggregate candidate lost exact root/carry identity')
                    subset_sums=sorted(sum(weight for j,(weight,_col) in enumerate(fresh) if word>>j&1)
                                       for word in range(1<<len(fresh)))
                    if any(b-a<2 for a,b in zip(subset_sums,subset_sums[1:])):
                        raise ValueError('binary subset output roots are not unique')
                    point=dict(count_form=list(map(int,root)),weights=[w for w,_ in fresh],output_mask=active,
                        phase=phase,physical_output_cost=len(fresh),count_bits_before_reuse=bits,
                        reused_integer_Boolean_readouts=reused,
                        all_complete_care_root_and_carry_values_verified=True,
                        unique_output_codes_by_disjoint_adjacent_intervals=True,
                        source_aggregate_weights=list(weights),source_count_offset=offset)
                    score=(len(fresh),max(map(abs,[*root,*[w for w,_ in fresh]])),sum(map(abs,root)),bits,offset)
                    if best is None or score<best:
                        best=score;report['point']=point
            report['aggregates'].append(aggregate)
    if report['point'] is not None:report['status']='exact_FULL_CARE_cubic_star_count_candidate'
    return report
