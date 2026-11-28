#!/usr/bin/env python3
"""Exact field relabeling of the new three-output cell, before more solves.

The five original inputs form the left operand. All three cell outputs have
nonzero right radix weights. Raw input columns needed on the right receive
genuine copy-linked ports only AFTER label feasibility. Enumerating five left
labels (one normalized) and solving all eight right columns simultaneously is
smaller than separately searching every operand partition. Negative results
are scoped to this exact zero geometry and five-input-left architecture.
"""
from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY_MIXED_DIGIT_PRODUCT_CELL,ternary_mixed_digit_product_outputs
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.enumerate_centered_decoder_labels import transformed_rref
from scripts.probe_affine_product_state_lift import complement_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,score
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def source_words():
    outputs=ternary_mixed_digit_product_outputs()
    words=[]
    for bits in itertools.product((0,1),repeat=5):
        all_bits=(*bits,*outputs[bits])
        words.append(sum(v<<i for i,v in enumerate(all_bits)))
    words=sorted(words)
    if {word^255 for word in words}!=set(words):raise AssertionError('antipodal zero closure required')
    return words


def compile_labels(prime,left,right):
    """Reify raw columns shared by both affine decoders, not hidden auxiliaries."""
    copied=tuple(i for i,value in enumerate(right[:5]) if value)
    n=8+len(copied);mapping=(*range(5),*(5+len(copied)+i for i in range(3)))
    constant,old_linear,old_pairs=_zero_auxiliary_terms(TERNARY_MIXED_DIGIT_PRODUCT_CELL,8)
    linear=[0]*n;pairs={}
    for i,value in enumerate(old_linear):linear[mapping[i]]+=value
    for (i,j),value in old_pairs.items():pairs[tuple(sorted((mapping[i],mapping[j])))]=value
    for i,raw in enumerate(copied):
        duplicate=5+i;linear[raw]+=1;linear[duplicate]+=1;pairs[raw,duplicate]=-2
    q=tuple(_zero_auxiliary_vector(constant,linear,pairs))
    rb=tuple([*[int(right[i]) for i in copied],*map(int,right[5:])])
    left=tuple(map(int,left));lo=-sum(left)*pow(2,-1,prime)%prime;ro=-sum(rb)*pow(2,-1,prime)%prime
    best=None
    for source_word in source_words():
        raw_bits=tuple(source_word>>i&1 for i in range(5))
        bits=(*raw_bits,*[raw_bits[i] for i in copied],*[source_word>>i&1 for i in range(5,8)])
        mask=sum(v<<i for i,v in enumerate(bits));new_q=complement_coefficients(q,n,mask)
        new_l=tuple(w*(1-2*b)%prime for w,b in zip(left,bits[:5]))
        new_r=tuple(w*(1-2*b)%prime for w,b in zip(rb,bits[5:]))
        row=dict(status='sat',mode='product',modulus=prime,target=1,existing_variables=n,variables=n,
            auxiliary_bits=0,left_basis=new_l,right_basis=new_r,
            left_offset=(lo+sum(w*b for w,b in zip(left,bits[:5])))%prime,
            right_offset=(ro+sum(w*b for w,b in zip(rb,bits[5:])))%prime,
            coefficients=new_q,max_abs_coefficient=max(map(abs,new_q)),
            source='fixed-three-output-ternary-cell:exact-field-labels',
            copied_raw_input_columns=copied,global_variable_optimality_proved=False)
        if best is None or score(new_q)<score(best['coefficients']):best=row
    best['verification']=verify_affine_leaf(best)
    return best


def probe(prime,seconds=20,batch=8192):
    if prime not in (7,11,13,17,19,23,29,31):raise ValueError('small prime/cardinality guard required')
    if not 0<seconds<=60:raise ValueError('finite budget required')
    started=time.monotonic();zeros=source_words()
    bits=((np.asarray(zeros,dtype=np.int64)[:,None]>>np.arange(8))&1)
    half=bits[np.asarray(zeros)<128];signed=2*half-1
    left_matrix=signed[:,:5];right_matrix=signed
    reduced,transform,pivots=transformed_rref(right_matrix,prime)
    free=[i for i in range(8) if i not in pivots]
    if len(free)>2:raise ValueError('exact right nullspace guard exceeded')
    units=set(range(1,prime));classes={min(u,prime-u) for u in units}
    coverage_mask=sum(1<<v for v in classes)
    inverse=np.array([0,*[pow(i,-1,prime) for i in range(1,prime)]],dtype=np.int64)
    total=(prime-1)**4
    report=dict(format='cryptoqubo.ternary-cell-prime-labels.v1',modulus=prime,status='unknown_time_limit',
        scope='fixed32-zero three-output cell; five-input-left decoder; nonzero left and all three output weights',
        mandatory_centering_from_antipodal_full_unit_coverage=True,normalized_left_candidates=total,
        tested_left_candidates=0,unit_coverage_survivors=0,right_consistency_survivors=0,
        right_rank=len(pivots),right_nullity=len(free),solver_used=False,certificates=[],uniform_recurrence_proved=False)
    best=None
    for start in range(0,total,batch):
        if time.monotonic()-started>seconds:break
        numbers=np.arange(start,min(start+batch,total),dtype=np.int64);quotient=numbers.copy()
        labels=np.ones((len(numbers),5),dtype=np.int64)
        for column in range(1,5):labels[:,column]=quotient%(prime-1)+1;quotient//=prime-1
        x=labels@left_matrix.T%prime;absolute=np.minimum(x,prime-x)
        masks=np.bitwise_or.reduce(np.left_shift(np.int64(1),absolute),axis=1)
        usable=(masks==coverage_mask)
        report['tested_left_candidates']+=len(numbers);report['unit_coverage_survivors']+=int(usable.sum())
        if not np.any(usable):continue
        rhs=4*inverse[x[usable]]%prime;transformed=rhs@transform.T%prime
        consistent=np.all(transformed[:,len(pivots):]==0,axis=1)
        report['right_consistency_survivors']+=int(consistent.sum())
        for lw,solution in zip(labels[usable][consistent],transformed[consistent]):
            for free_values in itertools.product(range(prime),repeat=len(free)):
                rw=np.zeros(8,dtype=np.int64)
                for i,value in zip(free,free_values):rw[i]=value
                for row,pivot in enumerate(pivots):
                    rw[pivot]=(int(solution[row])-sum(int(reduced[row,i])*int(rw[i]) for i in free))%prime
                if np.any(rw[5:]==0):continue
                if np.any((left_matrix@lw)*(right_matrix@rw)%prime!=4%prime):
                    raise AssertionError('exact inverse label equation failed')
                width=8+int(np.count_nonzero(rw[:5]));rank=(width,tuple(lw),tuple(rw))
                if best is None or rank<best[0]:best=(rank,lw.copy(),rw.copy())
        # One compact SAT already changes the next experiment; do not spend
        # the entire budget polishing every equivalent left scaling/decoder.
        if best is not None:
            _,lw,rw=best;certificate=compile_labels(prime,lw,rw)
            report.update(status='sat',certificates=[certificate],seconds=time.monotonic()-started)
            return report
    if report['tested_left_candidates']==total:report['status']='exact_no_labels_in_fixed_cell_architecture'
    report['seconds']=time.monotonic()-started
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--prime',type=int,required=True)
    parser.add_argument('--seconds',type=float,default=20);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();result=probe(args.prime,args.seconds)
    atomic_json(args.output,result);print({key:result[key] for key in ('modulus','status','seconds','tested_left_candidates')})
