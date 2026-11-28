#!/usr/bin/env python3
"""Exact, batched affine decoder labelability for an antipodal zero geometry.

Complete unit coverage forces decoder centring at23 and25. Normalize one right
weight to1, enumerate its remaining NONZERO field weights, prune missing
absolute unit classes, and solve the left labels by exact GF23 elimination.
No SMT, LP or coefficient optimization is needed. Each SAT leaf is audited
on the full8192-state source cube before reporting. Exhaustion is scoped to
this fixed zero geometry and coordinate partition, never all QUBOs/radices.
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
from scripts.probe_auxiliary_radix_relabel import combined_vector
from scripts.probe_free_affine_decoder_labels import partition
from scripts.polish_streaming_fixed_leaf import atomic_json,features,score
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_terms,_zero_auxiliary_vector


def transformed_rref(matrix,prime=23):
    matrix=np.asarray(matrix,dtype=np.int64)%prime
    rows,width=matrix.shape; reduced=matrix.copy(); transform=np.eye(rows,dtype=np.int64)
    pivots=[]; rank=0
    for column in range(width):
        found=next((i for i in range(rank,rows) if math.gcd(int(reduced[i,column]),prime)==1),None)
        if found is None:continue
        reduced[[rank,found]]=reduced[[found,rank]];transform[[rank,found]]=transform[[found,rank]]
        inverse=pow(int(reduced[rank,column]),-1,prime)
        reduced[rank]=reduced[rank]*inverse%prime;transform[rank]=transform[rank]*inverse%prime
        for i in range(rows):
            if i!=rank and reduced[i,column]:
                multiplier=int(reduced[i,column])
                reduced[i]=(reduced[i]-multiplier*reduced[rank])%prime
                transform[i]=(transform[i]-multiplier*transform[rank])%prime
        pivots.append(column);rank+=1
        if rank==rows:break
    if np.any((transform@matrix-reduced)%prime):raise AssertionError('exact row-transform identity failed')
    return reduced,transform,pivots


def probe(case,seconds=30,batch=8192,modulus=23,left_indices=None):
    if modulus not in (23,25):raise ValueError('only verified23/25 centering reductions are supported')
    p=modulus;unit_values=[a for a in range(1,p) if math.gcd(a,p)==1]
    # For25, unlike a general ring, the unit roots1,2,3 have pairwise unit
    # differences. Their invertible Vandermonde forces the same A=B=0 as
    # the field root-count proof at23. No unsupported prime-power lift.
    started=time.monotonic()
    if left_indices is None:
        left,right=partition(case)
    else:
        left=tuple(sorted(left_indices))
        if len(left) not in (6,7,8) or len(set(left))!=len(left) or not set(left)<=set(range(13)):
            raise ValueError('a distinct6/7/8-coordinate subset of the source13 ports is required')
        right=tuple(i for i in range(13) if i not in left)
    entry=load_modular_cache(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_compact_bounded.json')[23,1,False]
    q=combined_vector(entry); bits,matrix=features(np.arange(8192,dtype=np.uint64),13)
    energies=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energies<0):raise AssertionError('source has negative energy')
    zero_words=np.flatnonzero(energies==0);zero_set=set(map(int,zero_words))
    if {word^8191 for word in zero_set}!=zero_set:raise ValueError('antipodal closure required')
    half=bits[zero_words[zero_words<4096]]
    signed=2*half.astype(np.int64)-1
    a=signed[:,left]%p; b=signed[:,right]%p
    reduced,transform,pivots=transformed_rref(a,p)
    if p==25 and len(pivots)!=len(left):
        raise ValueError('ring search requires full invertible-pivot column rank; torsion is not ignored')
    free=[i for i in range(len(left)) if i not in pivots]
    if len(free)>2:raise ValueError('left nullity guard2 exceeded')
    total=(p-1)**(len(right)-1)
    inverses=np.array([pow(i,-1,p) if math.gcd(i,p)==1 else 0 for i in range(p)],dtype=np.int64)
    coverage_mask=sum(1 << a for a in {min(a,p-a) for a in unit_values})
    half_inverse=pow(2,-1,p)
    report=dict(format='cryptoqubo.exact-centered-decoder-enumeration.v1',case=case,
        modulus=p,target=1,status='unknown_time_limit',total_normalized_right_candidates=total,
        tested_right_candidates=0,unit_coverage_survivors=0,left_consistency_survivors=0,
        left_rank=len(pivots),left_nullity=len(free),left_indices=left,right_indices=right,
        physical_variables=13,source_complete_zero_states=len(zero_words),
        source_coefficient_score=score(q),solver_used=False,coefficient_search_used=False,
        all_radix_weights_required_nonzero=True,centering_from_antipodal_prime_unit_coverage=True,
        scope=f'fixed13-variable polynomial and partition; nonzero modulo{p} decoder weights with first right weight a unit, normalized to1',
        uniform_recurrence_proved=False,exact_arithmetic=True,affine_unit_candidates=[])
    finished=True
    for start in range(0,total,batch):
        if time.monotonic()-started>seconds:finished=False;break
        numbers=np.arange(start,min(start+batch,total),dtype=np.int64)
        weights=np.ones((len(numbers),len(right)),dtype=np.int64)
        quotient=numbers.copy()
        for i in range(1,len(right)):
            weights[:,i]=quotient%(p-1)+1;quotient//=p-1
        y=weights@b.T%p
        absolute=np.minimum(y,p-y)
        masks=np.bitwise_or.reduce(np.left_shift(np.int64(1),absolute),axis=1)
        usable=(masks==coverage_mask)
        report['tested_right_candidates']+=len(numbers)
        report['unit_coverage_survivors']+=int(usable.sum())
        if not np.any(usable):continue
        ys=y[usable];rhs=4*inverses[ys]%p
        transformed=rhs@transform.T%p
        consistent=np.all(transformed[:,len(pivots):]==0,axis=1)
        report['left_consistency_survivors']+=int(consistent.sum())
        for rw,solution in zip(weights[usable][consistent],transformed[consistent]):
            for free_values in itertools.product(range(1,p),repeat=len(free)):
                lw=np.zeros(len(left),dtype=np.int64)
                for index,value in zip(free,free_values):lw[index]=value
                for row,pivot in enumerate(pivots):
                    lw[pivot]=(int(solution[row])-sum(int(reduced[row,j])*int(lw[j]) for j in free))%p
                if np.any(lw==0):continue
                lo=-int(lw.sum())*half_inverse%p;ro=-int(rw.sum())*half_inverse%p
                xall=(lo+bits[:,left]@lw)%p;yall=(ro+bits[:,right]@rw)%p
                if np.any(energies<(xall*yall%p!=1).astype(int)):
                    raise AssertionError('full-cube relabeled QUBO validity failed')
                if set(zip(map(int,xall[zero_words]),map(int,yall[zero_words])))!={(a,pow(a,-1,p)) for a in unit_values}:
                    raise AssertionError('relabeling lost a unit inverse pair')
                full_interfaces=True
                for basis,offset in ((lw,lo),(rw,ro)):
                    residues={offset}
                    for value in basis:residues|={(r+int(value))%p for r in tuple(residues)}
                    full_interfaces&=residues==set(range(p))
                permutation=(*left,*right);reverse={old:new for new,old in enumerate(permutation)}
                constant,linear,pairs=_zero_auxiliary_terms(q,13)
                reordered=tuple(_zero_auxiliary_vector(constant,[linear[i] for i in permutation],
                    {tuple(sorted((reverse[a],reverse[b]))):value for (a,b),value in pairs.items()}))
                leaf=dict(status='sat',mode='product',modulus=p,target=1,left_basis=lw.tolist(),right_basis=rw.tolist(),
                    left_offset=lo,right_offset=ro,coefficients=reordered,existing_variables=13,auxiliary_bits=0,
                    max_abs_coefficient=max(map(abs,reordered)),full_residue_interfaces_verified=bool(full_interfaces),
                    whole_cube_integer_verified=True,complete_semantic_coverage=True,
                    selected_words=[sum(int(bits[word,i])<<j for j,i in enumerate(permutation)) for word in zero_words])
                report['affine_unit_candidates'].append(leaf)
                if full_interfaces:
                    report['status']='sat';report['certificate']=leaf;report['seconds']=time.monotonic()-started
                    return report
                if len(report['affine_unit_candidates'])>=8:
                    report['status']='verified_unit_only_affine_labels';report['seconds']=time.monotonic()-started
                    return report
    if finished:
        report['status']='verified_unit_only_affine_labels' if report['affine_unit_candidates'] else 'exact_no_labels_in_fixed_partition'
        report['exhausted_nonzero_coefficient_space']=True
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=('left','right','swap'),default='swap')
    parser.add_argument('--left-indices',type=int,nargs='+',help='explicit finite source-port partition; right is its complement')
    parser.add_argument('--seconds',type=float,default=30)
    parser.add_argument('--modulus',type=int,choices=(23,25),default=23)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not 0<args.seconds<=120:parser.error('finite budget required')
    atomic_json(args.output,probe(args.case,args.seconds,modulus=args.modulus,left_indices=args.left_indices))


if __name__=='__main__':main()
