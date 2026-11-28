#!/usr/bin/env python3
"""Relabel a finite quadratic zero geometry modulo p**2 by exact Hensel lifting.

First enumerate normalized right labels modulo p, with zeros ALLOWED because
a nonzero p**2 radix weight can be divisible by p. Solve left labels over GF(p).
Then lifting X*Y=1 is LINEAR in the high radix digits. All accepted formulas
are independently checked on the complete source Boolean cube. Negatives are
only about this fixed centered geometry and first-right-unit normalization.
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
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.enumerate_centered_decoder_labels import transformed_rref
from scripts.polish_streaming_fixed_leaf import atomic_json,features,score,side_residues
from scripts.probe_affine_product_state_lift import complement_coefficients


def affine_solutions(matrix,rhs,prime,maximum_nullity=4):
    """Enumerate the exact small GF(p) affine solution space, including zeros."""
    reduced,transform,pivots=transformed_rref(matrix,prime)
    transformed=transform@np.asarray(rhs,dtype=np.int64)%prime
    if np.any(transformed[len(pivots):]):return
    free=[i for i in range(matrix.shape[1]) if i not in pivots]
    if len(free)>maximum_nullity:raise ValueError('finite nullity guard exceeded')
    for values in itertools.product(range(prime),repeat=len(free)):
        solution=np.zeros(matrix.shape[1],dtype=np.int64)
        for i,v in zip(free,values):solution[i]=v
        for row,pivot in enumerate(pivots):
            solution[pivot]=(int(transformed[row])-sum(int(reduced[row,i])*int(solution[i]) for i in free))%prime
        if np.any((matrix@solution-np.asarray(rhs))%prime):raise AssertionError('field solution identity failed')
        yield solution


def zero_offset_gauge(record):
    """Enumerate only zero-decoding bit gauges; never remove offsets silently."""
    m=record['modulus'];L=record['left_basis'];R=record['right_basis'];n=len(L)+len(R)
    lw=np.flatnonzero((side_residues(L,m)+record['left_offset'])%m==0)
    rw=np.flatnonzero((side_residues(R,m)+record['right_offset'])%m==0)
    best=None
    for a in lw:
        for b in rw:
            mask=int(a)|(int(b)<<len(L))
            q=complement_coefficients(record['coefficients'],n,mask)
            left=[(-v if mask>>i&1 else v)%m for i,v in enumerate(L)]
            right=[(-v if mask>>(i+len(L))&1 else v)%m for i,v in enumerate(R)]
            if any(set(map(int,side_residues(side,m)))!=set(range(m)) for side in (left,right)):continue
            candidate=dict(record,left_offset=0,right_offset=0,left_basis=left,right_basis=right,
                           coefficients=q,source_complement_mask=mask,max_abs_coefficient=max(map(abs,q)))
            rank=score(q)
            if best is None or rank<score(best['coefficients']):best=candidate
    return best


def hensel_lifts(a,b,low_left,low_right,prime,exponent,deadline):
    """Keep every small affine high-digit branch; never lift only one vertex."""
    u=a@low_left;v=b@low_right
    matrix=np.concatenate((a*v[:,None],b[:,1:]*u[:,None]),axis=1)%prime
    def extend(left,right,power):
        if time.monotonic()>deadline:raise TimeoutError('Hensel branch budget')
        if power==prime**exponent:
            yield left,right;return
        u=a@left;v=b@right
        if np.any((4-u*v)%power):raise AssertionError('partial Hensel identity failed')
        rhs=(4-u*v)//power%prime
        for delta in affine_solutions(matrix,rhs,prime):
            updated_left=left+power*delta[:len(left)]
            updated_right=right+power*np.concatenate(([0],delta[len(left):]))
            yield from extend(updated_left,updated_right,power*prime)
    yield from extend(low_left,low_right,prime)


def probe(source_modulus=43,prime=7,left_indices=None,seconds=15,batch=4096,exponent=2):
    if prime not in (3,5,7,11) or not 0<seconds<=60:raise ValueError('finite prime/budget guard required')
    if exponent not in (2,3):raise ValueError('finite lift depth guard2/3 required')
    started=time.monotonic();m=prime**exponent
    entry=load_modular_cache(ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json')[source_modulus,1,False]
    if entry[7]:raise ValueError('source must have zero auxiliaries')
    q=tuple(entry[6]);n=entry[0]+entry[1]
    if not 4<=n<=16:raise ValueError('whole-cube source audit capped at16 ports')
    left=tuple(range(entry[0])) if left_indices is None else tuple(sorted(left_indices))
    if len(left)!=len(set(left)) or not set(left)<=set(range(n)):raise ValueError('invalid source partition')
    right=tuple(i for i in range(n) if i not in left)
    if not left or not 2<=len(right)<=8:raise ValueError('finite side width required')
    bits,matrix=features(np.arange(1<<n,dtype=np.uint64),n)
    energies=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energies<0):raise ValueError('source negative energy')
    zeros=np.flatnonzero(energies==0);zero_set=set(map(int,zeros))
    if {w^((1<<n)-1) for w in zero_set}!=zero_set:raise ValueError('antipodal zero geometry required')
    report=dict(format='cryptoqubo.centered-prime-square-labels.v1',source_modulus=source_modulus,
        modulus=m,prime=prime,exponent=exponent,target=1,physical_variables=n,status='unknown_time_limit',source_zero_count=len(zeros),
        left_indices=left,right_indices=right,source_score=score(q),coefficient_solver_used=False,
        normalized_right_candidates=prime**(len(right)-1),tested_right_candidates=0,
        unit_class_survivors=0,low_left_solutions=0,high_lift_solutions=0,guarded_lift_spaces=0,
        scope='fixed polynomial/centered partition; first right weight is a unit normalized to1',
        mandatory_centering_proved=prime>=5,uniform_recurrence_proved=False)
    if len(zeros)<prime**(exponent-1)*(prime-1):
        report.update(status='insufficient_zero_cardinality',seconds=time.monotonic()-started);return report
    half=bits[zeros[zeros<(1<<(n-1))]].astype(np.int64);signed=2*half-1
    a=signed[:,left];b=signed[:,right]
    reduced,transform,pivots=transformed_rref(a,prime)
    free=[i for i in range(len(left)) if i not in pivots]
    if len(free)>2:
        report.update(status='left_nullity_guard',seconds=time.monotonic()-started);return report
    inverses=np.array([0,*[pow(i,-1,prime) for i in range(1,prime)]],dtype=np.int64)
    total=report['normalized_right_candidates'];complete=True
    for start in range(0,total,batch):
        if time.monotonic()-started>seconds:complete=False;break
        numbers=np.arange(start,min(start+batch,total),dtype=np.int64);quotient=numbers.copy()
        low_right=np.ones((len(numbers),len(right)),dtype=np.int64)
        for i in range(1,len(right)):
            low_right[:,i]=quotient%prime;quotient//=prime
        ys=low_right@b.T%prime;absolute=np.minimum(ys,prime-ys)
        usable=np.all(ys!=0,axis=1)
        # Full p**2 coverage gives at least p representatives in each +/-
        # unit class modulo p. This is a necessary filter, not a heuristic.
        for value in range(1,(prime+1)//2):usable&=np.sum(absolute==value,axis=1)>=prime**(exponent-1)
        report['tested_right_candidates']+=len(numbers);report['unit_class_survivors']+=int(usable.sum())
        if not np.any(usable):continue
        rhs=4*inverses[ys[usable]]%prime
        transformed=rhs@transform.T%prime
        consistent=np.all(transformed[:,len(pivots):]==0,axis=1)
        for rw,solution in zip(low_right[usable][consistent],transformed[consistent]):
            for values in itertools.product(range(prime),repeat=len(free)):
                lw=np.zeros(len(left),dtype=np.int64)
                for i,v in zip(free,values):lw[i]=v
                for row,pivot in enumerate(pivots):lw[pivot]=(int(solution[row])-sum(int(reduced[row,i])*int(lw[i]) for i in free))%prime
                report['low_left_solutions']+=1
                u=a@lw;v=b@rw
                if np.any((4-u*v)%prime):raise AssertionError('low product identity failed')
                try:
                    lifts=hensel_lifts(a,b,lw,rw,prime,exponent,started+seconds)
                    for new_l,new_r in lifts:
                        report['high_lift_solutions']+=1
                        if np.any(new_l==0) or np.any(new_r==0):continue
                        lo=-int(new_l.sum())*pow(2,-1,m)%m;ro=-int(new_r.sum())*pow(2,-1,m)%m
                        x=(lo+bits[:,left]@new_l)%m;y=(ro+bits[:,right]@new_r)%m
                        if np.any(energies<(x*y%m!=1).astype(np.int64)):
                            raise AssertionError('Hensel candidate failed whole-cube audit')
                        expected={(i,pow(i,-1,m)) for i in range(m) if math.gcd(i,m)==1}
                        if set(zip(map(int,x[zeros]),map(int,y[zeros])))!=expected:continue
                        order=(*left,*right);rev={old:new for new,old in enumerate(order)}
                        c,linear,pairs=_zero_auxiliary_terms(q,n)
                        reordered=_zero_auxiliary_vector(c,[linear[i] for i in order],
                            {tuple(sorted((rev[i],rev[j]))):value for (i,j),value in pairs.items()})
                        leaf=dict(status='sat',mode='product',modulus=m,target=1,left_basis=new_l.tolist(),
                            right_basis=new_r.tolist(),left_offset=lo,right_offset=ro,coefficients=reordered,
                            auxiliary_bits=0,existing_variables=n,max_abs_coefficient=max(map(abs,reordered)),
                            covered_semantics=len(expected),whole_cube_integer_verified=True,
                            full_residue_interfaces_verified=all(set(map(int,(side_residues(basis,m)+offset)%m))==set(range(m))
                                for basis,offset in ((new_l,lo),(new_r,ro))))
                        report.update(status='sat',certificate=leaf,zero_offset_certificate=zero_offset_gauge(leaf),
                                      seconds=time.monotonic()-started);return report
                except ValueError as error:
                    if 'nullity guard' not in str(error):raise
                    report['guarded_lift_spaces']+=1
                except TimeoutError:
                    report['seconds']=time.monotonic()-started;return report
    if complete:report['status']='exact_no_labels_in_fixed_partition' if not report['guarded_lift_spaces'] else 'unknown_lift_nullity_guard'
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-modulus',type=int,default=43)
    parser.add_argument('--prime',type=int,default=7)
    parser.add_argument('--exponent',type=int,choices=(2,3),default=2)
    parser.add_argument('--left-indices',nargs='+',type=int)
    parser.add_argument('--seconds',type=float,default=15)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    atomic_json(args.output,probe(args.source_modulus,args.prime,args.left_indices,args.seconds,exponent=args.exponent))


if __name__=='__main__':main()
