#!/usr/bin/env python3
"""Resynthesize the two old precision states JOINTLY with the new729 states.

Keep only the22-zero low trit-product prefix, not the64-zero243 correction
chart. Four new exposed ports replace its two precision ports and add two
new ones. The resulting729 leaf still has29 total affine ports, aux0.
This is a genuinely different architecture at the same compact budget.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from functools import lru_cache
import itertools
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import TERNARY_ALIAS_REUSE_CELL,ternary_alias_reuse_zero_bits
from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.search_ternary729_joint_lift_cell import LiftZeroMaster,search
from scripts.polish_streaming_fixed_leaf import atomic_json

# The old modulo9 decoder, without its two precision-port terms.
# Physical inputs a,b,c,d,e,f,g,h,i,Mt,Mu,Ztu; constant FIRST.
BASE_LABELS=(5,8,0,7,6,4,0,0,0,0,7,4,2)
OUTPUT_WEIGHTS=(3,3,9,9)


def inverse_correction(a,t,u,v,w):
    s=1-2*a
    return s*(11*t*u+3*u*u+6*t*v+18*t*w+18*u*v)-9*t-9*t*t*u


def lower_decoder_census():
    """Exhaust ALL GF3 affine decoders under the weaker ANY contract.

    Each singleton semantic group forces a linear equation, because every
    fresh output weight vanishes modulo3. Enumerate the exact nullspace,
    then test the remaining nonsingleton groups without requiring ALL aliases.
    """
    from scripts.census_ternary729_affine_context import solve_mod3
    _inputs,target,features,groups=prefix_table()
    singleton=[group[0] for group in groups if len(group)==1]
    result=solve_mod3(features[singleton],target[singleton])
    if result is None:
        raise AssertionError('known valid low decoder excluded by its own singleton fibers')
    particular,kernel=result
    if len(kernel)>8:
        raise ValueError('finite exact low-label enumeration guard')
    candidates=[];feasible=[]
    for coordinates in itertools.product(range(3),repeat=len(kernel)):
        labels=(particular+sum((value*vector for value,vector in zip(coordinates,kernel)),np.zeros(13,dtype=np.int64)))%3
        valid=(features@labels-target)%3==0
        missing=[i for i,group in enumerate(groups) if not np.any(valid[group])]
        row=dict(nullspace_coordinates=coordinates,labels=labels.tolist(),missing_semantic_groups=missing)
        candidates.append(row)
        if not missing:
            feasible.append(labels.tolist())
    return dict(format='cryptoqubo.ternary729-complete-lower-decoder.v1',status='exact_complete',
        scope='Fixed22-zero low-product prefix; ANY162 semantic groups; all four output weights divisible by3',
        original_GF3_label_space=3**13,forced_singleton_groups=len(singleton),
        singleton_particular=particular.tolist(),singleton_nullspace=[v.tolist() for v in kernel],
        singleton_kernel_dimension=len(kernel),candidate_lower_classes=candidates,
        feasible_lower_decoders=feasible,all_lower_labels_exhausted=True,
        no_global_leaf_or_coefficient_feasibility_claim=True)


@lru_cache(maxsize=1)
def prefix_table():
    rows=[]
    for old in ternary_alias_reuse_zero_bits():
        for f,g,h,i in itertools.product((0,1),repeat=4):
            rows.append((*old[:5],f,g,h,i,*old[5:]))
    inputs=np.asarray(rows,dtype=np.int64)
    a,b,c,d,e,f,g,h,i=inputs[:,:9].T
    t=b+c-1;u=d+e-1;v=f+g-1;w=h+i-1
    target=inverse_correction(a,t,u,v,w)%27
    features=np.column_stack((np.ones(len(inputs),dtype=np.int64),inputs))
    if np.any((features@np.asarray(BASE_LABELS)-target)%3):
        raise AssertionError('released precision decoder loses its exact low trit')
    grouped=defaultdict(list)
    for index,row in enumerate(inputs):
        aa,bb,cc,dd,ee,ff,gg,hh,ii=map(int,row[:9])
        grouped[aa,bb+cc-1,dd+ee-1,ff+gg-1,hh+ii-1].append(index)
    if len(inputs)!=352 or len(grouped)!=162:
        raise AssertionError('released precision prefix loses unit input coverage')
    return inputs,target,features,[grouped[k] for k in sorted(grouped)]


@lru_cache(maxsize=1)
def conditional_geometry():
    inputs,_target,_features,groups=prefix_table()
    codes=np.arange(16,dtype=np.int64)
    states=(codes[:,None]>>np.arange(4))&1
    bits=np.column_stack((np.repeat(inputs,16,axis=0),np.tile(states,(len(inputs),1))))
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(16),2)],np.ones(len(bits),dtype=np.int64)))
    return bits,matrix,groups


def decoder_table(labels,_outputs=4):
    if len(labels)!=13 or any(type(v) is not int or not 0<=v<27 for v in labels):
        raise ValueError('thirteen exact modulo27 labels required')
    bits,matrix,groups=conditional_geometry()
    _inputs,target,features,_groups=prefix_table()
    valid=(np.repeat(features@np.asarray(labels)-target,16)+bits[:,12:]@np.asarray(OUTPUT_WEIGHTS))%27==0
    semantic=[[16*i+code for i in group for code in range(16) if valid[16*i+code]] for group in groups]
    return bits,matrix,valid,semantic


def prefix_coefficients():
    n=16;nodes=(0,1,2,3,4,9,10,11)
    linear=[0]*n
    for node,value in zip(nodes,TERNARY_ALIAS_REUSE_CELL[:8]):
        linear[node]=value
    pairs={pair:value for pair,value in zip(itertools.combinations(nodes,2),TERNARY_ALIAS_REUSE_CELL[8:-1])}
    return tuple(_assemble_coefficients(n,0,linear,pairs,TERNARY_ALIAS_REUSE_CELL[-1]))


@lru_cache(maxsize=1)
def complete_geometry():
    words=np.arange(1<<16,dtype=np.int64);bits=(words[:,None]>>np.arange(16))&1
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(16),2)],np.ones(len(bits),dtype=np.int64)))
    energy=matrix@np.asarray(prefix_coefficients())
    if np.any(energy<0) or np.count_nonzero(energy==0)!=352*16:
        raise AssertionError('released parent-prefix whole cube failed exact audit')
    return bits,matrix,energy


def verify_and_extend(q,labels,_outputs=4):
    _bits,matrix,valid,groups=decoder_table(labels)
    if len(q)!=137 or any(type(v) is not int for v in q) or max(map(abs,q))>10**6:
        return None
    energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(not group or np.min(energy[group])!=0 for group in groups):
        return None
    bits,full,prefix=complete_geometry();extra=full@np.asarray(q,dtype=np.int64)
    outside=prefix>0
    weight=max(1,int(((1-extra[outside]+prefix[outside]-1)//prefix[outside]).max()))
    assembled=tuple(map(int,np.asarray(q)+weight*np.asarray(prefix_coefficients())))
    if max(map(abs,assembled))>10**10:
        raise AssertionError('extension exceeds safe integer arithmetic bound')
    combined=full@np.asarray(assembled,dtype=np.int64)
    a,b,c,d,e,f,g,h,i=bits[:,:9].T
    target=inverse_correction(a,b+c-1,d+e-1,f+g-1,h+i-1)
    decoded=labels[0]+bits[:,:12]@np.asarray(labels[1:])+bits[:,12:]@np.asarray(OUTPUT_WEIGHTS)
    fullvalid=(prefix==0)&((decoded-target)%27==0)
    if np.any(combined<0) or np.any(combined[~fullvalid]<1):
        raise AssertionError('released729 precision cell failed exact entire-cube separation')
    zeros=np.flatnonzero(combined==0)
    covered={(int(a[r]),int(b[r]+c[r]-1),int(d[r]+e[r]-1),int(f[r]+g[r]-1),int(h[r]+i[r]-1)) for r in zeros}
    if len(covered)!=162:
        raise AssertionError('released precision cell omits unit semantic fibers')
    return dict(status='sat',variables=16,raw_input_variables=9,reused_low_product_ports=3,
        new_exposed_ports=4,exposed_state_ports=7,hidden_auxiliaries=0,
        decoder_modulus=27,decoder_coefficients=tuple(labels)+OUTPUT_WEIGHTS,
        coefficients=assembled,conditional_coefficients=q,prefix_penalty_weight=weight,
        max_abs_coefficient=max(map(abs,assembled)),nonzero_coefficients=sum(v!=0 for v in assembled),
        coefficient_l1=sum(map(abs,assembled)),candidate_affine729_variables=29,
        verification=dict(assignments=65536,semantic_input_fibers=162,
            raw_zero_words=zeros.tolist(),minimum_invalid_energy=int(combined[~fullvalid].min()),
            exact_integer_cube_verified=True),uniform_linear_recurrence_proved=False)


class ReleasedPrecisionMaster(LiftZeroMaster):
    def __init__(self,outputs=4,seed_only=False,random_seed=0,release_middle=False):
        import z3
        if outputs!=4:
            raise ValueError('exactly four jointly resynthesized precision ports required')
        self.z3=z3;self.outputs=4
        self.solver=z3.SolverFor('QF_BV');self.solver.set(random_seed=random_seed)
        _bits,self.matrix,_groups=conditional_geometry()
        inputs,target,features,groups=prefix_table()
        choices=[z3.BitVec(f'precision_label_{j}',4 if release_middle else 2) for j in range(13)]
        for choice in choices:
            self.solver.add(z3.ULE(choice,8 if release_middle else 2))
        if seed_only:
            self.solver.add(*[choice==(base//3 if release_middle else 0) for choice,base in zip(choices,BASE_LABELS)])
        self.labels=[z3.BitVecVal(base%3,5)+3*z3.ZeroExt(1,choice) if release_middle
                     else z3.BitVecVal(base,5)+9*z3.ZeroExt(3,choice)
                     for base,choice in zip(BASE_LABELS,choices)]
        maxima=np.asarray(BASE_LABELS)%3+24 if release_middle else np.asarray(BASE_LABELS)+18
        self.maximum_addition=max(int(row@maxima)+26 for row in features)
        if self.maximum_addition>=512:
            raise AssertionError('nine-bit precision master could overflow')
        affine=[sum((z3.ZeroExt(4,label) for label,value in zip(self.labels,row) if value),z3.BitVecVal(0,9)) for row in features]
        self.zeros=[z3.Bool(f'zero_{r}') for r in range(len(self.matrix))]
        self.valid=[]
        for r in range(len(self.matrix)):
            i,code=divmod(r,16)
            bias=(sum(weight*(code>>j&1) for j,weight in enumerate(OUTPUT_WEIGHTS))-int(target[i]))%27
            valid=z3.URem(affine[i]+z3.BitVecVal(bias,9),z3.BitVecVal(27,9))==0
            self.valid.append(valid);self.solver.add(z3.Implies(self.zeros[r],valid))
        for group in groups:
            self.solver.add(z3.Or(*[self.zeros[16*i+code] for i in group for code in range(16)]))

    def check(self,seconds=3):
        self.solver.set(timeout=max(1,int(seconds*1000)))
        result=self.solver.check()
        if result!=self.z3.sat:
            return str(result),None,None
        model=self.solver.model()
        labels=tuple(model.eval(v,model_completion=True).as_long() for v in self.labels)
        selected=[r for r,v in enumerate(self.zeros) if self.z3.is_true(model.eval(v,model_completion=True))]
        _bits,_matrix,valid,groups=decoder_table(labels)
        if not np.all(valid[selected]) or any(not set(selected).intersection(group) for group in groups):
            raise AssertionError('released precision master failed exact ANY audit')
        return 'sat',labels,selected


def search_released(seconds=45,seed_only=False,random_seed=0,release_middle=False):
    architecture=dict(master=lambda outputs,seed,rng:ReleasedPrecisionMaster(outputs,seed,rng,release_middle),decoder_table=decoder_table,
        verify_and_extend=verify_and_extend,symmetry_maps=lambda _o:[],
        report_fields=dict(format='cryptoqubo.ternary729-released-precision.v1',
            scope='Fixed22-zero ANY low-product prefix; free v/w trits; four ports weighted3,3,9,9; labels preserve decoder modulo'+('3 and release middle/top trits' if release_middle else '9 and release top trits'),
            middle_affine_labels_released=release_middle,
            candidate_affine729_variables=29,previous_two_precision_states_frozen=False))
    return search(seconds,4,seed_only,False,256,None,random_seed,False,architecture)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=float,default=45)
    parser.add_argument('--seed-only',action='store_true')
    parser.add_argument('--release-middle',action='store_true')
    parser.add_argument('--lower-census-only',action='store_true')
    parser.add_argument('--random-seed',type=int,default=0)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result=lower_decoder_census() if args.lower_census_only else search_released(args.seconds,args.seed_only,args.random_seed,args.release_middle)
    if 'exact_master_smt2' in result:
        smt=args.output.with_suffix('.smt2');smt.parent.mkdir(parents=True,exist_ok=True)
        smt.write_text(result.pop('exact_master_smt2'),encoding='utf-8',newline='\n')
        result['smt2_file']=str(smt)
    atomic_json(args.output,result)
    print({key:result[key] for key in ('status','seconds') if key in result})
