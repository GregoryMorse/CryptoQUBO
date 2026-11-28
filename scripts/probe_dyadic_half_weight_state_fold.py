#!/usr/bin/env python3
"""Collectively replace selected half-weight outputs by their parity.

Three targeted functional charts, not arbitrary radix enumeration. All
retained parents are existing majority gates; a coefficient-only LP checks
correct/flipped output rows first, then integer domain penalties repair
incorrect parent states. Full18/19-bit cell audits and2048 inverse pairs
are required before SAT. No artificial maxQ restriction or all-width claim.
"""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import _zero_auxiliary_vector,_zero_auxiliary_terms
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,RIGHT,folded_bits,PARENT_GATES
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json,score


def chart(group,raw_width=8,twist=()):
    if group not in ((9,11),(10,11),(9,10,11)):raise ValueError('finite targeted half-state group required')
    kept=tuple(i for i in range(12) if i not in group)
    words=np.arange(1<<raw_width,dtype=np.uint64)
    raw=((words[:,None]>>np.arange(raw_width,dtype=np.uint64))&1).astype(np.int64)
    old=np.asarray([folded_bits(tuple(row)) for row in raw])[:,8:]
    twist=tuple(sorted(twist))
    if len(set(twist))!=len(twist) or any(i<0 or i>=8+len(kept) for i in twist):
        raise ValueError('twist uses distinct retained local coordinates')
    retained=np.column_stack((raw[:,:8],old[:,kept]))
    output=(np.sum(old[:,group],axis=1)+np.sum(retained[:,twist],axis=1))%2
    bits=np.column_stack((raw[:,:8],old[:,kept],output));n=bits.shape[1]
    cellwords=(bits@np.asarray([1<<i for i in range(n)])).astype(np.uint64)
    _,zero=features(cellwords,n);_,flipped=features(cellwords^(1<<(n-1)),n)
    # No retained nonlinear F: the selected groups contain it. Remaining
    # states are genuine acyclic majority outputs and admit old penalties.
    gates=PARENT_GATES
    linear=[0]*n;pairs={};mapping={8+i:8+j for j,i in enumerate(kept)}
    for output_index,parent in enumerate(kept):
        nodes=tuple(i if i<8 else mapping[i] for i in gates[parent]);at=8+output_index
        linear[at]+=3
        for i,j in itertools.combinations(nodes,2):
            key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+1
        for i in nodes:
            key=tuple(sorted((i,at)));pairs[key]=pairs.get(key,0)-2
    domain=tuple(_zero_auxiliary_vector(0,linear,pairs))
    if np.any(zero@np.asarray(domain)) or np.any(flipped@np.asarray(domain)):
        raise AssertionError('parent-domain chart changed')
    left=list((*LEFT[:11],*(LEFT[11+i] for i in kept),2048))
    for i in twist:
        at=i if i<8 else 11+i-8
        left[at]=(left[at]+2048)%4096
        if not left[at]:raise ValueError('twist creates a hidden zero-weight coordinate')
    return dict(group=group,twist=twist,kept=kept,n=n,words=cellwords,zero=zero,flipped=flipped,domain=domain,left=tuple(left))


def repair_case(case,bare):
    n=case['n'];domain=case['domain'];correct=set(map(int,case['words']));weight=0;parent_zeros=[]
    for start in range(0,1<<n,16384):
        words=np.arange(start,min(start+16384,1<<n),dtype=np.uint64);_,matrix=features(words,n)
        energy=matrix@np.asarray(bare,dtype=np.int64);p=matrix@np.asarray(domain,dtype=np.int64)
        if np.any(p<0):raise AssertionError('negative parent energy')
        inside=p==0;parent_zeros.extend(map(int,words[inside]))
        if np.any(energy[inside]<0):raise AssertionError('wrong functional row completion')
        if np.any(~inside):weight=max(weight,int(np.max((p[~inside]-energy[~inside])//p[~inside])))
    expected=sorted([*correct,*(w^(1<<(n-1)) for w in correct)])
    if parent_zeros!=expected:raise AssertionError('functional parent zero chart incomplete')
    cell=tuple(a+weight*b for a,b in zip(bare,domain));actual=[];gap=None
    for start in range(0,1<<n,16384):
        words=np.arange(start,min(start+16384,1<<n),dtype=np.uint64);_,matrix=features(words,n)
        energy=matrix@np.asarray(cell,dtype=np.int64);valid=np.isin(words,np.asarray(sorted(correct),dtype=np.uint64))
        if np.any(energy[valid]) or np.any(energy[~valid]<1):raise AssertionError('complete cell proof failed')
        actual.extend(map(int,words[energy==0]));at=int(energy[~valid].min());gap=at if gap is None else min(gap,at)
    if actual!=sorted(correct):raise AssertionError('cell zero chart changed')
    l=len(case['left']);width=l+11;nodes=(*range(8),*range(11,l));linear=[0]*width;pairs={}
    c,local_linear,local_pairs=_zero_auxiliary_terms(cell,n)
    for i in range(11):linear[i]+=1;linear[l+i]+=1;pairs[i,l+i]=-2
    for i,v in enumerate(local_linear):linear[nodes[i]]+=v
    for (i,j),v in local_pairs.items():pairs[nodes[i],nodes[j]]=v
    q=tuple(_zero_auxiliary_vector(c,linear,pairs));full=chart(case['group'],11,case.get('twist',()))
    raw=((np.arange(2048,dtype=np.uint64)[:,None]>>np.arange(11,dtype=np.uint64))&1).astype(np.int64)
    bits=((full['words'][:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    global_bits=np.column_stack((raw,bits[:,8:],raw));global_words=global_bits@np.asarray([1<<i for i in range(width)],dtype=np.int64)
    _,matrix=features(global_words.astype(np.uint64),width)
    x=(1+global_bits[:,:l]@np.asarray(case['left']))%4096;y=(1+global_bits[:,l:]@np.asarray(RIGHT))%4096
    if np.any(matrix@np.asarray(q)) or np.any(x*y%4096!=1) or len(set(zip(map(int,x),map(int,y))))!=2048:
        raise AssertionError('collective parity decoder failed complete unit coverage')
    return dict(status='sat',modulus=4096,target=1,mode='product',variables=width,auxiliary_bits=0,
        left_offset=1,right_offset=1,left_basis=case['left'],right_basis=RIGHT,coefficients=q,
        cell_coefficients=cell,parent_domain_weight=weight,score=score(q),group=case['group'],twist=case.get('twist',()),
        verification=dict(complete_cell_assignments=1<<n,cell_zero_words=actual,cell_invalid_gap=gap,
            unit_pairs=2048,global_cube_proof='complete integer cell plus eleven nonnegative copy equalities'),
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def probe(output,seconds=60):
    import gurobipy as gp
    begin=time.monotonic();records=[]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for group in ((9,10,11),(9,11),(10,11)):
            case=chart(group);record=dict(group=group,cell_variables=case['n'],status='unknown')
            with gp.Model('collective_half_state_rows',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.TimeLimit=5
                model.Params.FeasibilityTol=1e-9;model.Params.SoftMemLimit=2
                coef=model.addMVar(case['zero'].shape[1],lb=-gp.GRB.INFINITY)
                model.addMConstr(case['zero'].astype(float),coef,gp.GRB.EQUAL,np.zeros(256))
                model.addMConstr(case['flipped'].astype(float),coef,gp.GRB.GREATER_EQUAL,np.ones(256))
                model.setObjective(0);model.optimize();record['numeric_status']=int(model.Status)
                if model.SolCount:
                    for candidate in common_denominator_candidates(coef.X,case['zero'],maximum=10000,denominator_limit=128):
                        if np.all(case['flipped']@np.asarray(candidate)>=1):
                            record.update(repair_case(case,candidate));break
            records.append(record)
            atomic_json(output,dict(format='cryptoqubo.dyadic-collective-half-state-probe.v1',records=records,
                seconds=time.monotonic()-begin,exhaustive_radix_search=False,public_catalog_mutated=False))
            if time.monotonic()-begin>=seconds:break
    return records


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=60);args=parser.parse_args()
    print([(r['group'],r['status'],r.get('score')) for r in probe(args.output,args.seconds)])
