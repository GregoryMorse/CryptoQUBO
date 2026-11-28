#!/usr/bin/env python3
"""Feasibility-certified radix splits, then bounded coefficient polishing.

Replace a weight w by two copies of w/2 mod an odd modulus. Map the old bit
to the first copy and add (first-second)^2. The old nonnegative separator
remains valid: unequal copies pay >=1, equal copies decode the old relation.
Hence feasibility is constructive before any coefficient objective. We then
optimize a fixed inherited semantic chart; failure is NOT radix infeasibility.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.polish_streaming_fixed_leaf import atomic_json,features,side_residues,thresholds,score
from scripts.promote_streaming_leaf import verified_streaming_entry


def split_seed(modulus,entry,split):
    old_left,old_right=tuple(entry[2]),tuple(entry[3])
    old_width=len(old_left)+len(old_right)
    if (modulus % 2==0 or not 3<=modulus<=43 or entry[7] or
        old_width+len(split)>12 or len(split) not in (1,2) or len(set(split))!=len(split)
        or any(not 0<=i<old_width for i in split)):
        raise ValueError('finite odd-modulus one/two radix-port split required')
    split=set(split);positions=[];pairs=[];left=[];right=[]
    index=0
    for old_index,weight in enumerate((*old_left,*old_right)):
        basis=left if old_index<len(old_left) else right
        positions.append(index)
        if old_index in split:
            half=weight*pow(2,-1,modulus) % modulus
            basis.extend((half,half));pairs.append((index,index+1));index+=2
        else:
            basis.append(weight);index+=1
    constant,linear,old_pairs=_zero_auxiliary_terms(entry[6],old_width)
    new_linear=[0]*index
    for i,value in enumerate(linear):
        new_linear[positions[i]]=value
    new_pairs={(positions[i],positions[j]):value for (i,j),value in old_pairs.items()}
    for a,b in pairs:
        new_linear[a]+=1;new_linear[b]+=1;new_pairs[a,b]=new_pairs.get((a,b),0)-2
    q=tuple(_zero_auxiliary_vector(constant,new_linear,new_pairs))
    selected={}
    x=side_residues(old_left,modulus);y=side_residues(old_right,modulus)
    for left_word,right_word,_aux in entry[5]:
        semantic=int(x[left_word]),int(y[right_word])
        old_word=int(left_word) | (int(right_word)<<len(old_left))
        word=sum(((old_word>>i)&1)<<new for i,new in enumerate(positions))
        for a,b in pairs:
            word|=((word>>a)&1)<<b
        if semantic not in selected or (word.bit_count(),word)<(selected[semantic].bit_count(),selected[semantic]):
            selected[semantic]=word
    return dict(status='sat',mode='product',modulus=modulus,target=1,left_basis=left,right_basis=right,
        coefficients=q,auxiliary_bits=0,selected_words=sorted(selected.values()),
        split_parent_ports=sorted(split),copy_pairs=pairs,parent_positions=positions,
        constructive_feasibility_before_coefficient_polish=True)


def probe(modulus,entry,split,seconds=20,cap=2):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    seed=split_seed(modulus,entry,split)
    _key,_entry,source_audit=verified_streaming_entry(seed)
    left,right=seed['left_basis'],seed['right_basis'];width=len(left)+len(right)
    words=np.arange(1<<width,dtype=np.uint64)
    _bits,matrix=features(words,width)
    x=side_residues(left,modulus);y=side_residues(right,modulus)
    required=thresholds(words,x,y,len(left),modulus,1)
    zero=matrix[seed['selected_words']]
    report=dict(format='cryptoqubo.parent-weight-split-probe.v1',status='unknown',modulus=modulus,
        target=1,left_basis=left,right_basis=right,auxiliary_bits=0,existing_variables=width,
        certificates=[],split_parent_ports=sorted(split),seed_score=score(seed['coefficients']),
        seed_independently_integer_audited=True,constructive_feasibility_before_coefficient_polish=True,
        scope='one inherited complete semantic chart at a coverage-preserving split; not global radix infeasibility',
        uniform_recurrence_proved=False)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.start()
        with gp.Model(env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=1
            model.Params.Method=1;model.Params.TimeLimit=min(5,max(.01,deadline-time.monotonic()))
            q=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
            maximum=model.addVar(lb=0)
            model.addConstr(q<=maximum);model.addConstr(q>=-maximum)
            model.addMConstr(matrix,q,gp.GRB.GREATER_EQUAL,required.astype(float))
            model.addMConstr(zero,q,gp.GRB.EQUAL,np.zeros(len(zero)))
            model.setObjective(maximum,gp.GRB.MINIMIZE);model.optimize()
            report['lp_solver_status']=int(model.Status)
            if model.Status==gp.GRB.INFEASIBLE:
                raise AssertionError('feasibility-certified split was excluded by its own LP')
            if model.SolCount:
                report['continuous_coefficients']=q.X.tolist()
                report['continuous_norm']=float(maximum.X)
            if model.SolCount and maximum.X<=cap+1e-7 and time.monotonic()<deadline:
                continuous=q.X.copy()
                q.VType=gp.GRB.INTEGER;q.LB=-cap;q.UB=cap
                maximum.VType=gp.GRB.INTEGER;maximum.UB=cap
                q.Start=np.rint(continuous);maximum.Start=cap
                model.Params.MIPFocus=1;model.Params.SolutionLimit=1
                model.Params.TimeLimit=max(.01,deadline-time.monotonic())
                model.optimize();report['integer_solver_status']=int(model.Status)
                if model.SolCount:
                    candidate=dict(seed,coefficients=tuple(map(int,np.rint(q.X))))
                    verified_streaming_entry(candidate)
                    candidate.update(max_abs_coefficient=score(candidate['coefficients'])[0],
                        nonzero_coefficients=score(candidate['coefficients'])[1],
                        coefficient_l1=score(candidate['coefficients'])[2])
                    report['certificates'].append(candidate);report['status']='sat'
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modulus',type=int,default=23)
    parser.add_argument('--split',type=int,nargs='+',action='append',required=True,
                        help='one inherited chart; repeat for alternative charts at the same decoder geometry')
    parser.add_argument('--max-seconds',type=float,default=20)
    parser.add_argument('--cap',type=int,default=2)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not 1<=args.cap<=8 or not 1<=args.max_seconds<=30:
        parser.error('bounded cap1..8 and seconds1..30 required')
    entry=load_modular_cache()[args.modulus,1,False]
    deadline=time.monotonic()+args.max_seconds
    records=[];certificates=[]
    for split in args.split:
        remaining=deadline-time.monotonic()
        if remaining<=0:
            break
        result=probe(args.modulus,entry,split,remaining,args.cap)
        records.append(result);certificates.extend(result['certificates'])
        if certificates:
            break
    result=dict(format='cryptoqubo.compact-square-probe.v1',modulus=args.modulus,target=1,
                mode='product',status='sat' if certificates else 'unknown',certificates=certificates,
                records=records,exhaustive=False,global_radix_infeasibility_claimed=False,
                constructive_feasibility_before_coefficient_polish=True)
    atomic_json(args.output,result)
    if certificates:
        atomic_json(args.output.with_suffix('.certificate.json'),certificates[0])


if __name__=='__main__':
    main()
