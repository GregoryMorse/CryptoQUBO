#!/usr/bin/env python3
"""Lift the actual ANY-trit cell by ONE exposed precision-carry coordinate.

The low modulo-three decoder is preserved, but all affine high-digit labels
are enumerated exactly. Crucially, shared-trit aliases must be compatible
with a second copy of the existing cell BEFORE coefficient feasibility.
Whole nine-coordinate integer-cube auditing gates every accepted formula.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import itertools
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import ternary_alias_reuse_zero_bits
from scripts.polish_streaming_fixed_leaf import atomic_json,common_denominator_candidates

LOW_DECODER=np.asarray((1,1,0,2,0,2,2,2,1),dtype=np.int64)


def existing_cell_composition_census():
    """All32 operand/sign/literal automorphisms preserving one shared majority.

    These are semantic chart changes, not merely coefficient gauges. No
    feasibility solver is used, and source cells receive complete cube audits.
    """
    old=ternary_alias_reuse_zero_bits();results=[]
    for sign,v_phase,t_swap,v_swap,operand_swap in itertools.product((0,1),repeat=5):
        transformed=[]
        for row in old:
            t_pair=row[3:5] if operand_swap else row[1:3]
            v_pair=row[1:3] if operand_swap else row[3:5]
            if t_swap:t_pair=t_pair[::-1]
            if v_swap:v_pair=v_pair[::-1]
            transformed.append((row[0]^sign,*(x^sign for x in t_pair),*(x^v_phase for x in v_pair)))
        covered=set()
        for row in old:
            for second in transformed:
                if row[:3]!=second[:3]:continue
                covered.add((row[0],row[1]+row[2]-1,row[3]+row[4]-1,second[3]+second[4]-1))
        results.append(dict(sign_phase=sign,other_trit_phase=v_phase,shared_pair_swap=t_swap,
            other_pair_swap=v_swap,operand_swap=operand_swap,shared_semantic_groups=len(covered)))
    return results


def carry_candidates(require_shared=True):
    old=np.asarray(ternary_alias_reuse_zero_bits(),dtype=np.int64)
    a,b,c,d,e=old[:,:5].T;features=np.column_stack((np.ones(len(old),dtype=np.int64),old))
    target=(1-2*a)*(b+c-1)*(d+e-1)
    if np.any((target-features@LOW_DECODER)%3):raise AssertionError('source low decoder changed')
    rhs=(target-features@LOW_DECODER)//3
    groups=defaultdict(list)
    for i,row in enumerate(old):
        aa,bb,cc,dd,ee,*_rest=map(int,row)
        groups[aa,bb+cc-1,dd+ee-1].append(i)
    requirements=[list(v) for _k,v in sorted(groups.items())]
    shared_requirements=[];missing_shared=[]
    for aa,tt,uu,vv in itertools.product((0,1),(-1,0,1),(-1,0,1),(-1,0,1)):
        good=[]
        for i,row in enumerate(old):
            x,y,z,d0,e0,*_rest=map(int,row)
            if (x,y+z-1,d0+e0-1)!=(aa,tt,uu):continue
            if any(tuple(map(int,r[:3]))==(x,y,z) and int(r[3]+r[4]-1)==vv for r in old):good.append(i)
        shared_requirements.append(good)
        if not good:missing_shared.append((aa,tt,uu,vv))
    numbers=np.arange(3**features.shape[1],dtype=np.int64)
    labels=np.zeros((len(numbers),features.shape[1]),dtype=np.int64)
    for j in range(labels.shape[1]):labels[:,j]=numbers%3;numbers//=3
    h=(rhs[None,:]-labels@features.T)%3
    good=np.ones(len(labels),dtype=bool)
    for indices in requirements:good&=np.any(h[:,indices]<2,axis=1)
    local_count=int(good.sum())
    if require_shared:
        for indices in shared_requirements:
            if not indices:good[:]=False;break
            good&=np.any(h[:,indices]<2,axis=1)
    unique={}
    for delta,row in zip(labels[good],h[good]):
        key=tuple(map(int,row));decoder=tuple(map(int,LOW_DECODER+3*delta))+(3,)
        rank=(sum(min(x,9-x) for x in decoder),decoder)
        if key not in unique or rank<unique[key][0]:unique[key]=(rank,decoder)
    candidates=[entry[1] for entry in sorted(unique.values())]
    report=dict(high_digit_labels_enumerated=len(labels),old_zero_words=len(old),
        local_semantic_groups=18,shared_semantic_groups=54,
        old_shared_input_groups_feasible=sum(bool(v) for v in shared_requirements),
        exact_missing_shared_semantic_groups=missing_shared,
        local_group_feasible_label_count=local_count,
        shared_group_feasible_label_count=int(good.sum()),distinct_high_carry_truth_maps=len(candidates),
        complete_enumeration=True,shared_alias_compatibility_required=require_shared,
        scope='Fixed22-word low cell, all3^9 affine high-digit labels, carry coefficient3 mod9')
    return candidates,report


def relation_table(decoder):
    old_words={sum(int(b)<<i for i,b in enumerate(row)) for row in ternary_alias_reuse_zero_bits()}
    words=np.arange(512,dtype=np.int64);bits=(words[:,None]>>np.arange(9))&1
    a,b,c,d,e=bits[:,:5].T;target=(1-2*a)*(b+c-1)*(d+e-1)
    valid=np.asarray([(int(w)&255) in old_words for w in words])
    valid&=(np.column_stack((np.ones(512,dtype=np.int64),bits))@np.asarray(decoder)-target)%9==0
    groups=defaultdict(list)
    for w in np.flatnonzero(valid):groups[int(a[w]),int(b[w]+c[w]-1),int(d[w]+e[w]-1)].append(int(w))
    if len(groups)!=18:raise AssertionError('high carry labels omitted a semantic trit group')
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(9),2)],np.ones(512,dtype=np.int64)))
    return bits,matrix,valid,[groups[k] for k in sorted(groups)]


def shared_zero_groups(zero_words):
    lifted=[tuple(w>>i&1 for i in range(9)) for w in zero_words]
    old=ternary_alias_reuse_zero_bits();covered=set()
    for row in lifted:
        a,b,c,d,e,*_rest=row
        for other in old:
            if other[:3]!=(a,b,c):continue
            covered.add((a,b+c-1,d+e-1,other[3]+other[4]-1))
    return len(covered)


def verify(q,decoder,require_shared=True):
    if len(q)!=46 or any(type(v) is not int for v in q) or max(map(abs,q))>10**7:return None
    bits,matrix,valid,groups=relation_table(decoder);energy=matrix@np.asarray(q,dtype=np.int64)
    if np.any(energy<0) or np.any(energy[~valid]<1) or any(np.min(energy[g])!=0 for g in groups):return None
    zeros=np.flatnonzero(energy==0).tolist();shared=shared_zero_groups(zeros)
    if require_shared and shared!=54:return None
    return dict(status='sat',variables=9,raw_input_variables=5,existing_majority_ports=2,
        new_exposed_ports=2,hidden_auxiliaries=0,decoder_modulus=9,decoder_coefficients=decoder,
        coefficients=q,max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),
        coefficient_l1=sum(map(abs,q)),verification=dict(assignments=512,semantic_trit_groups=18,
            raw_zero_words=zeros,minimum_invalid_energy=int(energy[~valid].min()),exact_integer_cube_verified=True,
            shared_trit_groups_with_second_existing_cell=shared),uniform_recurrence_proved=False)


def recover(values,matrix,valid,groups,decoder,require_shared):
    energy=matrix@values
    if np.any(energy<np.where(valid,0.,1.)-1e-6) or any(abs(float(energy[g].min()))>1e-6 for g in groups):return None
    selected=[g[np.argmin(energy[g])] for g in groups]
    for q in common_denominator_candidates(values,matrix[selected],denominator_limit=1024,maximum=10**6):
        cert=verify(tuple(map(int,q)),decoder,require_shared)
        if cert is not None:return cert
    return None


def search(seconds=60,start=0,maximum=256,require_shared=True):
    import gurobipy as gp
    if not 0<seconds<=120 or not 0<=start or not 1<=maximum<=4096:raise ValueError('bounded lane budget required')
    began=time.monotonic();candidates,enumeration=carry_candidates(require_shared)
    report=dict(format='cryptoqubo.ternary-precision-carry-cell.v1',status='unknown',enumeration=enumeration,
        start_lane=start,maximum_lanes=maximum,trials=[],certificates=[],uniform_recurrence_proved=False,
        scope='Preserve successful low cell, one precision-carry radix coordinate; unbounded LP feasibility before bounded representative model')
    if not candidates:
        report.update(status='no_shared_compatible_carry_labels',seconds=time.monotonic()-began)
        return report
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for decoder in candidates[start:start+maximum]:
            if time.monotonic()-began>seconds-2:break
            bits,matrix,valid,groups=relation_table(decoder)
            with gp.Model('precision_carry_all_valid_zero_lp',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=2
                model.Params.FeasibilityTol=1e-9;model.Params.TimeLimit=.3
                q=model.addMVar(46,lb=-gp.GRB.INFINITY)
                model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                model.addMConstr(matrix[valid].astype(float),q,gp.GRB.EQUAL,np.zeros(valid.sum()))
                model.setObjective(0);model.optimize();trial=dict(decoder=decoder,valid_aliases=int(valid.sum()),lp_status=int(model.Status))
                cert=recover(q.X,matrix,valid,groups,decoder,require_shared) if model.SolCount else None
            if cert is None and time.monotonic()-began<seconds-2:
                with gp.Model('precision_carry_any_representative_feasibility',env=env) as model:
                    model.Params.Threads=1;model.Params.SoftMemLimit=2
                    model.Params.TimeLimit=min(.5,seconds-(time.monotonic()-began)-1)
                    model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.NumericFocus=2
                    q=model.addMVar(46,lb=-1000,ub=1000)
                    model.addMConstr(matrix.astype(float),q,gp.GRB.GREATER_EQUAL,(~valid).astype(float))
                    for i,g in enumerate(groups):
                        choice=model.addVars(len(g),vtype=gp.GRB.BINARY)
                        model.addConstr(gp.quicksum(choice.values())==1)
                        for j,w in enumerate(g):model.addGenConstrIndicator(choice[j],True,matrix[w].astype(float)@q==0)
                    model.setObjective(0);model.optimize();trial['joint_status']=int(model.Status)
                    cert=recover(q.X,matrix,valid,groups,decoder,require_shared) if model.SolCount else None
            report['trials'].append(trial)
            if cert is not None:report.update(status='sat',certificates=[cert]);break
    if not report['certificates']:
        report['status']='no_shared_compatible_carry_labels' if not candidates else 'finite_slice_finished_without_verified_cell_not_global_UNSAT'
    report['seconds']=time.monotonic()-began;return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--start-lane',type=int,default=0);p.add_argument('--maximum-lanes',type=int,default=256)
    p.add_argument('--local-only',action='store_true');p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    r=search(a.seconds,a.start_lane,a.maximum_lanes,not a.local_only);atomic_json(a.output,r)
    print({k:r[k] for k in ('status','enumeration','seconds')})
