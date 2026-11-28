#!/usr/bin/env python3
"""Exactly enumerate finite Boolean gauges AFTER leaf feasibility is verified.

Nonzero-energy masks are allowed. Offsets move with the radix labels, so no
semantic fibers change. This optimizes literal QUBO norm, not Ising precision
or embeddings: physical fields/couplers are merely sign-transformed.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.probe_affine_product_state_lift import complement_coefficients
from scripts.polish_streaming_fixed_leaf import atomic_json,score
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def gauge_record(source,mask):
    m=source['modulus'];left=source['left_basis'];right=source['right_basis'];n=len(left)+len(right)
    bits=tuple(mask>>i&1 for i in range(n))
    q=complement_coefficients(source['coefficients'],n,mask)
    row=dict(source,left_offset=(source.get('left_offset',0)+sum(v*b for v,b in zip(left,bits[:len(left)])))%m,
        right_offset=(source.get('right_offset',0)+sum(v*b for v,b in zip(right,bits[len(left):])))%m,
        left_basis=tuple(v*(1-2*b)%m or m for v,b in zip(left,bits[:len(left)])),
        right_basis=tuple(v*(1-2*b)%m or m for v,b in zip(right,bits[len(left):])),coefficients=q,
        max_abs_coefficient=max(map(abs,q)),nonzero_coefficients=sum(v!=0 for v in q),coefficient_l1=sum(map(abs,q)),
        source_complement_mask=mask,source='verified-leaf:exhaustive-Boolean-complement-gauge')
    row.pop('verification',None);row.pop('logical_Ising_metrics',None);row.pop('zero_offset_alternative',None)
    return row


def polish(source,batch=4096):
    n=len(source['left_basis'])+len(source['right_basis'])
    if not 2<=n<=20 or not 1<=batch<=8192 or max(map(abs,source['coefficients']))>10000:
        raise ValueError('explicit width20, batch8192 and integer coefficient guard required')
    before=verify_affine_leaf(source);m=source['modulus'];started=time.monotonic()
    c,linear,pairs=_zero_auxiliary_terms(source['coefficients'],n);linear=np.asarray(linear,dtype=np.int64)
    adjacency=np.zeros((n,n),dtype=np.int64)
    for (i,j),v in pairs.items():adjacency[i,j]=adjacency[j,i]=v
    paircap=max(map(abs,pairs.values()),default=0);pairnnz=sum(v!=0 for v in pairs.values());pairl1=sum(map(abs,pairs.values()))
    best_source=None;best_wrapper=None;eligible=0;leftsize=len(source['left_basis'])
    for start in range(0,1<<n,batch):
        words=np.arange(start,min(start+batch,1<<n),dtype=np.int64)
        bits=(words[:,None]>>np.arange(n))&1;neighbors=bits@adjacency
        constants=c+bits@linear+np.sum(bits*neighbors,axis=1)//2
        if np.any(constants<0):raise AssertionError('verified nonnegative leaf has a negative mask energy')
        singles=np.abs(linear+neighbors);singlecap=np.max(singles,axis=1)
        nnz=np.count_nonzero(singles,axis=1)+pairnnz+(constants!=0);l1=singles.sum(axis=1)+pairl1+constants
        caps=np.maximum(np.maximum(singlecap,paircap),constants)
        order=np.lexsort((words,l1,nnz,caps));i=int(order[0]);rank=tuple(map(int,(caps[i],nnz[i],l1[i],words[i])))
        if best_source is None or rank<best_source:best_source=rank
        lo=(source.get('left_offset',0)+bits[:,:leftsize]@np.asarray(source['left_basis'],dtype=np.int64))%m
        ro=(source.get('right_offset',0)+bits[:,leftsize:]@np.asarray(source['right_basis'],dtype=np.int64))%m
        valid=(lo!=0)&(ro!=0);eligible+=int(valid.sum())
        if not np.any(valid):continue
        ids=np.flatnonzero(valid);wcaps=np.maximum(np.maximum(singlecap[ids],max(paircap,1)),constants[ids]+1)
        wnnz=nnz[ids]+1+(constants[ids]==0);wl1=l1[ids]+2
        order=np.lexsort((words[ids],wl1,wnnz,wcaps));j=int(order[0]);i=int(ids[j])
        rank=tuple(map(int,(wcaps[j],wnnz[j],wl1[j],words[i])))
        if best_wrapper is None or rank<best_wrapper:best_wrapper=rank
    certificates=[]
    for objective,best in (('affine_literal_norm',best_source),('two-port-wrapper_literal_norm',best_wrapper)):
        if best is None:continue
        row=gauge_record(source,best[-1]);row['verification']=verify_affine_leaf(row)
        if objective=='affine_literal_norm' and tuple(score(row['coefficients']))!=best[:3]:
            raise AssertionError('batch and exact polynomial gauge rankings disagree')
        row['gauge_objective']=objective;row['objective_rank']=best[:3];certificates.append(row)
    return dict(format='cryptoqubo.exhaustive-affine-gauge-polish.v1',status='complete',modulus=m,
        variables=n,masks_enumerated=1<<n,eligible_two_nonzero_offset_masks=eligible,
        source_score=score(source['coefficients']),source_verification=before,certificates=certificates,
        scope='All Boolean complement masks of ONE verified fixed polynomial; no coefficient or radix-family optimality claim',
        physical_Ising_ranges_and_graph_unchanged=True,seconds=time.monotonic()-started)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--modulus',type=int,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();payload=json.loads(args.source.read_text())
    source=next(row for row in payload['entries'] if row['modulus']==args.modulus)
    result=polish(source);atomic_json(args.output,result)
    print(dict(modulus=args.modulus,seconds=result['seconds'],ranks=[row['objective_rank'] for row in result['certificates']]))
