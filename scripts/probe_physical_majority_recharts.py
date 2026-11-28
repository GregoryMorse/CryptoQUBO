"""Solver-free exact greedy state-polarity rechart of the current frontier.

Changing a stored majority is not a whole-cube gauge. Substitute into the
integer positive-atom program, prove the zero-set bijection, transport BOTH
decoders, and replay the portable ordered-transform certificate. Every
candidate zero-gauge score is checked on the complete transported zero set.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.majority_state_rechart import definition,recharted_lift
from compiler.certified_cell_gauge import gauged_lift,zero_word_gauge_choice
from compiler.butterfly_rewriter import program_for
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,verify_shared_leaf_certificate,
    inverse_leaf_fingerprint,shared_leaf_rank,metrics)
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def transported_words(source,axis,flip,words):
    _,_,_,F=definition(source,axis,flip);raw=np.asarray(words,dtype=np.uint64)
    bit=np.full(len(raw),F['constant'],dtype=np.int64)
    for i,v in F['terms']:bit+=v*((raw>>i)&1).astype(np.int64)
    bit-=((raw>>axis)&1).astype(np.int64)
    if np.any((bit!=0)&(bit!=1)):raise ValueError('new stored majority is non-Boolean on a source zero')
    return raw^((bit.astype(np.uint64)^((raw>>axis)&1))<<axis)


def scored_rank(candidate,gauge,report):
    n=candidate['variables'];m=candidate['modulus'];sides=[]
    for side in('left','right'):
        weights=candidate[side+'_weights'];bits=[gauge>>i&1 for i in range(n)]
        sides.append(((candidate[side+'_offset']+sum(a*b for a,b in zip(weights,bits)))%m,
                      sorted((1-2*b)*a%m for a,b in zip(weights,bits))))
    Q,nnz,L1=report['score']
    return (n,candidate['auxiliary_bits'],Q,int(sides[0]!=sides[1]),nnz,L1)


def run(output):
    if output.exists():raise ValueError('fresh immutable physical-polarity receipt required')
    before=sha(SHARED_CATALOG)
    if before!='7a1981f959296683c41dca3e12f51bd34e1d05f017e007ab59b1a5f841ed425d':
        raise ValueError('reviewed36/Q6 and44/Q10 source catalog changed')
    payload=json.loads(SHARED_CATALOG.read_bytes())
    report=dict(status='physical_majority_rechart_search_running',records=[],public_catalog_mutated=False,
        source_catalog_sha256=before,solver_invoked=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    for modulus in(16384,32768):
        source=copy.deepcopy(next(p for p in payload['entries']if p['modulus']==modulus))
        source['verification']=verify_shared_leaf_certificate(source)
        current=source;words=np.asarray(source['verification']['all_zero_words'],dtype=np.uint64)
        started=time.monotonic();deadline=started+90;trace=[];trials=0;rejections={};complete=True
        for step in range(4):
            best=None;quality=shared_leaf_rank(current)
            axes=[a['majority']['output']for a in program_for(current)['atoms']if 'majority'in a]
            for axis in axes:
                for flip in range(3):
                    if time.monotonic()>=deadline:complete=False;break
                    trials+=1
                    try:
                        candidate=recharted_lift(current,axis,flip,independent_basis=False)
                        if candidate['auxiliary_bits']:
                            rejections['hidden_auxiliaries_after_rechart']=rejections.get('hidden_auxiliaries_after_rechart',0)+1
                            continue
                    except ValueError as error:
                        text=str(error);rejections[text]=rejections.get(text,0)+1;continue
                    changed=transported_words(current,axis,flip,words)
                    gauge,polish=zero_word_gauge_choice(candidate,changed)
                    rank=scored_rank(candidate,gauge,polish)
                    if rank<quality and(best is None or rank<best[0]):
                        best=(rank,candidate,changed,gauge,polish,axis,flip)
                if not complete:break
            if best is None:break
            rank,candidate,changed,gauge,polish,axis,flip=best
            current=gauged_lift(candidate,gauge);current['metrics']=metrics(current)
            if shared_leaf_rank(current)!=rank:raise ValueError('independent physical-rechart score changed')
            words=changed^np.uint64(gauge)
            trace.append(dict(step=step,axis=axis,input=flip,zero_gauge=gauge,
                score=list(rank),metrics=current['metrics'],gauge_scope=polish))
            print('PHYSICAL_MAJORITY_RECHART',modulus,axis,flip,current['metrics'],flush=True)
            if not complete:break
        row=dict(modulus=modulus,source_fingerprint=inverse_leaf_fingerprint(source),
            source_metrics=metrics(source),trials=trials,trace=trace,rejections=rejections,
            last_round_all_eligible_candidates_completed=complete,
            greedy_NOT_global_polarity_optimum=True,candidate=None)
        if trace:
            current['verification']=verify_shared_leaf_certificate(current);current['metrics']=metrics(current)
            if current['verification']['all_zero_words']!=sorted(map(int,words)):
                raise ValueError('full portable certificate replay disagrees with the search chart')
            if not shared_leaf_rank(current)<shared_leaf_rank(source):raise ValueError('rechart did not improve the real catalog rank')
            row.update(candidate=current,source=source,status='exact_physical_majority_rechart_verified')
        else:row['status']='no_improvement_in_bounded_physical_polarity_scout'
        row['seconds']=time.monotonic()-started;report['records'].append(row);atomic_json(output,report)
        print('PHYSICAL_RECHART_DONE',modulus,row['status'],flush=True)
    if sha(SHARED_CATALOG)!=before:raise ValueError('read-only scout observed concurrent catalog mutation')
    report['status']='physical_majority_rechart_search_complete';atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
