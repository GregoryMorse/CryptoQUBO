"""Compact repeated-coordinate lifts with a constructive integer QUBO seed.

Split actual affine decoder weights among Boolean copies. Source energy
plus unit equality penalties proves feasibility BEFORE coefficient work.
All physical copies have a nonzero residue role; no hidden auxiliaries.
At most three added bits are allowed, not large generic expansions.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse
import hashlib
import json
import sys
import time
import numpy as np
from sympy import isprime

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_field_support import selected_readouts
from scripts.search_prime_field_span_master import readout_variants
from scripts.probe_small_NAE_merge_charts import integer_candidate,solve_chart,chart_key
from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    verify_shared_leaf,metrics,shared_leaf_rank,inverse_leaf_fingerprint,restrict_coefficients,complement_shared_leaf)


def source_context(parent):
    n=parent['variables'];p=parent['modulus']
    if parent['auxiliary_bits']or not 7<=p<=127 or not isprime(p)or not 1<=n<=11:
        raise ValueError('small nonhidden prime source7 through127 required')
    audit=verify_shared_leaf(parent)
    words=np.asarray(audit['all_zero_words'],dtype=np.int64)
    bits=(words[:,None]>>np.arange(n))&1;phase=bits[0].copy();truth=bits^phase
    if np.any(~np.any(truth,axis=0)):raise ValueError('constant source coordinates must be removed, not cloned')
    old=np.column_stack((parent['left_weights'],parent['right_weights'])).astype(np.int64)
    decoded=(np.asarray([parent['left_offset'],parent['right_offset']])+bits@old)%p
    return phase,truth,old*(1-2*phase[:,None])%p,decoded


def clone_data(parent,context,clones):
    phase,base,weights,decoded=context;n=parent['variables'];p=parent['modulus']
    if not 1<=len(clones)<=3 or list(clones)!=sorted(clones)or any(type(i)is not int or not 0<=i<n for i in clones):
        raise ValueError('one through three sorted actual source-coordinate copies required')
    truth=np.column_stack((base,base[:,clones]));W=np.vstack((weights,np.zeros((len(clones),2),dtype=np.int64)))
    for j,i in enumerate(clones):W[i]=(W[i]-2*weights[i])%p;W[n+j]=2*weights[i]%p
    offsets=decoded[0]
    if np.any((offsets+truth@W)%p!=decoded):raise AssertionError('proportional repeated readout lost the source labels')
    if np.any(~np.any(W!=0,axis=1)):raise ValueError('proportional split would hide a port; choose a different readout')
    q=restrict_coefficients(parent['coefficients'],[(i,int(v),1-2*int(v))for i,v in enumerate(phase)],n+len(clones))
    c,L,Q=_zero_auxiliary_terms(q,n+len(clones))
    for j,i in enumerate(clones):
        k=n+j;L[i]+=1;L[k]+=1;Q[i,k]=Q.get((i,k),0)-2
    seed=tuple(map(int,_zero_auxiliary_vector(c,L,Q)))
    care=sorted(map(int,truth@(1<<np.arange(truth.shape[1],dtype=np.int64))))
    return truth,W,offsets,decoded,seed,care


def clone_chart(parent,clones,W,offsets,care):
    return dict(modulus=parent['modulus'],target=1,variables=len(W),auxiliary_bits=0,
        left_offset=int(offsets[0]),right_offset=int(offsets[1]),
        left_weights=W[:,0].tolist(),right_weights=W[:,1].tolist(),mapped_source_zero_words=care,
        source_variables=int(np.count_nonzero(W)),
        source_variable_count_meaning='equivalent disjoint COPY roles; adapters excluded',
        source_coordinate_proposal=dict(source_fingerprint=inverse_leaf_fingerprint(parent),
            construction_type='small_repeated_coordinate_lift_with_constructive_equality_seed',
            repeated_source_coordinates=list(clones)),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        global_minimality_proved=False,uniform_linear_recurrence_proved=False)


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('repeated-coordinate source report changed')
    data=json.loads(raw);parent=report['source_parent'];identity=inverse_leaf_fingerprint(parent)
    if identity not in {inverse_leaf_fingerprint(r['candidate'])for r in data['records']if r.get('candidate')}:
        raise ValueError('repeated-coordinate parent missing from verified source')
    context=source_context(parent);seen=set();positives=0
    for row in report['records']:
        clones=row['repeated_source_coordinates'];key=(tuple(clones),row['readout_variant'])
        if key in seen:raise ValueError('repeated lift tested twice')
        seen.add(key);truth,_,offsets,decoded,seed,care=clone_data(parent,context,clones)
        W=np.asarray(row['selected_readout_weights'],dtype=np.int64)
        if W.shape!=(truth.shape[1],2)or np.any(~np.any(W!=0,axis=1))or np.any((offsets+truth@W)%parent['modulus']!=decoded):
            raise ValueError('repeated-coordinate readout changed')
        chart=clone_chart(parent,clones,W,offsets,care)
        if chart_key(chart)!=chart_key(row['chart']):raise ValueError('repeated-coordinate chart changed')
        expected=integer_candidate(chart,seed)
        if inverse_leaf_fingerprint(expected)!=inverse_leaf_fingerprint(row['constructed_integer_seed']):
            raise ValueError('constructive equality seed changed')
        if expected['verification']['all_zero_words']!=care:raise ValueError('repeated-coordinate seed has extra zeros')
        point=row.get('candidate')
        if point is not None:
            audit=verify_shared_leaf(point)
            if audit['all_zero_words']!=gray_audit(point)['all_zero_words']:raise ValueError('repeated-coordinate integer oracles disagree')
            current,_=teacher_words_in_current_frame(point,audit['all_zero_words'])
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if current!=sorted(w^mask for w in care):raise ValueError('repeated-coordinate teacher changed')
            unflipped=complement_shared_leaf(point,mask)if mask else point
            for field in ('left_offset','right_offset','left_weights','right_weights'):
                actual,wanted=unflipped[field],chart[field]
                if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
                if actual!=wanted:raise ValueError('repeated-coordinate final readout changed')
            positives+=1
    return dict(constructive_integer_seeds_replayed=len(seen),integer_positive_repeated_lifts_replayed=positives,
        no_hidden_auxiliary_or_unbounded_expansion=True)


def run(source,output,*,minimum=1,maximum=2,seconds=180,variants=2,polish_seconds=3,cases=256):
    import gurobipy as gp
    if output.exists()or not 1<=minimum<=maximum<=3 or not 1<=seconds<=600 or not 1<=variants<=2 or not 1<=cases<=256:
        raise ValueError('fresh small repeated-coordinate budget required')
    if not .2<=polish_seconds<=10:raise ValueError('bounded after-feasibility polish required')
    raw=source.read_bytes();data=json.loads(raw);points=[r['candidate']for r in data['records']if r.get('candidate')]
    parent=min(points,key=shared_leaf_rank);context=source_context(parent);n=parent['variables'];p=parent['modulus']
    tuples=[tuple(c)for size in range(minimum,maximum+1)for c in combinations_with_replacement(range(n),size)]
    started=time.monotonic();records=[]
    def report(status):
        return dict(format='cryptoqubo.small-repeated-coordinate-lifts.v1',status=status,
            source=dict(path=source.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw).hexdigest()),
            source_parent=parent,verified_candidate_parent_portfolio=[parent],records=records,
            available_clone_tuples=len(tuples),minimum_clones=minimum,maximum_clones=maximum,
            constructive_integer_feasibility_before_coefficient_optimization=True,
            readout_freedom_not_exhausted=True,public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
            seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for clones in tuples[:cases]:
            if time.monotonic()-started>=seconds:break
            truth,proportional,offsets,decoded,seed,care=clone_data(parent,context,list(clones))
            options=[proportional]
            if variants>1:
                solution=selected_readouts(truth,(decoded-offsets)%p,list(range(truth.shape[1])),p)
                if not solution['feasible']:raise AssertionError('known proportional readout was lost')
                options.extend(readout_variants(solution,p,maximum=8,seed=20261029+sum((i+1)*31**j for j,i in enumerate(clones))))
            distinct=set()
            for W in options:
                key=W.tobytes()
                if key in distinct:continue
                if len(distinct)>=variants or time.monotonic()-started>=seconds:break
                distinct.add(key);chart=clone_chart(parent,clones,W,offsets,care)
                constructed=integer_candidate(chart,seed)
                if constructed['verification']['all_zero_words']!=care:raise AssertionError('equality lift lost its exact source code')
                result=solve_chart(chart,env,time.monotonic()+polish_seconds,seed=constructed,
                    maxQ_seconds=max(.05,polish_seconds-1.2),secondary=False)
                row=dict(repeated_source_coordinates=list(clones),readout_variant=len(distinct)-1,
                    selected_readout_weights=W.tolist(),chart=chart,constructed_integer_seed=constructed,
                    polish=result,candidate=result['candidate'])
                records.append(row);atomic_json(output,report('running'))
                print(p,len(W),clones,row['readout_variant'],metrics(row['candidate']),flush=True)
    result=report('finite_small_repeated_coordinate_lifts_complete');result['independent_replay']=replay(result)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--minimum',type=int,default=1)
    p.add_argument('--maximum',type=int,default=2);p.add_argument('--seconds',type=float,default=180)
    p.add_argument('--variants',type=int,default=2);p.add_argument('--polish-seconds',type=float,default=3)
    p.add_argument('--cases',type=int,default=256);a=p.parse_args()
    run(a.source,a.output,minimum=a.minimum,maximum=a.maximum,seconds=a.seconds,
        variants=a.variants,polish_seconds=a.polish_seconds,cases=a.cases)
