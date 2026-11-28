"""Source-preserving one-coordinate graph lifts of verified inverse leaves.

Each new Boolean coordinate is affine over F_p on the source code. Retain
all original coordinates, preserve every source unit witness, and use the
full readout nullspace to give the new coordinate a nonzero decoder role.
First solve unrestricted REAL feasibility for exactly this source code;
only a positive enters semantic coefficient polishing. Strict-code failures
are not negative decisions about all semantic leaves or ANY sections.
"""
from pathlib import Path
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
from scripts.propose_minimum_support_dictionary import source_dictionary
from scripts.search_prime_field_span_master import exact_candidate_chart,readout_variants
from scripts.solve_active_native_chart import solve as feasibility,replay as replay_feasibility
from scripts.probe_small_NAE_merge_charts import solve_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank)


def extensions(parent,data):
    bits,C,truth,T,scales,_=data;p=parent['modulus'];n=parent['variables']
    if not isprime(p)or p==2 or not 1<=n<=13 or np.any(scales!=1):
        raise ValueError('odd-prime source with at most13 physical bits required')
    originals=[]
    for i in range(n):
        hits=np.flatnonzero(np.all(truth==(bits[:,i]^bits[0,i])[:,None],axis=0))
        if not len(hits):raise ValueError('source literal missing from dictionary')
        originals.append(int(hits[0]))
    if len(set(originals))!=n:raise ValueError('source has repeated/fixed coordinates')
    for j in range(truth.shape[1]):
        if j in originals:continue
        S=sorted([*originals,j]);solution=selected_readouts(C[1:],T[1:],S,p)
        if not solution['feasible']:raise AssertionError('extension lost known affine readouts')
        # A failed particular readout is not a reason to discard its support.
        W=next(readout_variants(solution,p,maximum=32,seed=20261028+j),None)
        if W is None:continue
        chart=exact_candidate_chart(parent,data,S,W)
        if chart['variables']!=n+1:raise AssertionError('a coordinate became hidden or disappeared')
        yield dict(extension_dictionary_index=j,selected_support=S,
            selected_readout_weights=W.tolist(),readout_nullity=len(solution['nullspace']),chart=chart)


def replay(report,source_loader=None):
    parent=report['source_parent'];verify_shared_leaf(parent)
    if inverse_leaf_fingerprint(parent)!=report['source_fingerprint']:
        raise ValueError('extension source polynomial changed')
    if report.get('source_report')is not None:
        ref=report['source_report']
        raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('extension ancestor report changed')
        ancestor=json.loads(raw)
        points={inverse_leaf_fingerprint(r['candidate']):r['candidate']for r in ancestor['records']
            if r.get('candidate')is not None and r['candidate']['modulus']==parent['modulus']}
        ranked=sorted(points.values(),key=shared_leaf_rank);index=ref['selected_positive_rank']
        if not 0<=index<len(ranked)or inverse_leaf_fingerprint(ranked[index])!=report['source_fingerprint']:
            raise ValueError('extension seed is not the declared verified ancestor')
    data=source_dictionary(parent);bits,C,truth,T,scales,metadata=data
    if json.loads(json.dumps(metadata))!=report['dictionary']:raise ValueError('extension dictionary changed')
    expected={r['extension_dictionary_index']:r for r in extensions(parent,data)}
    seen=set();positives=negatives=0
    for row in report['records']:
        j=row['extension_dictionary_index']
        if j in seen or j not in expected:raise ValueError('repeated or unknown extension')
        seen.add(j);wanted=expected[j]
        for key in ('selected_support','selected_readout_weights','readout_nullity'):
            if row[key]!=wanted[key]:raise ValueError('extension exact coordinate/readout provenance changed')
        if chart_key(row['chart'])!=chart_key(wanted['chart']):raise ValueError('extension source chart changed')
        f=row['feasibility']
        if not f.get('exact_source_code_required')or chart_key(f['chart'])!=chart_key(row['chart']):
            raise ValueError('strict source-code feasibility scope changed')
        audit=replay_feasibility(f);negatives+=int(audit['exact_fixed_code_negative'])
        point=row.get('candidate')
        if point is not None:
            if f['candidate']is None:raise ValueError('coefficient search preceded verified feasibility')
            vector=verify_shared_leaf(point);scalar=gray_audit(point)
            if vector['all_zero_words']!=scalar['all_zero_words']:raise ValueError('extension integer oracles disagree')
            # A final complement gauge is allowed, but it must preserve all
            # declared original teacher witnesses in exactly the saved frame.
            from scripts.polish_selected_coordinate_frontier import teacher_words_in_current_frame
            care,_=teacher_words_in_current_frame(point,vector['all_zero_words'])
            original=row['chart']['mapped_source_zero_words']
            mask=point.get('selected_complement_gauge_word',0)if point.get('cell_chart_is_before_complement')else 0
            if sorted(care)!=sorted(w^mask for w in original):
                raise ValueError('extension teacher coverage was replaced')
            # Verify decoder gauge too, not only the independently valid energy.
            from sat_qubo.shared_inverse_leaf import complement_shared_leaf
            unflipped=complement_shared_leaf(point,mask)if mask else point
            for key in ('modulus','variables','left_offset','right_offset','left_weights','right_weights'):
                actual=unflipped[key];wanted=row['chart'][key]
                if isinstance(wanted,(list,tuple)):actual,wanted=list(actual),list(wanted)
                if actual!=wanted:
                    raise ValueError('extension final decoder no longer matches its exact readout')
            positives+=1
    return dict(strict_code_negatives_replayed=negatives,integer_positive_extensions_replayed=positives,
        available_one_coordinate_extensions=len(expected),tested_one_coordinate_extensions=len(seen),
        fixed_source_dictionary_only=True,negative_semantic_or_ANY_claim=False)


def run(modulus,output,*,seconds=300,feasibility_seconds=1,polish_seconds=3,maximum=128,
        source=None,source_rank=0):
    import gurobipy as gp
    if output.exists()or not 1<=maximum<=128 or not 1<=seconds<=600:
        raise ValueError('fresh bounded coordinate-extension report required')
    if not .1<=feasibility_seconds<=5 or not .2<=polish_seconds<=10:
        raise ValueError('bounded feasibility-first allocations required')
    started=time.monotonic();parent=compile_shared_inverse_leaf(modulus);source_ref=None
    if source is not None:
        raw=source.read_bytes();old=json.loads(raw)
        points={inverse_leaf_fingerprint(r['candidate']):r['candidate']for r in old['records']
            if r.get('candidate')is not None and r['candidate']['modulus']==modulus}
        ranked=sorted(points.values(),key=shared_leaf_rank)
        if not 0<=source_rank<len(ranked):raise ValueError('requested verified seed rank unavailable')
        parent=ranked[source_rank];verify_shared_leaf(parent)
        source_ref=dict(path=source.resolve().relative_to(ROOT).as_posix(),
            sha256=hashlib.sha256(raw).hexdigest(),selected_positive_rank=source_rank)
    data=source_dictionary(parent);available=list(extensions(parent,data));records=[]
    def report(status):
        return dict(format='cryptoqubo.source-coordinate-extensions.v1',status=status,
            source_parent=parent,source_fingerprint=inverse_leaf_fingerprint(parent),
            source_report=source_ref,
            dictionary=json.loads(json.dumps(data[-1])),records=records,
            available_extensions=len(available),requested_maximum_extensions=maximum,
            all_available_extensions_tested=len(records)==len(available),
            feasibility_before_coefficient_optimization=True,
            strict_code_negative_NOT_semantic_infeasibility=True,
            verified_candidate_parent_portfolio=[parent],public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for proposed in available[:maximum]:
            if time.monotonic()-started>=seconds:break
            row=dict(proposed)
            f=feasibility(row['chart'],env,seconds=feasibility_seconds,exact_source_code=True)
            row['feasibility']=f;row['candidate']=None
            if f['candidate']is not None:
                result=solve_chart(row['chart'],env,time.monotonic()+polish_seconds,
                    seed=f['candidate'],maxQ_seconds=max(.05,polish_seconds-1.2),secondary=False)
                row['polish']=result;row['candidate']=result['candidate']
            records.append(row);atomic_json(output,report('running'))
            print(modulus,row['extension_dictionary_index'],f['status'],
                None if row['candidate']is None else metrics(row['candidate']),flush=True)
    result=report('finite_source_coordinate_extensions_complete')
    result['independent_replay']=replay(result);atomic_json(output,result)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=300);p.add_argument('--maximum',type=int,default=128)
    p.add_argument('--feasibility-seconds',type=float,default=1)
    p.add_argument('--polish-seconds',type=float,default=3)
    p.add_argument('--source',type=Path);p.add_argument('--source-rank',type=int,default=0)
    a=p.parse_args();run(a.modulus,a.output,seconds=a.seconds,maximum=a.maximum,
        feasibility_seconds=a.feasibility_seconds,polish_seconds=a.polish_seconds,
        source=a.source,source_rank=a.source_rank)
