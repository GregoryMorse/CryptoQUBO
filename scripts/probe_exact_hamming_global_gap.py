"""Exact low-radius counterexample search around complete known zero graph.

Quadratic flip identities evaluate bounded neighborhoods without matrices
over the full cube. A witness disproves positivity;absence is NOT a global
positivity proof. Counterexamples become source-bound native master cuts.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_conditional_parent_ratio import evaluate,split
from scripts.polish_streaming_fixed_leaf import atomic_json


def flip_energies(q,n,zeros,axes):
    bits=np.asarray([[w>>i&1 for i in range(n)]for w in zeros],dtype=np.int64);sign=1-2*bits
    linear,matrix=split(q,n);gradients=sign*(linear+bits@matrix)
    energy=sum(gradients[:,i]for i in axes)
    for i,j in combinations(axes,2):energy+=matrix[i,j]*sign[:,i]*sign[:,j]
    return energy


def run(native,parent_ratio,output,seconds=35,radius=3):
    started=time.monotonic();saved=json.loads(native.read_text());parent=json.loads(parent_ratio.read_text())
    if output.exists()or not 1<=radius<=4 or not 1<=seconds<=90:raise ValueError('fresh bounded exact Hamming probe required')
    P=parent['parent_coefficients'];Q=saved['coefficients'];n=saved['core_variables'];zeros=saved['complete_good_zero_words']
    if len(zeros)>4096 or n>44 or any(evaluate(P,w,n)or evaluate(Q,w,n)for w in zeros):raise ValueError('complete source good graph or finite bounds differ')
    bits=np.asarray([[w>>i&1 for i in range(n)]for w in zeros],dtype=np.int64);sign=1-2*bits
    pl,pj=split(P,n);ql,qj=split(Q,n);dp=sign*(pl+bits@pj);dq=sign*(ql+bits@qj)
    result=dict(format='cryptoqubo.exact-Hamming-global-gap-search.v1',status='bounded_Hamming_search_unfinished_NOT_global_proof',
                native_candidate_sha256=hashlib.sha256(native.read_bytes()).hexdigest(),parent_ratio_sha256=hashlib.sha256(parent_ratio.read_bytes()).hexdigest(),
                radius=radius,assignments_checked_with_duplicates=0,blocks_checked=0,full_global_positivity_NOT_proved=True)
    all_blocks=list(combinations(range(n),radius))
    for block,axes in enumerate(all_blocks):
        if time.monotonic()-started>=seconds:break
        p=sum(dp[:,i]for i in axes);q=sum(dq[:,i]for i in axes)
        for i,j in combinations(axes,2):p+=pj[i,j]*sign[:,i]*sign[:,j];q+=qj[i,j]*sign[:,i]*sign[:,j]
        if np.any(p<0):raise ValueError('global nonnegative parent component contradicted')
        bad=np.flatnonzero((p>=1)&(q<=0))
        result['blocks_checked']=block+1;result['assignments_checked_with_duplicates']+=len(zeros)
        if len(bad):
            r=int(bad[0]);word=int(zeros[r])
            for axis in axes:word^=1<<axis
            if evaluate(P,word,n)!=int(p[r])or evaluate(Q,word,n)!=int(q[r]):raise ValueError('global witness failed independent scalar energies')
            result.update(status='exact_global_gap_counterexample',word=word,parent_energy=int(p[r]),candidate_energy=int(q[r]),source_zero=int(zeros[r]),flipped_axes=list(axes));break
        if block%256==0:result['seconds']=time.monotonic()-started;atomic_json(output,result)
    if result['blocks_checked']==len(all_blocks)and'counterexample'not in result['status']:result['status']='complete_radius_search_no_counterexample_NOT_global_proof'
    result['seconds']=time.monotonic()-started
    if result['status']=='exact_global_gap_counterexample':
        word=result['word'];row=[evaluate(tuple(b),word,n)for b in saved['basis']]
        if sum(int(z)*v for z,v in zip(saved['basis_coordinates'],row))!=result['candidate_energy']:raise ValueError('witness basis row differs')
        if any(c['basis_energies']==row for c in saved['near_invalid_cuts']):raise ValueError('witness violates an already enforced cut')
        checkpoint=output.with_suffix('.resume.json');result['resume_checkpoint']=checkpoint.name;atomic_json(output,result)
        continuation=dict(saved,near_invalid_cuts=[*saved['near_invalid_cuts'],dict(word=word,basis_energies=row,global_counterexample=True)],
                          global_counterexample_report_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),status='native_zero_basis_global_counterexample_checkpoint')
        for key in('coefficients','basis_coordinates','maxQ'):continuation.pop(key,None)
        atomic_json(checkpoint,continuation)
    atomic_json(output,result);print(result['status'],'checks',result['assignments_checked_with_duplicates'],'word',result.get('word'),'seconds',result['seconds'],flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('native','parent-ratio','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=35);p.add_argument('--radius',type=int,default=3);a=p.parse_args();run(a.native,a.parent_ratio,a.output,a.seconds,a.radius)
