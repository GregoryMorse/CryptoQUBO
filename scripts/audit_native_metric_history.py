"""Independently replay native metric points/cuts and monotone repair history.

Submitted complete vectors use explicit monomial features,not quadratic
flip identities. Missing primal vectors are counted honestly;their word
constraints are still checked to be outside the fixed required zero graph.
No finite audit proves global positivity.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_full_native_coefficients import design
from scripts.polish_streaming_fixed_leaf import atomic_json


def exact_point(q,n,Z,cap):
    if len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in q)or max(map(abs,q))>min(cap,10**9):
        raise ValueError('bounded literal integer native point required')
    q=np.asarray(q,dtype=np.int64)
    if np.any(Z@q):raise ValueError('native proposal changes a required good zero')
    return q


def audit_rounding(data,kernel,checkpoint):
    k=json.loads(kernel.read_text());prior=json.loads(checkpoint.read_text());n=data['core_variables']
    if data['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or data['checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():raise ValueError('rounding source bindings differ')
    zeros=k['complete_good_zero_words'];zero_set=set(zeros);Z=design(zeros,n);B=np.asarray(data['native_basis'],dtype=np.int64)
    if B.shape!=(475,821)or np.any(Z@B.T):raise ValueError('native metric basis fails complete zero graph')
    known=set(data['inherited_invalid_words'])
    if not set(prior['invalid_words'])<=known or not known<=set(data['invalid_words']):raise ValueError('rounding lost inherited native cuts')
    if any(type(w)is not int or not 0<=w<1<<n or w in zero_set for w in data['invalid_words']):raise ValueError('native word constraint is not outside the required good graph')
    checked=0;missing=0
    for row in data['records']:
        witness=row.get('radius_three_counterexample')
        if witness:
            q=exact_point(witness['candidate_coefficients'],n,Z,data['cap'])
            if np.any(design(sorted(known),n)@q<1):raise ValueError('R3 candidate violated an already retained word')
            word=witness['word'];energy=int(design([word],n)[0]@q)
            if energy!=witness['energy']or energy>0 or word in zero_set:raise ValueError('R3 scalar witness differs')
            known.add(word);checked+=1
        elif row.get('first_radius_two_counterexample'):
            # This producer recorded only the last whole point,not every
            # earlier R2 vector. Do not manufacture an independent replay.
            known.add(row['first_radius_two_counterexample']['word']);missing+=1
    diagnostic=None
    if data.get('best_sampled_candidate'):
        q=exact_point(data['best_sampled_candidate'],n,Z,max(data['cap'],max(map(abs,data['best_sampled_candidate']))))
        E=design(data['invalid_words'],n)@q
        diagnostic=dict(maxQ=int(np.max(np.abs(q))),retained_word_violations=int(np.count_nonzero(E<1)),minimum_retained_energy=int(E.min()),NOT_a_leaf=True)
    return dict(source_sha256=hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest(),
                independently_replayed_R3_vectors=checked,earlier_R2_vectors_not_available_for_primal_replay=missing,
                all_retained_words_outside_fixed_good_graph=True,retained_words=len(data['invalid_words']),best_point=diagnostic)


def audit_repair(data,source,previous,parent):
    n=data['core_variables'];zeros=source['complete_good_zero_words'];zero_set=set(zeros)
    Z=design(zeros,n);B=np.asarray(source['native_basis'],dtype=np.int64);base=np.asarray(data['base_coefficients'],dtype=np.int64)
    if np.any(Z@B.T)or np.any(Z@base):raise ValueError('repair base/basis changes required good graph')
    known=set(data['inherited_invalid_words'])
    if not set(source['invalid_words'])<=known:raise ValueError('repair lost rounding cuts')
    if previous is not None and not set(previous['invalid_words'])<=known:raise ValueError('repair lost predecessor cuts')
    all_words=data['invalid_words'];F=design(all_words,n);index={w:i for i,w in enumerate(all_words)}
    if len(index)!=len(all_words)or any(type(w)is not int or not 0<=w<1<<n or w in zero_set for w in all_words):raise ValueError('invalid native cut word')
    candidates=data['candidates'];batch=np.asarray([exact_point(c['coefficients'],n,Z,data['cap'])for c in candidates],dtype=np.int64)
    E=F@batch.T if len(batch)else np.zeros((len(F),0),dtype=np.int64)
    counters=dict(candidates=0,radius2_counterexamples=0,radius3_counterexamples=0,global_counterexamples=0)
    for col,candidate in enumerate(candidates):
        q=batch[col];delta=np.asarray(candidate['delta_coordinates'],dtype=np.int64)
        if np.any(np.abs(delta)>data['radius'])or not np.array_equal(base+delta@B,q):raise ValueError('repair integer coordinates differ from submitted native vector')
        if np.any(E[[index[w]for w in known],col]<1):raise ValueError('repair violated a previously enforced native word')
        counters['candidates']+=1
        witnesses=[*candidate.get('radius_two_witnesses',[])]
        if candidate.get('radius_three_witness'):witnesses.append(candidate['radius_three_witness']);counters['radius3_counterexamples']+=1
        counters['radius2_counterexamples']+=len(candidate.get('radius_two_witnesses',[]))
        for witness in witnesses:
            word=witness['word'];energy=int(E[index[word],col])
            if word in zero_set or energy!=witness['energy']or energy>0:raise ValueError('neighborhood witness failed independent monomial replay')
            known.add(word)
        global_query=candidate.get('global_MILP_query',{})
        if global_query.get('word')is not None:
            word=global_query['word'];energy=int(E[index[word],col]);parent_energy=int(design([word],n)[0]@np.asarray(parent,dtype=np.int64))
            if energy>0 or energy!=global_query['candidate_energy']or parent_energy<1 or parent_energy!=global_query['parent_energy']:raise ValueError('global counterexample failed exact replay')
            known.add(word);counters['global_counterexamples']+=1
    if known!=set(all_words):raise ValueError('repair cut history contains unaccounted or lost words')
    if data.get('coefficients'):
        q=exact_point(data['coefficients'],n,Z,data['cap'])
        if np.any(F@q<1):raise ValueError('final finite candidate violates a retained constraint')
    return dict(**counters,all_predecessor_words_preserved=True,retained_words=len(all_words),global_positivity_NOT_proved=True)


def run(kernel,checkpoint,parent,rounding_dirs,repair_dirs,output):
    began=time.monotonic();records=[];rounding={};repairs={};P=json.loads(parent.read_text())['parent_coefficients']
    for folder in rounding_dirs:
        for path in sorted(folder.glob('native*.json')):
            d=json.loads(path.read_text())
            if not d.get('native_basis'):
                records.append(dict(file=path.as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),kind='unresolved_before_rounding',audit=dict(producer_status=d['status'],phase=d.get('phase'),no_integer_point_audited=True)))
                continue
            a=audit_rounding(d,kernel,checkpoint);records.append(dict(file=path.as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),kind='rounding',audit=a))
            rounding[hashlib.sha256(path.read_bytes()).hexdigest()]=d
    for folder in repair_dirs:
        for path in sorted(folder.glob('repair*.json')):
            d=json.loads(path.read_text());digest=hashlib.sha256(path.read_bytes()).hexdigest()
            if d['parent_sha256']!=hashlib.sha256(parent.read_bytes()).hexdigest():raise ValueError('parent source binding changed')
            original=rounding[d['source_sha256']];previous=repairs.get(d.get('resumed_from_sha256'))
            if d.get('resumed_from_sha256')and previous is None:raise ValueError('repair predecessor missing from independent audit')
            a=audit_repair(d,original,previous,P);records.append(dict(file=path.as_posix(),sha256=digest,kind='repair',audit=a));repairs[digest]=d
            atomic_json(output,dict(status='native_metric_history_audit_in_progress',records=records))
    report=dict(status='native_metric_complete_submitted_history_independently_replayed',records=records,
                seconds=time.monotonic()-began,global_positivity_or_catalog_entry_NOT_proved=True)
    atomic_json(output,report);print(report['status'],len(records),report['seconds'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','checkpoint','parent','output'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--rounding-dirs',type=Path,nargs='+',required=True);parser.add_argument('--repair-dirs',type=Path,nargs='+',required=True)
    a=parser.parse_args();run(a.kernel,a.checkpoint,a.parent,a.rounding_dirs,a.repair_dirs,a.output)
