"""Compose TWO complete word counters with exact original-truth joins."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.current_care_technology import pack
from compiler.count_word_join import old_cover_table,find_against,add
from compiler.streamed_sequential_count_lift import construct_word,attach
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,verify_shared_leaf_certificate


def grammar(forms,arity):
    """WLOG reflect only nonfirst inputs; retain all compatible shifts."""
    seen=set();maximum=(1 << (arity+1))-1;shift=maximum-3*arity
    for indices in combinations(range(len(forms)),arity):
        for reflection in range(1 << (arity-1)):
            parts=[forms[indices[0]],*[([3-forms[i][0],*[-v for v in forms[i][1:]]]
                if reflection >> j&1 else forms[i]) for j,i in enumerate(indices[1:])]]
            total=[sum(v) for v in zip(*parts)]
            for offset in range(shift+1):
                f=total.copy();f[0]+=offset
                canonical=min(tuple(f),(maximum-f[0],*[-v for v in f[1:]]))
                if canonical in seen:continue
                seen.add(canonical)
                yield canonical,indices,reflection,offset


def compile_pair(state,c,forms,oldmask,words):
    truth=c['carry'];blocks=[];modes=[];heads_used=0
    for entry in words:
        f=entry['form'];bits=entry['bits'];S=c['A']@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S >= 1 << (bits+1))):raise ValueError('joined word lost complete original range')
        for j in range(bits):
            if entry['mode'] >> j&1:truth^=pack((S >> (j+1))&1)
        blocks.append(dict(form=[*f,*([0]*heads_used)],weights=[2 << j for j in range(bits)]))
        modes.extend('carry' if entry['mode'] >> j&1 else 'orbit' for j in range(bits));heads_used+=bits
    for i,f in enumerate(forms):
        if not oldmask >> i&1:continue
        S=c['A']@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S>3)):raise ValueError('joined retained count lost original integer range')
        truth^=pack(S//2);blocks.append(dict(form=[*f,*([0]*heads_used)],weights=[2]))
        modes.append('carry');heads_used+=1
    rem,phase=c['affine'].reduce(truth)
    if rem or heads_used>8:raise ValueError('joined words failed literal carry or total physical budget')
    point=attach(state['leaf'],construct_word(state['leaf'],blocks,[phase >> i&1 for i in range(c['A'].shape[1])],modes))
    point['verification']=verify_shared_leaf_certificate(point)
    return point


def run(output,*,resume_mixed=False):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<10
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh source and exact word join/compiler controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    source=ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json';saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['source_fingerprint']!=CURRENT_FP:
        raise ValueError('prior-count bank lost epoch binding')
    bank={r['prefix_index']:r['prefix_form'] for r in saved['cases']}
    if set(bank)!=set(range(34)):raise ValueError('complete34count bank required')
    forms=[bank[i] for i in range(34)];old=[]
    for f in forms:
        S=c['A']@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S>3)):raise ValueError('old bank lost full integer range')
        old.append(c['affine'].reduce(pack(S//2))[0])
    raw=BinarySpan(tuple(old));frame=BinarySpan(tuple(v[0] for _,v in sorted(raw.basis.items())))
    coords=[frame.reduce(v)[1] for v in old];oldtable=old_cover_table(coords,4)
    target_outside,target_inside=frame.reduce(c['affine'].reduce(c['carry'])[0])
    resume_prefix=0;previous=None
    if resume_mixed:
        previous_path=ROOT/'research_results/compact_campaign_20261001/round2420/two_words.json'
        previous=json.loads(previous_path.read_bytes())
        if (previous['source_catalog_sha256']!=EXPECTED or previous['source_fingerprint']!=CURRENT_FP
                or previous['source_bank_sha256']!=sha(source) or not previous['complete_two_word2_scan']
                or previous['complete_mixed_word2_word3_scan'] or previous['useful_candidate'] is not None
                or previous['word3_records_queried']!=7*previous['word3_forms']):
            raise ValueError('exact source-bound unfinished mixed-word prefix required')
        resume_prefix=previous['word3_forms']
    report=dict(status='two_word_exact_join_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],source_bank_sha256=sha(source),word2_forms=0,word2_records=0,word3_forms=0,
        word3_records_queried=0,complete_two_word2_scan=False,complete_mixed_word2_word3_scan=False,
        exact_word2_table_records=0,exact_outside_buckets=0,maximum_stored_word_records=20000,
        useful_candidate=None,catalog_mutated=False,
        scope='TWOcompleteparallelwordcells:2+2bitswith<=4oldcounts,then2+3bitswith<=3oldcounts. '
              'FULLoriginaltruthremaindersandALLinsidekeys,notprojectedhashes. '
              'Bothwordrootsnonnegative,total<=8heads. NotallwordformsorallQUBOs.')
    atomic_json(output,report);table={}
    if resume_mixed:
        report.update(resume_source_sha256=sha(previous_path),already_tested_word3_prefix=resume_prefix,
            word3_forms=resume_prefix,word3_records_queried=7*resume_prefix)
    def records(f,bits):
        S=c['A']@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S >= 1 << (bits+1))):raise ValueError('word grammar range failure')
        reduced=[frame.reduce(c['affine'].reduce(pack((S >> j)&1))[0]) for j in range(1,bits+1)]
        for mode in range(1,1 << bits):
            outside=inside=0
            for j,(r,w) in enumerate(reduced):
                if mode >> j&1:outside^=r;inside^=w
            yield dict(form=f,bits=bits,mode=mode,outside=outside,inside=inside)
    def save(point,match):
        child=compile_pair(state,c,forms,match['old_mask'],[match['other'],point])
        path=output.parent/'private65536.json';atomic_json(path,child)
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
            fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
            words=[{k:r[k] for k in ('form','bits','mode')} for r in (match['other'],point)],
            selected_old_mask=match['old_mask'],fresh_typed_complete_unit_certificate_replayed=True,
            independent_admission_STILL_required=True)
        atomic_json(output,report)
    for f,*_ in grammar(forms,2):
        report['word2_forms']+=1
        for point in records(f,2):
            report['word2_records']+=1
            match=find_against(table,point['outside'],point['inside'],target_outside,target_inside,oldtable,maximum_old=4)
            if match is not None:save(point,match);break
            if add(table,point):report['exact_word2_table_records']+=1
            if report['exact_word2_table_records']>20000:raise ValueError('word2 exact join table RAM guard reached')
        if report['useful_candidate']:break
    else:report['complete_two_word2_scan']=True
    report['exact_outside_buckets']=len(table);atomic_json(output,report)
    if previous is not None and (report['exact_word2_table_records']!=previous['exact_word2_table_records']
            or report['exact_outside_buckets']!=previous['exact_outside_buckets']):
        raise ValueError('fresh complete word2 table differs from the saved continuation frame')
    print('TWO_WORD2',report['word2_forms'],report['exact_word2_table_records'],report['complete_two_word2_scan'],flush=True)
    if report['useful_candidate'] is None:
        scan=time.monotonic()
        for index,(f,*_) in enumerate(grammar(forms,3)):
            if index<resume_prefix:continue
            if time.monotonic()-scan>125:break
            report['word3_forms']+=1
            for point in records(f,3):
                report['word3_records_queried']+=1
                match=find_against(table,point['outside'],point['inside'],target_outside,target_inside,oldtable,maximum_old=3)
                if match is not None:save(point,match);break
            if report['useful_candidate']:break
        else:report['complete_mixed_word2_word3_scan']=True
    report.update(status='VERIFIED_private65536_NEEDS_independent_admission' if report['useful_candidate'] else
        'two_word_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private word join changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--resume-mixed',action='store_true');args=p.parse_args()
    run(args.output.resolve(),resume_mixed=args.resume_mixed)
