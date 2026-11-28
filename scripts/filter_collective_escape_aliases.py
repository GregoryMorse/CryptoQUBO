"""Exact SINGLE-option pruning conditional on old common energy>=1.

These cuts are invalid without that positive-energy context. No ordinary
unconditioned alias master or catalog is mutated. Every tested option varies
only the fixed evidenced10-state window; other windows/charts are unrestricted.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(master,face_proof,output,*,seconds=80):
    if not 10<=seconds<=120:raise ValueError('finite conditional single-alias filter required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(master.read_text());face=json.loads(face_proof.read_text())
    face_hash=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if data['source_face_sha256']!=face_hash:raise ValueError('different frozen face')
    base=face['core_decoder'];mask=(1<<base['width'])-1
    positive=sorted({w for a in data['representatives'] for w in (a,mask^a)})
    fixed=set(face['zero_face']['selected_zero_words'])-set(positive);records=[];groups=[]
    report=dict(format='cryptoqubo.conditional-escape-alias-unit-filter.v1',status='filtering',records=records,groups=groups,
        source_master_sha256=hashlib.sha256(master.read_bytes()).hexdigest(),source_face_sha256=face_hash,
        positive_word_context=positive,fixed_zero_words=sorted(fixed),public_catalog_mutated=False,
        cuts_VALID_ONLY_IF_every_context_word_has_energy_at_least1=True,
        no_general_leaf_infeasibility_or_uniform_compiler_claim=True)
    def save():report.update(seconds=time.monotonic()-started,options_checked=len(records));atomic_json(output,report)
    save()
    for index,(domain,selectors) in enumerate(zip(data['domains'],data['selector_groups'])):
        remaining=[];group=dict(index=index,original=len(domain),remaining=remaining);groups.append(group)
        for w,v in zip(domain,selectors):
            if time.monotonic()>=deadline:report['status']='partial_deadline';save();return report
            case=dict(base,selected=tuple(sorted(fixed|{w,mask^w})))
            proof=find_parity_cube_obstruction(case,maximum_triples=500000,maximum_width=25,
                origins=(w,mask^w),require_all_invalid=False,positive_words=positive)
            row=dict(group=index,word=w,selector=v,proof=proof);records.append(row)
            if proof:
                replay_farkas(case,proof,positive_words=positive)
                unknown={a for a,weight in proof['zero_word_weights'] if weight and a not in fixed}
                if not unknown or not unknown<={w,mask^w}:raise ValueError('unit proof depends on another option')
                row['conditional_clause']=[-v]
            else:remaining.append(w)
            if len(records)%16==0:save()
        group['surviving']=len(remaining);save()
    report['status']='complete_conditional_unit_filter';save()
    print(dict(status=report['status'],checked=len(records),survivors=[g['surviving'] for g in groups],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('master','face-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);a=p.parse_args();run(a.master,a.face_proof,a.output,seconds=a.seconds)
