"""Recovered count bases -> bit-sliced signatures -> exact free-wire fitting."""
from pathlib import Path
from itertools import combinations_with_replacement,product
import argparse
import copy
import json
import math
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.non_dyadic_count_packets import three_count_middle_signature
from compiler.binary_count_packets import coordinates_if_in_span
from compiler.three_count_wire_completion import context,geometry,witness
from compiler.integer_count_range import prepare
from compiler.zero_chart_dyadic_lift import chart
from scripts.scan_non_dyadic_count_packets import propose
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,
    verify_shared_leaf_certificate,inverse_leaf_fingerprint)


def run(output,modulus):
    if(output.exists()or modulus not in(16384,32768)
       or sha(SHARED_CATALOG)!='d9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh source-pinned recovered-count signature scout required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if(sum(int(s.get('tests',0))for s in suites)<15
       or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped'))):
        raise ValueError('all15 exact scalar/GF2 controls must pass')
    started=time.monotonic();leaf=compile_shared_inverse_leaf(modulus);payload=leaf['affine_port_lift']
    parent=copy.deepcopy(payload['parent']);parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,columns,_=chart(parent);words=np.asarray(zeros,dtype=np.uint64);n=parent['variables']
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));full=(1<<len(B))-1
    old_values=[A@np.asarray(f,dtype=np.int64)for f in payload['forms']]
    if any(np.any((v<0)|(v>3))for v in old_values):raise ValueError('source current count ranges changed')
    old=np.column_stack([v//2 for v in old_values]);affine=BinarySpan((full,*columns))
    span=BinarySpan((full,*columns,*(bit_column(v)for v in old.T)))
    if len(span.basis)!=n+1+len(old_values):raise ValueError('all physical/old affine classes must be independent')
    bank={};source_hashes={}
    def add(form,origin,current=False):
        if(len(form)!=n+1 or any(type(v)is not int for v in form)or sum(map(abs,form))>=2**20
           or 2*form[0]+sum(form[1:])!=3):raise ValueError('aligned centered recovered integer count required')
        form=tuple(form);other=(3-form[0],*[-v for v in form[1:]]);key=min(form,other)
        values=A@np.asarray(key,dtype=np.int64)
        if np.any((values<0)|(values>3)):raise ValueError('recovered count failed complete current-parent range replay')
        if key in bank:
            bank[key]['current']|=current
            return
        code=affine.reduce(bit_column(values//2))[0]
        bank[key]=dict(form=key,complement=(3-key[0],*[-v for v in key[1:]]),low=bit_column(values&1),
            high=bit_column(values//2),code=code,origin=origin,current=current)
    for f in payload['forms']:add(f,'current',True)
    base=ROOT/'research_results/compact_campaign_20261001'
    if modulus==32768:
        source=base/'round2074/bank.json'
        if sha(source)!='aa1ccbba47d9dd7db6086155ee65f094b6b85646daf582ecd6d9ec21b3bc611a':raise ValueError('recovered102-label bank changed')
        saved=json.loads(source.read_bytes())
        if saved['parent_fingerprint']!=inverse_leaf_fingerprint(parent):raise ValueError('count bank uses a different raw parent')
        source_hashes[str(source.relative_to(ROOT))]=sha(source)
        for group in saved['class_pools']:
            for f in group['forms']:add(f,'recovered102')
    else:
        for name,expected in(('round2080/labels16384.json','f7fbdf343e206ea8f66cf110bec7b9aa87e4c664aac6c6a878c1a70f2d73ae4c'),
                              ('round2014/ranges.json','9c31c71f2d75513b8a492cb01b58b251fc4e8a9dde625166cae1286ea4bb89a7')):
            source=base/name
            if sha(source)!=expected:raise ValueError('recovered59-label source changed')
            source_hashes[name]=sha(source)
            for row in json.loads(source.read_bytes())['records']:
                if row['result']['form']is not None:add(row['result']['form'],name)
    fields=list(bank.values())
    if not 3<=len(fields)<=128:raise ValueError('bounded recovered count-bank size required')
    groups={}
    score=lambda i:(max(map(abs,fields[i]['form'])),sum(map(abs,fields[i]['form'])),fields[i]['form'])
    for i,f in enumerate(fields):groups.setdefault(f['code'],[]).append(i)
    representatives=sorted({*(min(indices,key=score)for indices in groups.values()),
                            *(i for i,f in enumerate(fields)if f['current'])})
    problem=prepare(B);ctx=context(problem,old)
    report=dict(status='recovered_signature_scout_running',modulus=modulus,source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf),parent_fingerprint=inverse_leaf_fingerprint(parent),
        source_files_sha256=source_hashes,complete_parent_rows=len(B),current_old_states=len(old_values),
        canonical_count_forms=len(fields),count_classes=len(groups),representative_forms=len(representatives),
        count_bank=[dict(form=list(f['form']),origin=f['origin'],current=f['current'])for f in fields],
        stages=[],unique_sum_reflection_classes=0,signature_span_matches=0,signature_productive=0,
        q2_domain_possible=0,q2_completed_profiles=0,completion_cases=[],height_words_checked=0,
        proposal=None,catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Triples WITHrepetition from THIS recovered count bank,all complements modulo exactsumreflection. q>=3signaturefilter;ANYcenteredinteger-affineBooleanwire,q3..5,q2separate exactgatedgeometry. Not all affinecounts,all parents,two-readoutcells or a uniform compiler.')
    atomic_json(output,report);search_started=time.monotonic();deadline=search_started+120
    seen=set();q2_queue=[];stopped=False
    def complete(profile,gaps,phase_word=None):
        total=np.asarray(profile['form'],dtype=np.int64);U=A@total
        if np.any((U<0)|(U>9)):raise ValueError('canonical sum left its proved0..9 range')
        if phase_word is not None:
            fresh=coordinates_if_in_span(span.basis,bit_column(((3<=U)&(U<=6)).astype(np.int64)))
            if fresh!=phase_word:raise ValueError('packed signature differs from independent integer sum replay')
        for gap in gaps:
            if time.monotonic()>=deadline:return
            result=geometry(ctx,U,gap)
            record=dict(profile=profile,gap=gap,geometry=result,height_enumeration_complete=False,height_words_checked=0)
            report['completion_cases'].append(record)
            if result['status']!='exact_GF2_affine_space':continue
            if not result['productive_old_subsets']:
                record['status']='exact_no3plus_old_subset';continue
            if phase_word is not None and result['possible_old_subsets']!=[phase_word>>(n+1)]:
                raise ValueError('independent output signature and GF2 completion disagree about the retired subset')
            if result['nullity']>12:
                record['status']='large_wire_height_space_NOT_excluded';continue
            candidates=[result['particular']]
            for vector in result['nullspace']:candidates.extend([word^vector for word in tuple(candidates)])
            candidates.sort(key=lambda word:(-(word>>ctx['d']).bit_count(),word))
            for word in candidates:
                if time.monotonic()>=deadline or report['height_words_checked']>=100000:return
                report['height_words_checked']+=1;record['height_words_checked']+=1
                found=witness(ctx,U,gap,word)
                if found is None:continue
                form=total+np.asarray(found['wire_form'],dtype=np.int64);form[0]+=gap-4
                record['winner']=dict(completion_word=word,**found,form=list(map(int,form)))
                report['proposal']=propose(parent,payload,found['selected'],list(map(int,form)),
                    (gap,gap+1),found['affine_delta'],words)
                report['status']='verified_recovered_count_prototype_NEEDS_NEW_ambiguous_certificate'
                return
            record['height_enumeration_complete']=True;record['status']='exact_no_integer_Booleanwire'
    for stage_name,indices in(('class_representatives',representatives),('all_recovered_labels',list(range(len(fields))))):
        stage=dict(name=stage_name,fields=len(indices),raw_checks=0,duplicates=0,complete=False,
                   declared_raw_checks=4*math.comb(len(indices)+2,3))
        report['stages'].append(stage)
        for triple in combinations_with_replacement(indices,3):
            for flips in product((0,1),repeat=2):
                if time.monotonic()-search_started>75 or len(seen)>=1000000:
                    stopped=True;break
                stage['raw_checks']+=1
                parts=[fields[j]['form']if not flip else fields[j]['complement']for j,flip in zip(triple,(0,*flips))]
                raw=tuple(sum(p[i]for p in parts)for i in range(n+1))
                key=min(raw,(9-raw[0],*[-v for v in raw[1:]]))
                if key in seen:stage['duplicates']+=1;continue
                seen.add(key);report['unique_sum_reflection_classes']=len(seen)
                planes=[value^(full if flip else 0)for j,flip in zip(triple,(0,*flips))
                        for value in(fields[j]['low'],fields[j]['high'])]
                G,bad=three_count_middle_signature(*planes,full)
                word=coordinates_if_in_span(span.basis,G)
                productive=word is not None and (word>>(n+1)).bit_count()>=3
                if word is not None:report['signature_span_matches']+=1
                if productive:report['signature_productive']+=1
                if productive or not bad:
                    normalized_flips=[0,*flips]if key==raw else[1,*(1-v for v in flips)]
                    profile=dict(form=list(key),count_indices=list(triple),count_complements=normalized_flips,
                                 stage=stage_name,signature_old_bits=0 if word is None else(word>>(n+1)).bit_count())
                    if not bad:
                        q2_queue.append(profile);report['q2_domain_possible']+=1
                    if productive:
                        complete(profile,(3,4,5),word)
                        if report['proposal']is not None:stopped=True;break
                if stage['raw_checks']%16384==0:atomic_json(output,report)
            if stopped:break
        stage['complete']=not stopped and stage['raw_checks']==stage['declared_raw_checks']
        atomic_json(output,report)
        if stopped:break
    q2_queue.sort(key=lambda p:(-p['signature_old_bits'],max(map(abs,p['form'])),sum(map(abs,p['form'])),p['form']))
    if report['proposal']is None:
        for profile in q2_queue:
            if time.monotonic()>=deadline or len(report['completion_cases'])>=10000:break
            complete(profile,(2,))
            report['q2_completed_profiles']+=1
            if report['q2_completed_profiles']%64==0:atomic_json(output,report)
            if report['proposal']is not None:break
    if report['proposal']is None:
        unresolved=any(c['geometry']['status']=='exact_GF2_affine_space'and c['geometry']['productive_old_subsets']
                       and not c['height_enumeration_complete']for c in report['completion_cases'])
        report['complete']=(all(s['complete']for s in report['stages'])and len(report['stages'])==2
                            and report['q2_completed_profiles']==len(q2_queue)and not unresolved)
        report['status']=('exact_THIS_recovered_bank_one_wire_grammar_exhausted'if report['complete']
                          else'bounded_recovered_signature_scout_unresolved_NOT_infeasibility')
    report.update(seconds=time.monotonic()-started,scout_seconds=time.monotonic()-search_started)
    atomic_json(output,report)
    print('RECOVERED_SIGNATURE_SCOUT',modulus,report['status'],'unique',len(seen),
          'productiveG',report['signature_productive'],'q2',report['q2_completed_profiles'],len(q2_queue),
          'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output.resolve(),a.modulus)
