"""Solver-free three-current-counts plus free-wire centered bridge templates."""
from pathlib import Path
from itertools import combinations,product
import argparse
import copy
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.non_dyadic_count_packets import three_count_adjacent_packet,zero_codes
from compiler.binary_count_packets import coordinates_if_in_span
from compiler.zero_chart_dyadic_lift import chart
from compiler.majority_polarity_ports import orbit_wires
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.scan_non_dyadic_count_packets import propose
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,
    verify_shared_leaf_certificate,inverse_leaf_fingerprint)


def run(output,modulus):
    if(output.exists()or modulus not in(16384,32768)
       or sha(SHARED_CATALOG)!='d9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'):
        raise ValueError('fresh exact current three-count packet scan required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if(sum(int(s.get('tests',0))for s in suites)<6
       or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped'))):
        raise ValueError('all scalar/packed count controls must pass')
    started=time.monotonic();leaf=compile_shared_inverse_leaf(modulus);payload=leaf['affine_port_lift']
    parent=copy.deepcopy(payload['parent']);parent['verification']=verify_shared_leaf_certificate(parent)
    zeros,columns,_=chart(parent);words=np.asarray(zeros,dtype=np.uint64);n=parent['variables']
    B=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    A=np.column_stack((np.ones(len(B),dtype=np.int64),B));full=(1<<len(B))-1
    values=[A@np.asarray(f,dtype=np.int64)for f in payload['forms']]
    if any(np.any((v<0)|(v>3))or 2*f[0]+sum(f[1:])!=3 for f,v in zip(payload['forms'],values)):
        raise ValueError('three-count grammar requires exact centered old0..3 counts')
    span=BinarySpan((full,*columns,*(bit_column(v//2)for v in values)))
    if len(span.basis)!=n+1+len(values):raise ValueError('affine/old-state columns must be independent')
    base_counts=[dict(form=list(f),low=bit_column(v&1),high=bit_column(v//2))for f,v in zip(payload['forms'],values)]
    wires={};source_hashes={}
    def add_wire(form):
        if(len(form)!=n+1 or any(type(v)is not int for v in form)or sum(map(abs,form))>=2**20):
            raise ValueError('bounded aligned exact Boolean wire required')
        truth=A@np.asarray(form,dtype=np.int64)
        if np.any((truth!=0)&(truth!=1)):raise ValueError('wire is not Boolean on all actual parent zeros')
        if 2*form[0]+sum(form[1:])!=1:return
        for f,t in((form,truth),([1-form[0],*[-v for v in form[1:]]],1-truth)):
            wires.setdefault(tuple(f),dict(form=f,truth=bit_column(t)))
    if modulus==32768:
        source=ROOT/'research_results/compact_campaign_20261001/round2086/cosets.json'
        if sha(source)!='1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac':
            raise ValueError('reviewed finite Boolean readout bank changed')
        saved=json.loads(source.read_bytes())
        if saved['parent_fingerprint']!=inverse_leaf_fingerprint(parent):raise ValueError('wire bank belongs to a different parent')
        source_hashes[str(source.relative_to(ROOT))]=sha(source)
        for row in saved['wires']:add_wire(list(row['form']))
    else:
        available,added,audit=orbit_wires(parent,list(map(int,words)))
        for port in(*available,*added):
            form=[port['form']['constant']]+[0]*n
            for i,w in port['form']['terms']:form[i+1]+=w
            add_wire(form)
    if len(wires)>320:raise ValueError('finite reviewed wire-bank guard reached')
    wire_list=list(wires.values());declared=len(list(combinations(range(len(values)),3)))*4*len(wire_list)*4
    report=dict(status='three_count_bridge_scan_running',modulus=modulus,source_catalog_sha256=sha(SHARED_CATALOG),
        source_fingerprint=inverse_leaf_fingerprint(leaf),parent_fingerprint=inverse_leaf_fingerprint(parent),
        source_files_sha256=source_hashes,complete_parent_rows=len(B),current_count_forms=len(values),
        oriented_Boolean_wires=len(wire_list),declared_grammar_checks=declared,checks=0,duplicate_reflections_skipped=0,
        range_valid=0,affine_old_span_matches=0,productive=0,best=None,proposal=None,complete=False,
        grammar='Sum of THREE DISTINCT CURRENT count forms (all complements),plus ONE wire from THIS finite bank (both polarities),plusq-4,outputs(q,q+1) forq2..5. Global S->2q+2-S normalizes first count orientation. Any physical affine phase and any3+ old-state retirement tested.',
        winner_selection='Maximum retired count,then form maxabs/L1 proxy. Not a global coefficient or variable optimum. Only the selected winner undergoes full arithmetic/gauge replay.',
        catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report);search_started=time.monotonic();seen=set();best_score=None
    stopped=False
    for triple in combinations(range(len(values)),3):
        for flips in product((0,1),repeat=2):
            chosen=[]
            for j,flip in zip(triple,(0,*flips)):
                item=base_counts[j]
                chosen.append(item if not flip else dict(form=[3-item['form'][0],*[-v for v in item['form'][1:]]],
                    low=item['low']^full,high=item['high']^full))
            count_form=[sum(item['form'][j]for item in chosen)for j in range(n+1)]
            for wire_index,wire,gap in((i,w,q)for i,w in enumerate(wire_list)for q in(2,3,4,5)):
                if time.monotonic()-search_started>45:stopped=True;break
                report['checks']+=1
                form=list(a+b for a,b in zip(count_form,wire['form']));form[0]+=gap-4;form=tuple(form)
                reflected=(2*gap+2-form[0],*[-v for v in form[1:]])
                key=(gap,min(form,reflected))
                if key in seen:report['duplicate_reflections_skipped']+=1;continue
                seen.add(key)
                parity,bad=three_count_adjacent_packet(*(v for item in chosen for v in(item['low'],item['high'])),wire['truth'],full,gap=gap)
                if bad:continue
                report['range_valid']+=1
                word=coordinates_if_in_span(span.basis,parity)
                if word is None:continue
                report['affine_old_span_matches']+=1
                selected=[j for j in range(len(values))if word>>(n+1+j)&1]
                if len(selected)<3:continue
                report['productive']+=1
                score=(-len(selected),gap*(gap+1),max(map(abs,form)),sum(map(abs,form)),form)
                if best_score is None or score<best_score:
                    best_score=score
                    report['best']=dict(count_indices=list(triple),count_complements=[0,*flips],wire_index=wire_index,gap=gap,
                        form=list(form),selected=selected,affine_delta=[word>>j&1 for j in range(n+1)])
            if stopped:break
        if stopped:break
    report['complete']=not stopped
    if report['best']is not None:
        best=report['best'];form=best['form'];S=A@np.asarray(form,dtype=np.int64)
        target=(sum(v//2 for j,v in enumerate(values)if j in best['selected'])+A@np.asarray(best['affine_delta']))%2
        gap=best['gap'];parities={}
        for s in set(map(int,S)):
            codes=zero_codes(s,(gap,gap+1))
            if not codes:raise ValueError('three-count winner has a missing integer output code')
            parities[s]=next(iter({c.bit_count()%2 for c in codes}))
        if(2*form[0]+sum(form[1:])!=2*gap+2
           or not np.array_equal(np.asarray([parities[int(s)]for s in S]),target)):
            raise ValueError('packed three-count winner failed independent integer full-care replay')
        report['proposal']=propose(parent,payload,best['selected'],form,(gap,gap+1),best['affine_delta'],words)
    report.update(status='finite_three_count_bridge_scan_finished',seconds=time.monotonic()-started,
                  scan_seconds=time.monotonic()-search_started,unique_reflection_classes=len(seen))
    atomic_json(output,report)
    print('THREE_COUNT_BRIDGE',modulus,'checks',report['checks'],'range_valid',report['range_valid'],
          'productive',report['productive'],'complete',report['complete'],'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output.resolve(),a.modulus)
