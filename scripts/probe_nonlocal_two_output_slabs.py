"""Seek a3->2 count replacement with fully nonlocal output bits."""
from pathlib import Path
import argparse
import itertools
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.two_output_count_slab import spectral_directions,fit_slab,verify_slab_form
from compiler.affine_count_circuit import literal
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,trade_gauge=False,complement_labels=False):
    if output.exists():raise ValueError('fresh immutable nonlocal slab scout required')
    source=ROOT/'research_results/compact_campaign_20261001/round1964/compact.json'
    if sha(source)!='ca2a4416ae2893fb2b25a7fa0d26f090472d70a98423d21ede781d404a79cf23':
        raise ValueError('reviewed carry source changed')
    child=json.loads(source.read_bytes())['records'][1]['candidate'];parent=child['affine_port_lift']['parent']
    proof=verify_shared_leaf_certificate(parent);words=np.asarray(proof['all_zero_words'],dtype=np.uint64)
    B=((words[:,None]>>np.arange(parent['variables'],dtype=np.uint64))&1).astype(np.int64)
    columns=[];cells=child['affine_port_lift']['cells']
    for cell in cells:
        total=np.zeros(len(B),dtype=np.int64)
        for j,p in enumerate(cell['inputs']):
            p=literal(p,cell['phase']>>j&1);values=np.full(len(B),p['constant'],dtype=np.int64)
            for i,v in p['terms']:values+=v*B[:,i]
            if np.any((values!=0)&(values!=1)):raise ValueError('non-Boolean source count input')
            total+=values
        columns.append(total//2)
    support=[{i for p in c['inputs']for i,_ in p['terms']}for c in cells]
    groups=sorted(itertools.combinations(range(7),3),key=lambda g:(len(set.union(*(support[i]for i in g))),g))
    gauges=[]
    if trade_gauge:
        oldpath=ROOT/'research_results/compact_campaign_20261001/round1962/flat32768.json'
        old=json.loads(oldpath.read_bytes())['candidate']
        from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
        if inverse_leaf_fingerprint(old['affine_port_lift']['parent'])!=inverse_leaf_fingerprint(parent):
            raise ValueError('trade gauge uses a different arithmetic parent')
        delta=[a^b for a,b in zip(old['affine_port_lift']['phase'],child['affine_port_lift']['phase'])]
        oldcolumns=[]
        for cell in old['affine_port_lift']['cells']:
            total=np.zeros(len(B),dtype=np.int64)
            for j,p in enumerate(cell['inputs']):
                p=literal(p,cell['phase']>>j&1);values=np.full(len(B),p['constant'],dtype=np.int64)
                for i,v in p['terms']:values+=v*B[:,i]
                if np.any((values!=0)&(values!=1)):raise ValueError('trade cell input not Boolean')
                total+=values
            oldcolumns.append(total//2)
        values=(delta[0]+B@np.asarray(delta[1:],dtype=np.int64))%2
        if not np.array_equal(values,(sum(oldcolumns)%2)^(sum(columns)%2))or sum(delta[1:])%2!=1:
            raise ValueError('exact8-to7 trade gauge identity or odd symmetry failed')
        gauges.append((dict(kind='verified8_to7_trade_phase',coefficients=delta,source_sha256=sha(oldpath)),values))
    cases=[]
    for descriptor,gauge_values in gauges:
        for group in groups:
            for polarity in((0,1)if complement_labels else(0,)):
                cases.append((group,descriptor,gauge_values,polarity))
    for group in groups:
        frequency={i:sum(i in support[j]for j in group)for i in set.union(*(support[j]for j in group))}
        for gauge in sorted(frequency,key=lambda i:(-frequency[i],i))[:3]:
            for polarity in((0,1)if complement_labels else(0,)):
                cases.append((group,dict(kind='physical_axis',axis=gauge),B[:,gauge],polarity))
    report=dict(status='nonlocal_two_output_slab_scout_running',source_sha256=sha(source),cases=[],winner=None,
        output_truth_tables_NOT_prescribed=True,public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    start=time.monotonic();deadline=start+90;integer_calls=0
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for group,gauge,gauge_values,polarity in cases:
            if time.monotonic()>=deadline:break
            target=(sum(columns[i]for i in group)%2)^gauge_values^polarity
            for number,direction in enumerate(spectral_directions(B,target)):
                if time.monotonic()>=deadline:break
                row=dict(group=list(group),odd_output_gauge=gauge,output_constant_polarity=polarity,spectral_direction_index=number)
                result=fit_slab(B,target,direction,seconds=.3)
                if result['status']=='real_slab_found_integer_recovery_needed'and integer_calls<8:
                    integer_calls+=1;result=fit_slab(B,target,direction,seconds=.3,environment=env,integer_seconds=2)
                row['fit']=result;report['cases'].append(row)
                if result['form']is not None:
                    if not verify_slab_form(B,target,tuple(result['form'])):raise ValueError('nonlocal slab lost full integer count identity')
                    report['winner']=row|dict(predicted_physical_variables=43,status='exact_nonlocal3_to2_count_REQUIRES_compilation')
                    break
            if report['winner']is not None:break
    report.update(status='finite_nonlocal_two_output_slab_scout_finished',seconds=time.monotonic()-start,
        integer_recovery_calls=integer_calls,negative_directions_NOT_exact_infeasibility=True,
        verified_trade_gauge_enabled=trade_gauge,both_output_label_polarities_tried=complement_labels)
    atomic_json(output,report)
    print('NONLOCAL_TWO_OUTPUT_SLAB',report['winner'],'cases',len(report['cases']),'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--trade-gauge',action='store_true');p.add_argument('--complement-labels',action='store_true')
    a=p.parse_args();run(a.output,a.trade_gauge,a.complement_labels)
