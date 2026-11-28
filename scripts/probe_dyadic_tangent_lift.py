"""Exact next-width screens using two independent affine radix shifts."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.dyadic_tangent_lift import (
    stage,combine,fringe_branches,recognize,recognize_hub_five,recognize_hub_six,recover,construct,attach,verify,
)
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(m,output,seconds,catalog,*,three=False,four=False,parent_report=None,hub=None,hub_six=False,mixed_hub=None,fringe=False,native_mixed=False,care_counts=False,native_pure=False,alternate_hub=None,care_warm=None,split_resume=None):
    if output.exists() or not 5<=seconds<=(130 if native_mixed else 100):raise ValueError('new bounded report required')
    raw=catalog.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    source_report_digest=None
    if parent_report is None:
        parent=next(x for x in json.loads(raw)['entries'] if x['modulus']==m and x['target']==1)
    else:
        source=parent_report.read_bytes()
        source_report_digest=hashlib.sha256(source).hexdigest()
        record=json.loads(source)
        if record['status']!='bounded_tangent_probe_complete' or record['best'] is None:
            raise ValueError('terminal independently auditable positive tangent parent required')
        parent=record['best']['certificate']
        if parent['modulus']!=m or parent['target']!=1:
            raise ValueError('parent source wrong modulus or target')
    data=certified_chart(parent)
    data['modulus']=m
    r=m.bit_length()-1
    report=dict(status='running',modulus=m,next_modulus=2*m,source_catalog_sha256=digest,
        source_parent_report_sha256=source_report_digest,
        parent_fingerprint=inverse_leaf_fingerprint(parent),parent_variables=parent['variables'],
        complete_parent_unit_pairs=len(data['B']),attempts=[],best=None)
    if care_warm is not None:
        warm=json.loads(care_warm.read_bytes())
        if warm['parent_fingerprint']!=report['parent_fingerprint'] or warm['status']!='bounded_tangent_probe_complete':
            raise ValueError('warm recipe comes from a different or unfinished parent')
        warm_cells=warm['best']['certificate']['affine_port_lift']['spec']['cells']
        report['warm_source_sha256']=hashlib.sha256(care_warm.read_bytes()).hexdigest()
    if split_resume is not None:
        raw_resume=split_resume.read_bytes(); prior=json.loads(raw_resume)
        if (prior['parent_fingerprint']!=report['parent_fingerprint']
                or prior['status']!='bounded_tangent_probe_complete' or len(prior['attempts'])!=1):
            raise ValueError('native split resume uses a different or unfinished parent')
        report['resume_source_sha256']=hashlib.sha256(raw_resume).hexdigest()
    atomic_json(output,report)
    started=time.monotonic()
    best=None
    stages=[]
    for s in range((r+1)//2,r):
        if time.monotonic()-started>=seconds:break
        graph=stage(data,1<<s)
        # The K and packed truth columns suffice after stage verification.
        graph.pop('A',None)
        stages.append(graph)
    full=len(stages)==r-(r+1)//2
    aggregated=three or four or hub is not None or mixed_hub is not None or fringe or care_counts
    search_graphs = [combine(stages)] if aggregated and stages else [
        *([combine(stages)] if len(stages)>1 else []),*stages]
    if fringe:
        search_graphs,report['fringe_parity_census']=fringe_branches(data,stages)
        print('FRINGE',m,report['fringe_parity_census'],flush=True)
    for graph in search_graphs:
        if time.monotonic()-started>=seconds:break
        if care_counts:
            from compiler.care_tangent_counts import recognize as recognize_ranges
            cells,result=recognize_ranges(graph,seconds=min(85,max(5,seconds-(time.monotonic()-started)-1)),
                                         warm_cells=warm_cells if care_warm is not None else None)
        elif mixed_hub is not None:
            from compiler.mixed_tangent_hub import recognize as old_join, recognize_native
            recognize_mixed=recognize_native if native_mixed else old_join
            extra=({'maximum_cells':7,'alternate_hub':alternate_hub}
                   if native_pure or alternate_hub is not None else {})
            if split_resume is not None:
                prior_attempt=prior['attempts'][0]
                for key in ('fringe_parity_class','combined_scales','tangent_rank'):
                    if graph['report'].get(key)!=prior_attempt.get(key):raise ValueError('split resume carry changed')
                extra['resume_attempt']=prior_attempt
            cells,result=recognize_mixed(graph,mixed_hub,
                seconds=min(115 if native_mixed else 92,max(1,seconds-(time.monotonic()-started)-1)),**extra)
        elif hub is not None:
            join=recognize_hub_six if hub_six else recognize_hub_five
            cells,result=join(graph,hub,
                seconds=min(80,max(1,seconds-(time.monotonic()-started)-1)))
        else:
            cells,result=recognize(graph,seconds=max(3,seconds-(time.monotonic()-started)-1) if (three or four) else 3,
                three_trials=55000000 if three else 0,four_bucket=90000 if four else 0)
        row=dict(**graph['report'],**result)
        report['attempts'].append(row)
        if cells is not None and parent['variables']+len(cells)+1<=62:
            recipe=recover(graph,cells)
            point=attach(parent,construct(parent,recipe),recipe)
            metric=metrics(point)
            rank=(point['variables'],metric['maxQ'],metric['nnz'],metric['L1'])
            row['constructed_rank']=rank
            if best is None or rank<best[0]:best=rank,point
        atomic_json(output,report)
        print('TANGENT',m,graph['report'].get('combined_scales',graph['D']),graph['report']['tangent_rank'],result,flush=True)
    if best is not None:
        point=best[1]
        proof=verify(point)
        from sat_qubo.shared_inverse_leaf import verify_shared_leaf
        if point['variables']<=24:
            independent=verify_shared_leaf(point)
            if independent['all_zero_words']!=proof['all_zero_words']:
                raise ValueError('native and typed tangent proofs disagree')
        point['metrics']=metrics(point)
        point['source_variables']=point['variables']
        point['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
        report['best']=dict(rank=best[0],certificate=point)
    report.update(status='bounded_tangent_probe_complete',synthesis_seconds=time.monotonic()-started,
        full_scale_census=full,complete_individual_scale_analysis_requested=not aggregated)
    if hashlib.sha256(catalog.read_bytes()).hexdigest()!=digest:
        raise ValueError('source catalog changed during campaign')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40)
    p.add_argument('--catalog',type=Path,default=SHARED_CATALOG)
    p.add_argument('--three',action='store_true')
    p.add_argument('--four',action='store_true')
    p.add_argument('--fringe',action='store_true',help='admit the odd-width lower scale and separate parity classes')
    p.add_argument('--parent-report',type=Path)
    hubs=p.add_mutually_exclusive_group()
    hubs.add_argument('--hub-five',type=int)
    hubs.add_argument('--hub-six',type=int)
    hubs.add_argument('--mixed-hub',type=int)
    hubs.add_argument('--care-counts',action='store_true')
    p.add_argument('--care-warm',type=Path)
    p.add_argument('--native-mixed',action='store_true')
    p.add_argument('--native-pure-seven',action='store_true')
    p.add_argument('--alternate-hub',type=int)
    p.add_argument('--split-resume-report',type=Path)
    a=p.parse_args()
    if a.native_pure_seven and (not a.native_mixed or a.mixed_hub is None):
        p.error('--native-pure-seven also needs --mixed-hub and --native-mixed')
    if a.alternate_hub is not None and (not a.native_mixed or a.mixed_hub is None or a.native_pure_seven):
        p.error('--alternate-hub needs --mixed-hub and --native-mixed without --native-pure-seven')
    if a.care_warm and not a.care_counts:p.error('--care-warm needs --care-counts')
    if a.split_resume_report and a.alternate_hub is None:p.error('--split-resume-report needs --alternate-hub')
    hub=a.hub_six if a.hub_six is not None else a.hub_five
    run(a.modulus,a.output,a.seconds,a.catalog,three=a.three,four=a.four,
        parent_report=a.parent_report,hub=hub,hub_six=a.hub_six is not None,mixed_hub=a.mixed_hub,
        fringe=a.fringe,native_mixed=a.native_mixed,care_counts=a.care_counts,native_pure=a.native_pure_seven,
        alternate_hub=a.alternate_hub,care_warm=a.care_warm,split_resume=a.split_resume_report)
