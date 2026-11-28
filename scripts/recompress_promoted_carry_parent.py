"""Try parity compression on the NEW37-port4096parent,not the old source.

The successful carry compiler supplies a different complete zero chart.
Replace two or three of its four new half-modulus states by parity,then run
the existing exact cube/unbounded LP/integer-recovery backend. Fixed-chart
negatives are scoped;only independently verified positives are candidates.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.audit_promoted_orbit_carry_chain import audit_step
from scripts.search_counted_half_state_merges import parity_case,search
from scripts.polish_streaming_fixed_leaf import atomic_json


def cases(source_report):
    data=json.loads(source_report.read_text());parent=audited_active_core(data['source'])
    proof=audit_step(parent,data['tiles'],data['compiled_core']);base=dict(data['compiled_core'])
    m=base['modulus'];base['parent']=dict(source=proof['shared_leaf'],free_right_weights=(m//8,m//4,m//2))
    half=tuple(i for i,(a,b) in enumerate(zip(base['left_weights'],base['right_weights'])) if a==m//2 and b==0)
    if m!=4096 or base['width']!=21 or len(half)!=4:
        raise ValueError('expected the specific independently proved21-core/37-port alternative')
    return proof,base,tuple(group for size in (3,2) for group in combinations(half,size))


def run(source_report,output,*,shard=0,seconds=90):
    if shard not in (0,1) or not 1<=seconds<=150:raise ValueError('finite new-parent recompression shard required')
    started=time.monotonic();proof,base,groups=cases(source_report);deadline=started+seconds
    result=dict(format='cryptoqubo.promoted-parent-parity-recompression.v1',source_report=source_report.as_posix(),
                source_compositional_audit=proof,shard=shard,groups=groups[shard::2],records=[],
                best_verified_shared_leaf=None,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
                global_leaf_UNSAT_claimed=False,status='running')
    for group in groups[shard::2]:
        if deadline-time.monotonic()<1:result['status']='deadline';break
        case=parity_case(base,group);trial=search(case,min(25.,deadline-time.monotonic()),exact_ray_kernel=True)
        result['records'].append(dict(group=group,selected_words=case['selected'],trial=trial))
        if trial['verified_shared_leaf']:
            result['best_verified_shared_leaf']=trial['verified_shared_leaf'];result['status']='verified_recompressed_shared_leaf'
        result['seconds']=time.monotonic()-started;atomic_json(output,result)
        print(dict(group=group,disjoint_target=trial['target_disjoint_variables'],status=trial['status'],seconds=trial['seconds']),flush=True)
        if result['best_verified_shared_leaf']:break
    else:result['status']='finite_shard_finished'
    result['seconds']=time.monotonic()-started;atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-report',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--shard',type=int,choices=(0,1),required=True)
    p.add_argument('--seconds',type=float,default=90);a=p.parse_args()
    run(a.source_report,a.output,shard=a.shard,seconds=a.seconds)
