"""Attempt a finite branch of uniform-architecture dyadic carry lifts.

Retain the alternative parent's states instead of forcing the minimum-width
4096chart. Every successful stage is independently composition-verified and
persisted before the next stage. Finite transfer is not an all-width theorem.
"""
from dataclasses import asdict
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_promoted_orbit_vector_carry import tile_bank,weighted_sum,compile_core
from scripts.probe_promoted_orbit_nested_carry import nested_two_cells
from scripts.audit_promoted_orbit_carry_chain import audit_step
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(sources,output,*,parent=2048,maximum_exponent=14,seconds=150):
    if parent not in (1024,2048) or not 12<=maximum_exponent<=15 or not 1<=seconds<=180:
        raise ValueError('finite audited parent-chain bounds required')
    started=time.monotonic();deadline=started+seconds
    source=next(s for s in json.loads(sources.read_text())['sources'] if s['modulus']==parent)
    base=audited_active_core(source,deadline=deadline)
    result=dict(format='cryptoqubo.promoted-orbit-finite-carry-chain.v1',source=source,
                steps=[],status='running',maximum_requested_exponent=maximum_exponent,
                public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    while base['modulus']<1 << maximum_exponent:
        if deadline-time.monotonic()<1:result['status']='deadline';break
        g=promoted_geometry(base);target=g['span'].reduce(g['carry'])[0]
        bank,alphabet=tile_bank(g,reuse_outputs=True)
        tiles,decision=weighted_sum(target,bank,deadline=deadline)
        if tiles is None and deadline-time.monotonic()>1:
            tiles,nested=nested_two_cells(g['columns'],g['span'],target,rows=len(g['words']),deadline=deadline)
            decision=dict(parallel=decision,nested=nested)
        step=dict(parent_modulus=base['modulus'],modulus=g['modulus'],alphabet=alphabet,decision=decision,
                  status='finite_carry_identity' if tiles is not None else 'no_constructed_lift')
        if tiles is not None:
            child=compile_core(g,tiles);checked=audit_step(base,[asdict(t) for t in tiles],child)
            step.update(tiles=[asdict(t) for t in tiles],compiled_core=child,verification=checked)
            base=child
        result['steps'].append(step);result['seconds']=time.monotonic()-started
        result['status']='all_requested_finite_lifts_verified' if base['modulus']==1 << maximum_exponent else 'incomplete'
        atomic_json(output,result)
        print(dict(modulus=step['modulus'],status=step['status'],
                   disjoint_variables=step.get('verification',{}).get('disjoint_variables'),
                   metrics=step.get('verification',{}).get('metrics')),flush=True)
        if tiles is None:break
    result['seconds']=time.monotonic()-started;atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--parent',type=int,default=2048)
    p.add_argument('--maximum-exponent',type=int,default=14);p.add_argument('--seconds',type=float,default=150)
    a=p.parse_args();run(a.sources,a.output,parent=a.parent,maximum_exponent=a.maximum_exponent,seconds=a.seconds)
