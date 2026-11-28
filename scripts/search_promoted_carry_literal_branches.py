"""Test physical literal realizations BEFORE widening the carry budget.

Different literal realizations share the present affine carry coset but
need not have the same next integer carry. Search a finite physical parent
tree,not just one representative per affine coset. This is not all radices.
"""
from dataclasses import asdict
from itertools import product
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
from scripts.probe_promoted_orbit_nested_carry import physical_tile
from scripts.search_promoted_carry_branch_portfolio import four_scalar_portfolio
from scripts.audit_promoted_orbit_carry_chain import audit_step
from scripts.polish_streaming_fixed_leaf import atomic_json


def literal_shape(tile):
    if tile.kind=='reused_vector3x2':
        inputs=tile.inputs[:3];table=tuple(v >> 1 for v in tile.output_words)
    elif tile.kind in ('and','majority'):
        inputs=tile.inputs;table=tile.output_words
    else:raise ValueError('this finite physical phase scan needs one primitive literal output')
    k=len(inputs)
    for kind in ('and','majority'):
        if k!=(2 if kind=='and' else 3):continue
        for phase in product((0,1),repeat=k):
            expected=[]
            for w in range(1 << k):
                bits=[(w >> i & 1)^p for i,p in enumerate(phase)]
                expected.append(int(all(bits)) if kind=='and' else int(sum(bits)>=2))
            if tuple(expected)==tuple(table):return kind,tuple(inputs)
    raise ValueError('technology output is not an AND2/Maj3 literal gate;do not silently discard it')


def literal_variants(tile,columns,rows):
    kind,inputs=literal_shape(tile)
    phases=tuple(product((0,1),repeat=2)) if kind=='and' else tuple((0,*p) for p in product((0,1),repeat=2))
    return tuple(physical_tile(kind,inputs,phase,columns,rows) for phase in phases)


def run(sources,output,*,shard=0,shards=4,seconds=180,phase_limit=256):
    if not 0<=shard<shards<=4 or not 1<=seconds<=200 or not 1<=phase_limit<=256:
        raise ValueError('bounded four-worker literal tree required')
    started=time.monotonic();deadline=started+seconds
    source=next(s for s in json.loads(sources.read_text())['sources'] if s['modulus']==2048)
    base=audited_active_core(source,deadline=deadline);g=promoted_geometry(base)
    bank,alphabet=tile_bank(g,reuse_outputs=True);target=g['span'].reduce(g['carry'])[0]
    families,enum=four_scalar_portfolio(target,bank,limit=64,deadline=deadline)
    tasks=[]
    for family,tiles in enumerate(families):
        variants=[literal_variants(tile,g['columns'],len(g['words'])) for tile in tiles]
        for phase_index,choice in enumerate(product(*(range(len(v)) for v in variants))):
            if phase_index>=phase_limit:break
            tasks.append((family,phase_index,tuple(variants[i][v] for i,v in enumerate(choice))))
    assigned=tasks[shard::shards]
    result=dict(format='cryptoqubo.promoted-carry-physical-literal-tree.v1',source=source,
                shard=shard,shards=shards,family_enumeration=enum,total_phase_tasks=len(tasks),
                assigned_phase_tasks=len(assigned),tested=[],best_verified_chain=None,status='running',
                no_reuse_next_alphabet_used_for_speed=True,public_catalog_mutated=False,
                uniform_linear_compiler_proved=False,global_leaf_UNSAT_claimed=False,
                scope='Only these two four-state parent decompositions and their literal realizations,then the direct/vectorcost4 next-carry grammar. Not all parents or circuits.')
    def save():result['seconds']=time.monotonic()-started;atomic_json(output,result)
    save()
    for family,phase_index,tiles in assigned:
        if deadline-time.monotonic()<1:result['status']='deadline';break
        child=compile_core(g,tiles);next_g=promoted_geometry(child)
        next_target=next_g['span'].reduce(next_g['carry'])[0]
        next_bank,_=tile_bank(next_g,reuse_outputs=False)
        added,decision=weighted_sum(next_target,next_bank,deadline=deadline)
        row=dict(family=family,phase_index=phase_index,decision=decision,
                 status='verified_two_step_chain' if added is not None else 'no_next_carry_in_grammar')
        if added is not None:
            parent_audit=audit_step(base,[asdict(t) for t in tiles],child)
            grandchild=compile_core(next_g,added);next_audit=audit_step(child,[asdict(t) for t in added],grandchild)
            row.update(parent_tiles=[asdict(t) for t in tiles],parent_compiled_core=child,parent_verification=parent_audit,
                       next_tiles=[asdict(t) for t in added],next_compiled_core=grandchild,next_verification=next_audit)
            result['best_verified_chain']=row;result['status']='verified_two_step_chain'
        result['tested'].append(row);save()
        if added is not None:
            print(dict(family=family,phase=phase_index,variables=next_audit['disjoint_variables'],metrics=next_audit['metrics']),flush=True);break
    else:result['status']='assigned_finite_literal_tree_finished'
    save();print(dict(status=result['status'],tested=len(result['tested']),seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--shard',type=int,required=True)
    p.add_argument('--shards',type=int,default=4);p.add_argument('--seconds',type=float,default=180)
    p.add_argument('--phase-limit',type=int,default=256);a=p.parse_args()
    run(a.sources,a.output,shard=a.shard,shards=a.shards,seconds=a.seconds,phase_limit=a.phase_limit)
