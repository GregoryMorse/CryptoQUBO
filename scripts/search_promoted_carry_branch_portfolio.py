"""Look ahead across alternative feasible four-cell parent constructions.

The first valid parent is not necessarily extendible. Enumerate distinct
four-scalar XOR decompositions from the verified technology quotient,then
test their NEXT carry with the same small solver-free compiler. This is a
bounded branch portfolio,not exhaustive over physical realizations or radices.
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


def four_scalar_portfolio(target,bank,*,limit=64,deadline=None,maximum_pairs=1500000):
    """Keep ALL pair representatives;one representative suffices only for SAT."""
    if not 1<=limit<=256 or not 1<=maximum_pairs<=1500000:raise ValueError('finite pair/portfolio limits required')
    items=[(r,t) for r,t in bank.items() if t.cost==1];pairs={};count=0
    for i,(a,ta) in enumerate(items):
        for j in range(i+1,len(items)):
            count+=1
            if count>maximum_pairs:return [],dict(status='pair_memory_guard',pairs=count-1)
            if count%4096==0 and deadline is not None and time.monotonic()>=deadline:
                return [],dict(status='deadline',pairs=count)
            pairs.setdefault(a^items[j][0],[]).append((i,j))
    result=[];seen=set()
    for value,lefts in pairs.items():
        other=target^value
        if value>=other or other not in pairs:continue
        for a,b in lefts:
            for c,d in pairs[other]:
                if len({a,b,c,d})!=4:continue
                key=tuple(sorted((a,b,c,d)))
                if key in seen:continue
                seen.add(key);result.append([items[i][1] for i in key])
                if len(result)>=limit:return result,dict(status='portfolio_limit',pairs=count,portfolio_count=len(result))
    return result,dict(status='finite_one_representative_per_coset_portfolio_exhausted',pairs=count,portfolio_count=len(result))


def run(sources,output,*,shard=0,seconds=150,portfolio_limit=64):
    if shard not in (0,1) or not 1<=seconds<=180:raise ValueError('finite two-shard branch experiment required')
    started=time.monotonic();deadline=started+seconds
    source=next(s for s in json.loads(sources.read_text())['sources'] if s['modulus']==2048)
    base=audited_active_core(source,deadline=deadline);g=promoted_geometry(base)
    bank,alphabet=tile_bank(g,reuse_outputs=True);target=g['span'].reduce(g['carry'])[0]
    portfolio,enum=four_scalar_portfolio(target,bank,limit=portfolio_limit,deadline=deadline)
    result=dict(format='cryptoqubo.promoted-carry-branch-portfolio.v1',source=source,shard=shard,
                enumeration=enum,alphabet=alphabet,records=[],best_verified_chain=None,
                public_catalog_mutated=False,uniform_linear_compiler_proved=False,
                global_leaf_UNSAT_claimed=False,status='running')
    def save():
        result['seconds']=time.monotonic()-started;atomic_json(output,result)
    for index in range(shard,len(portfolio),2):
        if deadline-time.monotonic()<1:result['status']='deadline';break
        tiles=portfolio[index];child=compile_core(g,tiles);parent_audit=audit_step(base,[asdict(t) for t in tiles],child)
        next_g=promoted_geometry(child);next_target=next_g['span'].reduce(next_g['carry'])[0]
        next_bank,next_alphabet=tile_bank(next_g,reuse_outputs=True)
        added,decision=weighted_sum(next_target,next_bank,deadline=deadline)
        if added is None and deadline-time.monotonic()>1:
            added,nested=nested_two_cells(next_g['columns'],next_g['span'],next_target,
                                           rows=len(next_g['words']),deadline=deadline)
            decision=dict(parallel=decision,nested=nested)
        row=dict(index=index,parent_tiles=[asdict(t) for t in tiles],parent_compiled_core=child,
                 parent_verification=parent_audit,next_alphabet=next_alphabet,next_decision=decision,
                 status='verified_finite_two_step_chain' if added is not None else 'no_next_lift_in_grammar')
        if added is not None:
            grandchild=compile_core(next_g,added);checked=audit_step(child,[asdict(t) for t in added],grandchild)
            row.update(next_tiles=[asdict(t) for t in added],next_compiled_core=grandchild,next_verification=checked)
            result['best_verified_chain']=row;result['status']='verified_finite_two_step_chain'
        result['records'].append(row);save()
        print(dict(index=index,parent_vars=parent_audit['disjoint_variables'],next_status=row['status'],
                   next_vars=row.get('next_verification',{}).get('disjoint_variables')),flush=True)
        if added is not None:break
    else:result['status']='finite_portfolio_shard_finished'
    save();return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--shard',type=int,choices=(0,1),required=True)
    p.add_argument('--seconds',type=float,default=150);p.add_argument('--portfolio-limit',type=int,default=64)
    a=p.parse_args();run(a.sources,a.output,shard=a.shard,seconds=a.seconds,portfolio_limit=a.portfolio_limit)
