"""Use the same small carry compiler on independently audited earlier parents.

Source quotient metadata only proposes a slice. Its COMPLETE active cube is
checked with exact integers;all actual zeros,not a guessed teacher,enter the
carry search. Three energy-free high digits are restored only after a new
candidate passes a compositional semantic audit.
"""
from dataclasses import asdict
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_promoted_orbit_vector_carry import tile_bank,weighted_sum,compile_core
from scripts.probe_promoted_orbit_nested_carry import nested_two_cells
from scripts.polish_streaming_fixed_leaf import atomic_json


def audited_active_core(source,*,deadline=None):
    n=source['variables'];m=source['modulus'];q=tuple(source['coefficients'])
    if not 128<=m<=8192 or m&(m-1) or not 1<=n<=28 or source['target']!=1:
        raise ValueError('finite canonical dyadic source required')
    if source['auxiliary_bits'] or any(type(v) is not int for v in q):raise ValueError('exact aux-free source required')
    active={i for i in range(n) if q[i]}
    active.update(i for ij,v in zip(combinations(range(n),2),q[n:-1]) if v for i in ij)
    active=tuple(sorted(active));free=tuple(i for i in range(n) if i not in active)
    if len(free)!=3 or len(active)>25:raise ValueError('three free high digits and a bounded25-bit core required')
    for side in ('left','right'):
        if not source[side+'_offset']%2 or any(w%2 for w in source[side+'_weights']):
            raise ValueError('all decoded values must be odd')
    high=tuple(source['right_weights'][i] for i in free);H=m//8
    if any((source['left_weights'][i]+source['right_weights'][i])%m for i in free):
        raise ValueError('free digits are not opposite shifts')
    if {sum(v*(word >> i & 1) for i,v in enumerate(high))%m for word in range(8)}!=set(range(0,m,H)):
        raise ValueError('free high subgroup is incomplete')
    aliases=tuple((active.index(i),0,1) if i in active else (None,0,0) for i in range(n))
    core=dict(modulus=m,width=len(active),left_offset=source['left_offset'],right_offset=source['right_offset'],
              left_weights=tuple(source['left_weights'][i] for i in active),
              right_weights=tuple(source['right_weights'][i] for i in active),
              seed=restrict_coefficients(q,aliases,len(active)),active_source_axes=active,free_source_axes=free)
    bad,audit=HalfCubeOracle(core).scan(core['seed'],exact=True,deadline=deadline)
    if bad is None:raise TimeoutError('source active cube audit incomplete')
    if bad or audit['status']!='verified':raise ValueError('source active polynomial is not a valid inverse slice')
    selected=tuple(audit['all_zero_words']);labels=set()
    expanded=restrict_coefficients(core['seed'],tuple((i,0,1) for i in active),n)
    if expanded!=q:raise AssertionError('source has an unaccounted free-coordinate term')
    semantic=set()
    for word in selected:
        x=(core['left_offset']+sum(v*(word >> i & 1) for i,v in enumerate(core['left_weights'])))%m
        y=(core['right_offset']+sum(v*(word >> i & 1) for i,v in enumerate(core['right_weights'])))%m
        labels.add(y%H)
        for t in range(8):
            a,b=(x-H*t)%m,(y+H*t)%m
            if a*b%m!=1:raise AssertionError('source free-orbit identity failed')
            semantic.add((a,b))
    if labels!=set(range(1,H,2)):raise ValueError('source slice omits an odd prefix')
    if semantic!={(a,pow(a,-1,m)) for a in range(1,m,2)}:
        raise ValueError('source high-orbit completion misses unit pairs')
    audit.update(source_free_terms_coefficientwise_verified=True,
                 complete_source_unit_pairs_by_exact_orbit=len(semantic))
    core.update(selected=selected,parent=dict(source=source,free_right_weights=high),
                independent_active_cube_audit=audit)
    return core


def run(sources,modulus,output,*,mode='vector',seconds=90):
    if mode not in ('vector','nested') or not 1<=seconds<=150:raise ValueError('finite parent-band probe required')
    started=time.monotonic();saved=json.loads(sources.read_text());source=next(s for s in saved['sources'] if s['modulus']==modulus)
    base=audited_active_core(source,deadline=started+seconds);g=promoted_geometry(base)
    target=g['span'].reduce(g['carry'])[0]
    if mode=='nested':
        tiles,decision=nested_two_cells(g['columns'],g['span'],target,rows=len(g['words']),deadline=started+seconds)
        alphabet=None
    else:
        bank,alphabet=tile_bank(g,reuse_outputs=True)
        tiles,decision=weighted_sum(target,bank,deadline=started+seconds)
    result=dict(format='cryptoqubo.promoted-orbit-parent-band.v1',source=source,parent_modulus=modulus,
                modulus=2*modulus,mode=mode,source_active_cube_audit=base['independent_active_cube_audit'],
                status='finite_carry_identity' if tiles is not None else 'no_constructed_lift',
                decision=decision,alphabet=alphabet,solver_invoked=False,public_catalog_mutated=False,
                uniform_linear_compiler_proved=False,global_leaf_UNSAT_claimed=False)
    if tiles is not None:
        child=compile_core(g,tiles)
        result.update(tiles=[asdict(t) for t in tiles],compiled_core=child,
                      proposed_disjoint_variables=8+sum(bool(w) for w in child['left_weights'])+sum(bool(w) for w in child['right_weights']),
                      max_core_coefficient=max(map(abs,child['seed'])))
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k) for k in ('parent_modulus','modulus','mode','status','decision','proposed_disjoint_variables','max_core_coefficient','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--parent',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--mode',choices=('vector','nested'),default='vector');p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.sources,a.parent,a.output,mode=a.mode,seconds=a.seconds)
