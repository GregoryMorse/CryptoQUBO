"""Replace a parent count by another shape with the same affine parity class."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.current_care_technology import pack
from compiler.dyadic_tangent_lift import FORMAT,_count_offsets,_literal_masks,attach,construct,verify
from compiler.three_bit_tangent_module import Mod8Basis,ZERO8
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditioned_even_rewrite import Conditioned,range_windows
from scripts.probe_parent_signed_mutations import rebuild
from scripts.probe_wider_hub_counts import ranges


def repair_labels(parent,spec,old_chart,position,axes,p,o):
    """Check the actual modular labels, then absorb the needed affine phase."""
    old=parent['affine_port_lift'];source=old['parent'];d=source['variables'];M=parent['modulus']
    C=old_chart['B'].copy();B=C[:,:d];col=(B[:,axes]^[(p>>i)&1 for i in range(len(axes))]).sum(axis=1)-o
    if np.any((col<0)|(col>3)):raise ValueError('uncertified new parent count shape')
    C[:,d+position]=col//2;s=dict(spec)
    cells=[list(c) for c in spec['cells']];masks=list(_literal_masks(spec));offsets=list(_count_offsets(spec))
    cells[position]=list(axes);masks[position]=p;offsets[position]=o
    s.update(cells=cells,literal_masks=masks,count_offsets=offsets)
    def decode(leaf):return tuple(leaf[z+'_offset']+C@np.asarray(leaf[z+'_weights'],dtype=np.int64)
                                   for z in ('left','right'))
    x,y=decode(construct(source,s));delta=x-old_chart['L'];half=M//2
    if np.any(delta%half) or np.any((y-old_chart['R'])%M):return None
    A=BinarySpan(((1<<len(B))-1,*map(pack,B.T)));r,w=A.reduce(pack((delta//half)&1))
    if r:return None
    s['phase']=[a^(w>>j&1) for j,a in enumerate(s['phase'])]
    new=attach(source,construct(source,s),s);x,y=decode(new)
    if np.any((x-old_chart['L'])%M) or np.any((y-old_chart['R'])%M):return None
    return new


def run(a):
    if a.output.exists() or not 20<=a.seconds<=110 or not 1<=a.keep<=10:
        raise ValueError('bounded new parent-shape report required')
    g=Conditioned(a.catalog,a.seed);M=g.M;B=g.B;start=time.monotonic()
    p=next(q for q in json.loads(a.catalog.read_bytes())['entries'] if inverse_leaf_fingerprint(q)==g.seed['parent_fingerprint'])
    obj=p['affine_port_lift'];spec=obj['spec'];d=obj['parent']['variables'];source_shapes=spec['cells']
    if obj['format']!=FORMAT:raise ValueError('reviewed affine parent grammar required')
    used={i for v in (*g.odd,*g.inc) for i in v.axes};base=list(g.columns[:d]);n=len(base)
    near=BinarySpan((g.full,*base));need={}
    for j in range(len(source_shapes)):
        if d+j not in used:need.setdefault(near.reduce(g.columns[d+j])[0],[]).append(j)
    integer=Mod8Basis()
    for v in (g.full,*g.columns):integer.insert((v,0,0))
    atoms={};stats=Counter();novel=set();complete=True
    for hub in (0,19):
        q,_=ranges([g.full,*base],hub,6)
        for t,r in q.items():atoms.setdefault(t,r)
    for k in (2,3):
        for t in combinations(range(n),k):atoms.setdefault(t,(0,0))
    P={(i,j):near.reduce(base[i]&base[j])[0] for i,j in combinations(range(d),2)}
    keep=[];diagnostics=[]
    for v,(p0,off) in sorted(atoms.items(),key=lambda row:(-len(row[0]),row[0])):
        if time.monotonic()-start>=a.seconds-9 or len(keep)>=a.keep:complete=False;break
        if list(v) in source_shapes:continue
        cls=0
        for ij in combinations(v,2):cls^=P[ij]
        if cls not in need:continue
        stats['different_supports_same_low_parity']+=1
        # Unlike parity, the full Z8 column depends on the literal phase.
        options=[(m,0,pack((B[:,v]^[(m>>i)&1 for i in range(len(v))]).sum(axis=1)//2))
                 for m in range(1<<len(v))] if len(v)<=3 else None
        if options is None:
            options=[(m,k,b) for m in range(0,1<<len(v),2)
                     for k,b in range_windows(base,g.full,v,m)]
        for mask,o,bit in options:
            if bit in novel:continue
            novel.add(bit);stats['distinct_same_parity_functions']+=1
            if integer.solve((bit,0,0))[0]==ZERO8:continue
            stats['outside_full_parent_affine_module']+=1
            for position in need[cls]:
                new=repair_labels(p,spec,g.C,position,v,mask,o)
                if new is None:continue
                pr=verify(new);stats['verified_replacements']+=1
                parent_fp=inverse_leaf_fingerprint(new);info=dict(position=position,axes=v,mask=mask,offset=o,
                    fingerprint=parent_fp,parent_metrics=metrics(new),unit_pairs=pr['unit_pairs'])
                try:info['transferred']=rebuild(new,[*g.odd,*g.inc])
                except AssertionError as exc:info['transfer_failure']=str(exc)
                keep.append(new);diagnostics.append(info)
                print('SHAPE variant',M,parent_fp[:12],info.get('transferred',{}).get('constructed_variable_count'),flush=True)
                if len(keep)>=a.keep:break
            if len(keep)>=a.keep:complete=False;break
    result=dict(status='finished',parent_fingerprint=inverse_leaf_fingerprint(p),parent_modulus=M,
        scanned_candidate_bank=len(atoms),scope_finished=complete,counts=dict(stats),records=diagnostics,
        entries=keep,coefficient_frontier_variants=[],new_functions_outside_original_Z8_affine_module=True)
    atomic_json(a.output,result);print('SHAPE END',M,dict(stats),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=int,default=83)
    p.add_argument('--keep',type=int,default=5);run(p.parse_args())
