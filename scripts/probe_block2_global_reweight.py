"""Globally reassign all weights on a fixed block, plus one possible atom."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.block2_rewrite_context import Atom,Context,times4
from compiler.mod4_sparse_support import SparseSupport
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_wider_hub_counts import ranges


def readouts(g,kind):
    widths={};info=None
    if kind=='hub':widths,info=ranges(g.ordinary,0,25)
    P={p:g.ordinary[p[0]+1]&g.ordinary[p[1]+1] for p in combinations(range(g.d),2)}
    def generate():
        for c in (*P,*combinations(range(g.d),3),*widths):
            v=0
            for p in combinations(c,2):v^=P[p]
            opts=((p,0) for p in range(1<<len(c))) if kind=='literal' else (widths.get(c,(0,0)),)
            for p,o in opts:
                h=((p.bit_count()-o)//2)&1; z=v^(g.ordinary[0] if h else 0)
                for i,j in enumerate(c):
                    if h^((((p^(1<<i)).bit_count()-o)//2)&1):z^=g.ordinary[j+1]
                yield Atom(c,p,o,z)
    return generate(),info


def run(source,output,seconds,kind):
    if output.exists() or not 5<=seconds<=100:raise ValueError('bounded new support report required')
    g=Context(json.loads(source.read_bytes())['best']['certificate']); old=g.incumbent
    base=tuple(a for a,k in old);selected=set(base);expanded=Mod4Basis(witness=False)
    for v in (*g.columns,*((a.bits,0) for a in base)):expanded.insert(v)
    solver=SparseSupport(g.base,[(a.bits,0) for a in base]);word,info=solver.solve(g.target)
    if word is None:raise ValueError('previously verified fixed support disappeared')
    best=[(a,w) for a,w in zip(base,word) if w]; cap=len(old)
    q=g.report();atomic_json(output,q)
    diag=dict(original_count=cap,fixed_only=len(best),fixed_support=info)
    started=time.monotonic(); raw,status=readouts(g,kind); seen=Counter();surviving=feasible=0
    complete=True;solver_complete=True
    def log(width):
        step=g.rebuild(width);q['best']=step;atomic_json(output,q)
    if len(best)<cap:log(best)
    for j,a in enumerate(raw):
        if j&127==0 and time.monotonic()-started>seconds:
            complete=False;break
        if a in selected:continue
        seen[len(a.axes)]+=1
        # Target already belongs to the fixed-support module, so an
        # added atom must contribute zero in this further quotient.
        v=(a.bits,0)
        for k in (1,2,3):
            w=times4(v,k)
            if expanded.solve(w)[0]!=ZERO:continue
            surviving+=1;target=add4(g.target,neg4(w))
            coeff,s=solver.solve(target,maximum_choices=90000)
            solver_complete=solver_complete and s['complete']
            if coeff is None:continue
            feasible+=1;val=[(r,t) for r,t in zip(base,coeff) if t]+[(a,k)]
            if len(val)<len(best):best=val
            if len(best)<=9:break
        if len(best)<=9:complete=False;break
    if len(best)<cap:log(best)
    q.update(status='bounded_tangent_probe_complete',attempts=[dict(diag,kind=kind,range_census=status,
        tested_shapes=dict(seen),passing_module_filter=surviving,feasible=feasible,minimum_seen=len(best),
        complete_scope=complete and solver_complete and (status is None or status['complete_centered_hub_range_census']))])
    atomic_json(output,q)
    print('GLOBAL REWEIGHT',q['attempts'][0],None if q['best'] is None else q['best']['rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=80);p.add_argument('--bank',choices=('literal','hub'),required=True)
    a=p.parse_args();run(a.source,a.output,a.seconds,a.bank)
