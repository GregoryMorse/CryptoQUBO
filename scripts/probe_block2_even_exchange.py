"""Exact bounded exchange of at most three new high-bit count cells."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.block2_rewrite_context import Context
from compiler.two_bit_tangent_module import ZERO
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_exact_tangent_exchange import join
from scripts.probe_wider_hub_counts import ranges


def run(source,output,target,seconds):
    if output.exists():raise ValueError('new high-bit exchange report required')
    old=json.loads(source.read_bytes())['best']['certificate'];g=Context(old)
    odd=tuple((a,k) for a,k in g.incumbent if k&1);high=tuple(a for a,k in g.incumbent if k==2)
    if len(odd)!=7 or not 4<=len(high)<=12:raise ValueError('verified source must supply the seven-plus-high split')
    if not 1<=target<len(high):raise ValueError('target must improve the high count')
    for i,(a,_) in enumerate(odd):g.install((0,a.bits),('twice',i))
    reduce,even=g.base.quotient();T=reduce(g.residual(odd))
    if T[0]:raise AssertionError('known even correction acquired a necessary odd bit')
    widths,statistics=ranges(g.ordinary,0,25); paired={p:even(g.ordinary[p[0]+1]&g.ordinary[p[1]+1])
        for p in combinations(range(g.d),2)}
    span=BinarySpan(tuple(paired.values()));C=BinarySpan(tuple(v for v,_ in span.basis.values()))
    bank={};seed=[]
    for a in high:
        sig=even(a.bits)
        if not sig or sig in bank:raise ValueError('source has a removable or repeated even cell')
        bank[sig]=(a.axes,a.mask,a.offset);seed.append(sig)
    denied={a.axes for a,_ in odd}
    for axes in (*paired,*combinations(range(g.d),3),*widths):
        if axes in denied:continue
        z=0
        for p in combinations(axes,2):z^=paired[p]
        if z:bank.setdefault(z,(axes,*widths.get(axes,(0,0))))
    cells=tuple(bank.values());lookup={s:i for i,s in enumerate(bank)}
    words=[C.reduce(s)[1] for s in bank]
    if len(set(words))!=len(bank):raise AssertionError('even cell signatures collided')
    out=g.report();atomic_json(output,out)
    picked,decision=join(words,[lookup[z] for z in seed],target,seconds)
    if len(picked)<len(high):
        out['best']=g.rebuild([*odd,*[(g.atom(*cells[i]),2) for i in picked]])
    out.update(status='bounded_tangent_probe_complete',attempts=[dict(statistics,**decision,
        distinct_even_bank=len(words),incumbent_high_count=len(high),new_high_count=len(picked),quotient_dimension=len(C.basis))])
    atomic_json(output,out)
    print('BLOCK EVEN EXCHANGE',out['attempts'][0],None if out['best'] is None else out['best']['rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--target',type=int,default=6)
    p.add_argument('--seconds',type=int,default=100)
    a=p.parse_args();run(a.source,a.output,a.target,a.seconds)
