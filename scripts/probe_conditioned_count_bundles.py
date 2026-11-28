"""Bounded exact replacement by a wider two-output count and optionally one cell."""

import argparse
from collections import Counter,defaultdict
from dataclasses import dataclass,replace
from itertools import combinations,product
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.block2_rewrite_context import times4
from compiler.mod4_sparse_support import SparseSupport
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditioned_even_rewrite import Conditioned,bank
from scripts.probe_three_bit_weighted_rewrite import native_scores


@dataclass(frozen=True)
class Bundle:
    axes:tuple
    mask:int
    offset:int
    bits:tuple
    multiplicities:tuple=()
    reuse:tuple=(None,None)

    @property
    def cost(self):return sum(v is None for v in self.reuse)


def windows(columns,full,axes,mask,multiplicities=(),required_offset=None):
    """Raw count 0..7 and the two result bits, using exact packed thresholds."""
    ms=multiplicities or (1,)*len(axes);size=sum(ms)
    ge=[full]+[0]*(size+7);i0=0
    for i,j in enumerate(axes):
        c=columns[j]^(full if mask>>i&1 else 0)
        for _ in range(ms[i]):
            i0+=1
            for k in range(i0,0,-1):ge[k]|=ge[k-1]&c
    lo=max(i for i,v in enumerate(ge) if v==full)
    hi=max(i for i,v in enumerate(ge) if v)
    offsets=range(max(0,hi-7),lo+1) if required_offset is None else (
        (required_offset,) if hi-7<=required_offset<=lo else ())
    def threshold(j):return full if j<=0 else ge[j]
    return [Bundle(axes,mask,j,(threshold(j+2)^threshold(j+4)^threshold(j+6),threshold(j+4)),multiplicities)
            for j in offsets]


def forms(g,hub,cap,deadline):
    S=[set(a.axes) for a in (*g.odd,*g.inc)];occ=Counter()
    for i,a in enumerate(S):
        for b in S[i+1:]:
            u=a|b
            if len(a&b)>=1 and 4<=len(u)<=8:occ[tuple(sorted(u))]+=2*len(a&b)
        for v in range(g.n):
            u=a|{v}
            if len(u)>len(a) and 4<=len(u)<=8:occ[tuple(sorted(u))]+=1
    seen=set();n=0;tries=Counter();support_count=Counter()
    def supports():
        yield from sorted(occ,key=lambda a:(-occ[a],-len(a),a))
        yield from (a for a in combinations(range(g.n),4) if hub in a and a not in occ)
        yield from (a for a in combinations(range(g.n),5) if hub in a and a not in occ)
    for axes in supports():
        support_count[len(axes)]+=1
        for p in range(1<<len(axes)):
            if n>=cap or (n&255==0 and time.monotonic()>=deadline):
                return dict(signed_forms=n,complete=False,local_supports=len(occ),by_arity=dict(tries),
                            supports=dict(support_count),distinct_readout_pairs=len(seen))
            n+=1;tries[len(axes)]+=1
            for b in windows(g.columns,g.full,axes,p):
                l,h=b.bits
                if not (l and h) or l in (g.full,h) or h==g.full or b.bits in seen:continue
                seen.add(b.bits);yield b
    return dict(signed_forms=n,complete=True,local_supports=len(occ),by_arity=dict(tries),
                supports=dict(support_count),distinct_readout_pairs=len(seen))


def fused_forms(g,cap,deadline):
    """Signed sums of incumbent forms, with repeated literals kept as ±2."""
    pool=[*g.odd,*g.inc]
    forms_seen=set();states_seen=set();gen=0;hits=Counter();stop=False

    def combine(use,signs,attach=None):
        w=Counter();value=0
        for a,s in zip(use,signs):
            value+=s*(a.mask.bit_count()-a.offset)+(3 if s<0 else 0)
            for i,j in enumerate(a.axes):w[j]+=s*(1-2*(a.mask>>i&1))
        if attach is not None:
            j,s=attach;w[j]+=s;value+=int(s<0)
        axes=tuple(sorted(j for j,k in w.items() if k));ms=tuple(abs(w[j]) for j in axes)
        if not 2<=len(axes)<=8 or any(k>2 for k in ms) or sum(ms)>12:return
        p=sum(1<<i for i,j in enumerate(axes) if w[j]<0)
        o=sum(k for j,k in zip(axes,ms) if w[j]<0)-value
        return axes,p,ms,o

    def enumerate_grammar():
        for n in (2,3):
            for use in combinations(pool,n):
                if len(set().union(*(x.axes for x in use)))>9:continue
                for signs in product((1,-1),repeat=n):
                    yield combine(use,signs),n
        for use in combinations(pool,2):
            if not set(use[0].axes)&set(use[1].axes):continue
            for signs in product((1,-1),repeat=2):
                for j in range(g.n):
                    for v in (1,-1):yield combine(use,signs,attach=(j,v)),4

    for (f,n) in enumerate_grammar():
        if f is None:continue
        if gen>=cap or (gen&127==0 and time.monotonic()>=deadline):stop=True;break
        axes,p,ms,o=f
        for d in (o,o-1,o+1):
            k=(axes,p,ms,d)
            if not -3<=d<=sum(ms) or k in forms_seen:continue
            forms_seen.add(k);gen+=1;hits[n]+=1
            for b in windows(g.columns,g.full,axes,p,ms,d):
                l,h=b.bits
                if not (l and h) or l in (g.full,h) or h==g.full or b.bits in states_seen:continue
                states_seen.add(b.bits);yield b
    return dict(signed_forms=gen,complete=not stop,source_packet_arity=dict(hits),
                distinct_readout_pairs=len(states_seen),weighted_literals_1_or_2=True)


def run(a):
    if a.output.exists() or not 30<=a.seconds<=140 or not 10000<=a.cap<=130000:
        raise ValueError('bounded fresh bundle search required')
    g=Conditioned(a.catalog,a.seed);deadline=time.monotonic()+a.seconds;inc=g.inc
    start=g.replay(inc);answered=dict(raw=None);E=Mod4Basis()
    for v in (*g.free,*((x.bits,0) for x in inc)):E.insert(v)
    r,w=E.solve(g.rhs)
    if r!=ZERO:raise AssertionError('missing live conditioned solution')
    K=SparseSupport(g.base,[(x.bits,0) for x in inc]).kernel(maximum=16384)
    target_count=len(inc);shift=len(g.free);mask=(1<<len(inc))-1
    prefix=tuple((x>>shift)&mask for x in w);reduce,_=E.quotient();fix,_=g.base.quotient()
    def witness(v):
        r,w=E.solve(v)
        if r!=ZERO or w is None:raise AssertionError('bundle class failed original replay')
        return tuple((x>>shift)&mask for x in w)

    maxq=min(55000,750000000//len(K));single_groups=defaultdict(list);room_cap=None;single_scope=None
    if a.mixed:
        atoms,single_scope=bank(g,a.hub,70000,deadline-50);seen=set();room_cap=0
        selected=set(g.odd)|set(inc)
        for j,x in enumerate(atoms):
            if x in selected:continue
            if j&127==0 and time.monotonic()>=deadline-35:
                single_scope['classification_complete']=False;break
            for k in (1,2,3):
                v=fix(times4((x.bits,0),k))
                if v==ZERO or v in seen:continue
                z=reduce(v)
                S=single_groups[z];seen.add(v)
                if len(S)<64:S.append((x,v))
                else:room_cap+=1
        single_scope.update(group_count=len(single_groups),weighted_atoms=len(seen),clipped_weights=room_cap)
    todo=[];queries=[];seen=set();both=0;bare=0;examined=0;reused=0
    reusable={}
    if a.reuse or a.reuse_paid:
        for j,v in enumerate(g.columns):
            reusable.setdefault(v,(j,0));reusable.setdefault(v^g.full,(j,1))
        if a.reuse_paid:
            for j,state in enumerate(g.odd,g.n):
                reusable.setdefault(state.bits,(j,0));reusable.setdefault(state.bits^g.full,(j,1))
    iterator=fused_forms(g,a.cap,deadline-18) if a.fused else forms(g,a.hub,a.cap,deadline-18)
    while True:
        if len(queries)>=maxq or time.monotonic()>=deadline-17:break
        try:b=next(iterator)
        except StopIteration as stop:answered['raw']=stop.value;break
        if a.reuse or a.reuse_paid:
            sharing=tuple(reusable.get(v) for v in b.bits)
            if sum(u is not None for u in sharing)!=1:continue
            if a.reuse_paid and not any(u is not None and u[0]>=g.n for u in sharing):continue
            b=replace(b,reuse=sharing);reused+=1
        examined+=1
        u,v=(fix((x,0)) for x in b.bits)
        U=[times4(u,k) for k in range(4)];V=[times4(v,k) for k in range(4)]
        for (k,x),(l,y) in product(enumerate(U),enumerate(V)):
            if not k and not l:continue
            sig=fix(add4(x,y))
            if sig==ZERO or (b.cost,sig) in seen:continue
            seen.add((b.cost,sig));q=reduce(sig)
            if q==ZERO and len(queries)<maxq:
                todo.append((b,None));queries.append(add4(prefix,neg4(witness(sig))));bare+=1
            if a.mixed:
                z=reduce(neg4(q))
                for p,w in single_groups.get(z,()):
                    if len(queries)>=maxq:break
                    todo.append((b,p));queries.append(add4(prefix,neg4(witness(add4(sig,w)))));both+=1
            if len(queries)>=maxq:break
    if queries:
        scores=native_scores([(*x,0) for x in K],[(*x,0) for x in queries],modulus=4)
        top=None
        for j,(n,i) in enumerate(scores):
            b,p=todo[j];choice=add4(queries[j],K[i]);used=(choice[0]|choice[1]);cost=n+b.cost+(p is not None)
            if used.bit_count()!=n:raise AssertionError('invalid native bundle score')
            if cost<target_count:
                target_count=cost;top=(b,[x for k,x in enumerate(inc) if used>>k&1]+([p] if p else []))
        if top:
            b,c=top;best=g.replay(c,bundle=b)
            if best['constructed_variable_count']>=start['constructed_variable_count']:
                raise AssertionError('compiled bundle was not a strict gain')
            start=best
    outcome=dict(status='finished',best=start,initial_even=len(inc),kernel_words=len(K),
        bundle_forms_considered=examined,bundle_scope=answered['raw'],weighted_bundles=len(seen),bare_queries=bare,
        mixed_queries=both,single_scope=single_scope,query_cap=maxq,reused_gate_bundles=reused)
    atomic_json(a.output,outcome)
    print('BUNDLE',g.M,len(inc),start['paid_even_cells'],examined,bare,both,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--hub',type=int,default=0)
    p.add_argument('--seconds',type=int,default=95);p.add_argument('--cap',type=int,default=90000)
    p.add_argument('--mixed',action='store_true');p.add_argument('--fused',action='store_true')
    p.add_argument('--reuse',action='store_true');p.add_argument('--reuse-paid',action='store_true');run(p.parse_args())
