"""Let both odd and even states change membership in an exact Z8 one-cell search."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,add8,digit8,neg8,projected_kernel
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditioned_even_rewrite import Conditioned,bank
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_three_bit_weighted_rewrite import exact_one_search,first_witness,native_scores,times8


def exact_pair(free,target,old,bank,deadline,*,scorer=native_scores,weighted_limit=220000):
    """Score compatible weighted pairs over the entire old coefficient kernel."""
    E,w=first_witness(free,old,target);off=len(free);mask=(1<<len(old))-1
    F=Mod8Basis()
    for v in free:F.insert(v)
    strict=F.quotient();reduce=E.quotient();chosen=set(old);used=set();groups=defaultdict(list)
    kernel,lg=projected_kernel(free,[(a[-1],0,0) for a in old])
    if kernel is None:raise ValueError('unconditioned fixed kernel exceeds native limit')
    prefix=tuple((x>>off)&mask for x in w);queries=[prefix];descriptors=[()]
    cap=min(65000,750000000//len(kernel));processed=0;group_complete=True
    for i,a in enumerate(sorted(bank,key=lambda a:(-len(a[0]),a[1].bit_count()))):
        if a in chosen:continue
        if i&127==0 and time.monotonic()>=deadline-30:
            group_complete=False;break
        processed+=1;v=strict((a[-1],0,0))
        for k in range(1,8):
            u=strict(times8(v,k))
            if u==ZERO8 or u in used:continue
            if len(used)>=weighted_limit:group_complete=False;break
            used.add(u);groups[reduce(u)].append((a,u))
        if not group_complete:break
    def wit(s):
        t,p=E.solve(s)
        if t!=ZERO8 or p is None:raise AssertionError('quotient pair did not have an exact kernel witness')
        return tuple((x>>off)&mask for x in p)
    one=0;pairs=0;finished=True
    for a,u in groups.get(ZERO8,()):
        if len(queries)>=cap:finished=False;break
        descriptors.append((a,));queries.append(add8(prefix,neg8(wit(u))));one+=1
    active=[]
    for c,A in groups.items():
        d=reduce(neg8(c));B=groups.get(d)
        if B is None or d<c:continue
        size=len(A)*(len(A)-1)//2 if c==d else len(A)*len(B)
        if size:active.append((c,d,A,B,size))
    active.sort(key=lambda item:(item[0]==ZERO8,item[4]));visited=0
    for c,d,A,B,_ in active:
        if not finished or time.monotonic()>=deadline-18:finished=False;break
        t=add8(prefix,neg8(wit(add8(c,d))))
        R=[(a,wit(add8(u,neg8(d)))) for a,u in B]
        for i,(a,u) in enumerate(A):
            z=add8(t,neg8(wit(add8(u,neg8(c)))))
            for j in range(i+1 if c==d else 0,len(R)):
                b,v=R[j]
                if a==b:continue
                if len(queries)>=cap:finished=False;break
                queries.append(add8(z,neg8(v)));descriptors.append((a,b));pairs+=1
            if not finished:break
        if not finished:break
        visited+=1
    scores=scorer(kernel,queries);minimum=len(old);better=old
    for j,(q,k) in enumerate(scores):
        a=add8(queries[j],kernel[k]);v=a[0]|a[1]|a[2]
        if v.bit_count()!=q:raise AssertionError('native Z8 score failed scalar replay')
        size=q+len(descriptors[j])
        if size<minimum:
            minimum=size;better=[u for i,u in enumerate(old) if v>>i&1]+list(descriptors[j])
    first_witness(free,better,target)
    return better,dict(start=len(old),best=minimum,exact_kernel=True,kernel_log_size=lg,
        examined_atoms=processed,distinct_weighted_values=len(used),complete_built_bank=group_complete,
        matching_rooms=len(active),completed_rooms=visited,query_scope_finished=finished,
        single_queries=one,pair_queries=pairs,query_cap=cap)


def run(a):
    if a.output.exists() or not 50<=a.seconds<=130 or not 30000<=a.cap<=90000:
        raise ValueError('bounded new full reweight output required')
    g=Conditioned(a.catalog,a.seed);deadline=time.monotonic()+a.seconds
    def support(atoms):return [(x.axes,x.mask,x.offset,x.bits) for x in atoms]
    old=support([*g.odd,*g.inc]);live=old
    bank_atoms,bounds=bank(g,a.hub,a.cap,deadline-36);wider=support(bank_atoms);passes=[];best=g.seed
    while time.monotonic()<deadline-20 and len(passes)<4:
        search=exact_pair if a.pairs else exact_one_search
        q,meta=search(g.F,g.T,live,wider,deadline);passes.append(meta)
        if len(q)>=len(live):break
        _,w=first_witness(g.F,q,g.T)
        labels=[*g.labels,*(dict(kind='count',axes=v,mask=m,offset=o) for v,m,o,_ in q)]
        cert=[dict(v,weight=k) for j,v in enumerate(labels) if (k:=digit8(w,j))];proof=replay_decoder(g.C,cert,g.kernels)
        count=sum(v['kind']=='count' for v in cert)
        odd=sum(v['kind']=='count' and v['weight']&1 for v in cert)
        best=dict(parent_modulus=g.M,child_modulus=8*g.M,parent_fingerprint=g.seed['parent_fingerprint'],
            constructed_variable_count=g.n+3+count,odd_cells=odd,paid_even_cells=count-odd,
            coefficients=cert,decoder_replay=proof)
        live=q
        print('UNPIN gain',best['constructed_variable_count'],odd,meta,flush=True)
        atomic_json(a.output,dict(status='running',best=best,passes=passes,bank=bounds))
    atomic_json(a.output,dict(status='finished',best=best,passes=passes,bank=bounds,initial_count=len(old),pairs=a.pairs))
    print('UNPIN END',best['constructed_variable_count'],passes,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--hub',type=int,default=0)
    p.add_argument('--cap',type=int,default=74000);p.add_argument('--seconds',type=int,default=110)
    p.add_argument('--pairs',action='store_true')
    run(p.parse_args())
