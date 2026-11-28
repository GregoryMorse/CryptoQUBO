"""Exact finite census of digit banks with independently switching components."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS,_parent_chart
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def induced_components(adj,mask):
    parts=[]
    while mask:
        seen=mask & -mask;old=0
        while seen!=old:
            new=seen^old;old=seen
            while new:
                u=new&-new;new^=u
                seen|=adj[u.bit_length()-1]&mask
        parts.append(seen);mask^=seen
    return tuple(parts)


def zero_words(components):
    z=[0]
    for c in components:
        z.extend([u|c for u in z])
    return z


def graph_table(s):
    edges=tuple(combinations(range(s),2));out=[]
    for m in sorted(range(1<<len(edges)),key=lambda m:(m.bit_count(),m)):
        adj=[0]*s;p=[]
        for j,(a,b) in enumerate(edges):
            if m>>j&1:
                adj[a]|=1<<b;adj[b]|=1<<a;p.append((a,b))
        out.append((p,tuple(induced_components(adj,i) for i in range(1<<s))))
    return out


def run(p,s,seconds):
    raw=compile_shared_inverse_leaf(p)
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,z,R,l,r,x,y=_parent_chart(parent,None)
    if not 1<=s<=5 or s>d:
        raise ValueError('bounded full graph census supports at most five inputs')
    bits=(np.arange(1<<s)[:,None]>>np.arange(s))&1
    tables=graph_table(s);rng=np.random.default_rng(2824)
    portfolio={};templates=0;unique=0;possible=0;every_two=0;three_some=0;three_all=0;time_hit=False
    checked_controls=0
    stop=time.monotonic()+seconds
    for support in combinations(range(d),s):
        word=R[:,[i+1 for i in support]]@(1<<np.arange(s))
        for a in range(1<<s):
            if time.monotonic()>=stop:
                time_hit=True;break
            masks=word^a
            full=bits[masks]
            Q=np.c_[-y[:,None]*full,x[:,None]*full]
            basis=nullspace_mod_prime(Q,p)
            checked_controls+=1
            if not len(basis):
                continue
            seen=set()
            for edges,tab in tables:
                templates+=1
                c=tuple(tab[u] for u in masks)
                if c in seen:
                    continue
                seen.add(c);unique+=1
                D=np.array([np.r_[-y[i]*bits[v],x[i]*bits[v]] for i,row in enumerate(c)
                            if len(row)>1 for v in row[:-1]],dtype=np.int64).reshape(-1,2*s)
                # The last component equation follows by subtracting all
                # other components from the already constrained full mask.
                K=(nullspace_mod_prime((D@basis.T)%p,p)@basis)%p
                if not len(K) or not np.all((K[:,:s]!=0).any(axis=0)|(K[:,s:]!=0).any(axis=0)):
                    continue
                possible+=1
                Z=[zero_words(row) for row in c]
                funcs=bits@K[:,:s].T%p
                upper=tuple(len(np.unique(funcs[u],axis=0)) for u in Z)
                every_two+=min(upper)>=2; three_some+=max(upper)>=3; three_all+=min(upper)>=3
                if max(upper)<3:
                    continue
                for row in np.r_[np.eye(len(K),dtype=np.int64),rng.integers(0,p,(24,len(K)),dtype=np.int64)]@K%p:
                    if not np.all((row[:s]!=0)|(row[s:]!=0)):
                        continue
                    left=bits@row[:s]%p
                    values=tuple(tuple(sorted({int(v) for v in left[u]})) for u in Z)
                    size=tuple(map(len,values))
                    if max(size)<3 or values in portfolio:
                        continue
                    portfolio[values]=dict(edges=edges,anchor=a,support=support,values=values,cardinalities=size,
                                           weights=np.c_[row[:s],row[s:]].tolist())
        if time_hit:
            break
    order=sorted(portfolio.values(),key=lambda q:(-min(q['cardinalities']),-sum(q['cardinalities']),len(q['edges'])))
    return dict(prime=p,parent=inverse_leaf_fingerprint(parent),parent_width=d,bank_width=s,
                anchor_support_pairs_checked=checked_controls,total_anchor_support_pairs=(1<<s)*len(tuple(combinations(range(d),s))),
                graph_trials=templates,distinct_context_partitions=unique,exposed_projective_kernels=possible,
                with_two_possible_everywhere=every_two,with_three_possible_somewhere=three_some,
                with_three_possible_everywhere=three_all,actual_arithmetic_profiles=len(order),
                portfolio=order[:256],deadline_reached=time_hit)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--prime',type=int,choices=(7,11,13,17,19,23,29,31),default=13)
    p.add_argument('--width',type=int,choices=range(3,6),default=5)
    p.add_argument('--seconds',type=int,choices=range(1,91),default=40)
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh output required')
    r=run(a.prime,a.width,a.seconds);atomic_json(a.output,r)
    print({k:v for k,v in r.items() if k!='portfolio'},flush=True)
