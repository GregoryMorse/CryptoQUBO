"""Compact a full three-bit lift by exact weighted substitutions over Z/8Z."""

import argparse
from collections import Counter,defaultdict
from itertools import combinations
import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.three_bit_tangent_module import Mod8Basis,ZERO8,add8,digit8,neg8,planes8,projected_kernel,tangent8
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_wider_hub_counts import ranges


def times8(v,k):
    if k&~7:raise ValueError('expected one Z/8Z digit')
    a=(0,0,v[0]) if k&4 else ZERO8
    if k&2:a=add8(a,(0,v[0],v[1]))
    return add8(a,v) if k&1 else a


def first_witness(free, old, target):
    basis=Mod8Basis()
    for v in (*free,*((p,0,0) for _,_,_,p in old)):
        basis.insert(v)
    r,w=basis.solve(target)
    if r!=ZERO8 or w is None:raise AssertionError('seed is not in its fixed-support module')
    return basis,w


def raw_cell(B,axes,mask,offset):
    score=(B[:,axes]^[(mask>>i)&1 for i in range(len(axes))]).sum(axis=1)-offset
    if np.any((score<0)|(score>3)):
        raise ValueError('uncertified count state in bank')
    return tuple(axes),mask,offset,pack(score//2)


def free_basis(chart):
    B=chart['B'];M=chart['modulus'];n=B.shape[1]
    free=[(pack(B[:,0]*0+1),0,0),*((pack(b),0,0) for b in B.T)]
    labels=[dict(kind='affine',axis=j) for j in range(n+1)];kernels={}
    for j in range(3,M.bit_length()-1):
        D=1<<j
        if D*D<4*M or M//D>128:continue
        cols,kernels[D],_=tangent8(chart,D)
        labels.extend(dict(kind='translation',D=D,column=i) for i in range(len(cols)))
        free.extend(cols)
    return tuple(free),labels,kernels


def search(free, target, old, bank, deadline, *, max_clean=24, publish=None):
    """Exact candidates; heuristic over each full solution lattice's kernel."""
    rounds=[];selected=list(old)
    while time.monotonic()<deadline:
        basis,w=first_witness(free,selected,target)
        start=len(selected);off=len(free);low_mask=(1<<start)-1
        live=((w[0]|w[1]|w[2])>>off)&low_mask
        # Retuning is exact, but an alternative elimination ordering may keep
        # fewer columns. Rotate a bounded set to the end before wider scans.
        if live.bit_count()<start:
            selected=[a for i,a in enumerate(selected) if live>>i&1]
            if publish:publish(selected,'fixed_support_reweight')
            continue
        cleaned=False
        for i in range(min(start,max_clean)):
            if time.monotonic()>=deadline:break
            alt=[*selected[:i],*selected[i+1:]]
            G=Mod8Basis()
            for v in (*free,*((p,0,0) for _,_,_,p in alt)):G.insert(v)
            res,_=G.solve(target)
            if res==ZERO8:
                selected=alt;cleaned=True
                if publish:publish(selected,'fixed_support_delete')
                break
        if cleaned:continue
        reduce=basis.quotient();current=set(selected);winner=None;best=start;examined=matches=0;complete=True
        for a in bank:
            if examined&127==0 and time.monotonic()>=deadline:
                complete=False;break
            if a in current:continue
            examined+=1
            c=reduce((a[3],0,0))
            if c==ZERO8:k0=1
            elif reduce(times8(c,2))==ZERO8:k0=2
            elif reduce(times8(c,4))==ZERO8:k0=4
            else:continue
            # One exact coefficient vector for each passing multiplier.
            # Negating a multiplier leaves module membership invariant.
            tail,move=basis.solve(times8((a[3],0,0),k0))
            if tail!=ZERO8 or move is None:raise AssertionError('order test and original module disagree')
            matches+=1
            for k in range(1,8//k0):
                v=add8(w,neg8(times8(move,k)))
                mask=((v[0]|v[1]|v[2])>>off)&low_mask
                s=mask.bit_count()+1
                if s<best:
                    best=s;winner=[b for j,b in enumerate(selected) if mask>>j&1]+[a]
        rounds.append(dict(start=start,best=best,examined=examined,compatible_atoms=matches,
                           complete_bank_pass=complete,exact_kernel_minimum=False))
        if winner is None:break
        selected=winner
        if publish:publish(selected,'one_wider_cell')
    return selected,rounds


def paired_search(free,target,selected,bank,deadline,*,max_pairs=250000,allow_zero=False):
    """Use opposite exact quotient classes to retune with two new cells."""
    G,w=first_witness(free,selected,target);reduce=G.quotient();groups=defaultdict(list)
    off=len(free);mask=(1<<len(selected))-1;selected_set=set(selected)

    def witness(q):
        rest,v=G.solve(q)
        if rest!=ZERO8 or v is None:raise AssertionError('pair class witness failed')
        return tuple((x>>off)&mask for x in v)

    complete=True;weights=0
    for i,a in enumerate(bank):
        if i&127==0 and time.monotonic()>=deadline-6:
            complete=False;break
        if a in selected_set:continue
        c=reduce((a[3],0,0))
        for k in range(1,8):
            q=reduce(times8(c,k))
            if q==ZERO8 and not allow_zero:continue
            groups[q].append((a,k));weights+=1
    schedule=[]
    for c,A in groups.items():
        d=reduce(neg8(c));B=groups.get(d)
        if B is None or d<c:continue
        total=len(A)*(len(A)-1)//2 if d==c else len(A)*len(B)
        if total:schedule.append((c,d,A,B,total))
    schedule.sort(key=lambda z:(z[0]==ZERO8,z[4]))
    checked=done=0;best=len(selected);winner=None;pair_complete=True
    prefix=tuple((v>>off)&mask for v in w)
    def split(A,c):
        return [(a,witness(add8(times8((a[3],0,0),k),neg8(c)))) for a,k in A]
    for c,d,A,B,total in schedule:
        if time.monotonic()>=deadline:pair_complete=False;break
        u=split(A,c);v=u if c==d else split(B,d)
        root=add8(prefix,neg8(witness(add8(c,d))))
        for i,(a,f) in enumerate(u):
            part=add8(root,neg8(f))
            for j in range(i+1 if c==d else 0,len(v)):
                b,g=v[j];checked+=1
                if checked>=max_pairs or checked&1023==0 and time.monotonic()>=deadline:
                    pair_complete=False;break
                if a==b:continue
                r=add8(part,neg8(g));bits=r[0]|r[1]|r[2];score=2+bits.bit_count()
                if score<best:
                    best=score;winner=[s for j,s in enumerate(selected) if bits>>j&1]+[a,b]
            if not pair_complete:break
        if not pair_complete:break
        done+=1
    if winner is not None:first_witness(free,winner,target)
    result=dict(start=len(selected),best=best,weighted_atoms=weights,complete_bank=complete,
        visited_pairs=checked,compatible_groups=len(schedule),processed_groups=done,
        compatible_pairs=sum(r[4] for r in schedule),complete_pairs=pair_complete,
        included_contained_pairs=allow_zero,exact_kernel_minimum=False)
    return winner,result


def native_scores(kernel,queries,*,modulus=8):
    fields=struct.Struct('<QQQ')
    with TemporaryDirectory(prefix='cryptoqubo-weight8-') as tmp:
        exe,src,out=(Path(tmp)/s for s in ('score8','input.bin','scores.bin'))
        subprocess.run(['g++','-std=c++17','-O3','-march=native',str(ROOT/'compiler/block8_weight_score.cpp'),
                        '-o',str(exe)],check=True,timeout=12)
        with src.open('wb') as f:
            f.write(struct.pack('<QQ',len(kernel),len(queries)))
            for w in kernel:f.write(fields.pack(*w))
            for w in queries:f.write(fields.pack(*w))
        mode={4:['4'],8:[]}[modulus]
        subprocess.run([str(exe),str(src),str(out),*mode],check=True,timeout=35)
        scores=list(struct.iter_unpack('<II',out.read_bytes()))
    if len(scores)!=len(queries):raise AssertionError('native weight scoring lost rows')
    return scores


def exact_one_search(free,target,selected,bank,deadline):
    """Exact old coefficients and one optional new column on a bounded bank."""
    G,w=first_witness(free,selected,target);reduce=G.quotient();off=len(free);mask=(1<<len(selected))-1
    old=set(selected);K,log_size=projected_kernel(free,[(a[3],0,0) for a in selected]);
    if K is None:raise ValueError('exact fixed-support kernel exceeds the direct scoring budget')
    items=[None];queries=[tuple((q>>off)&mask for q in w)]; examined=0;complete=True
    for a in bank:
        if examined&127==0 and time.monotonic()>=deadline-15:
            complete=False;break
        if a in old:continue
        examined+=1
        c=reduce((a[3],0,0));
        if c==ZERO8:k0=1
        elif reduce(times8(c,2))==ZERO8:k0=2
        elif reduce(times8(c,4))==ZERO8:k0=4
        else:continue
        tail,x=G.solve(times8((a[3],0,0),k0))
        if tail!=ZERO8 or x is None:raise AssertionError('weighted class test failed original replay')
        for k in range(1,8//k0):
            q=add8(w,neg8(times8(x,k)));queries.append(tuple((b>>off)&mask for b in q));items.append(a)
    scores=native_scores(K,queries);best=len(selected)+1
    winner=None
    for j,(s,i) in enumerate(scores):
        v=add8(queries[j],K[i]);live=v[0]|v[1]|v[2]
        if live.bit_count()!=s:raise AssertionError('native report failed scalar Z8 scoring')
        a=items[j];actual=s+(a is not None)
        if actual<best:
            best=actual
            winner=[x for l,x in enumerate(selected) if live>>l&1]+([a] if a is not None else [])
    first_witness(free,winner,target)
    return winner,dict(start=len(selected),best=best,exact_kernel_minimum=True,log_kernel_size=log_size,
                       checked_weight_options=len(items),examined=examined,complete_bank_pass=complete)


def run(source, seed, output, kind, seconds, max_clean, pair,exact_one):
    if output.exists() or not 15<=seconds<=150 or not 0<=max_clean<=110:
        raise ValueError('new bounded full three-bit rewrite required')
    initial=json.loads(seed.read_bytes());M=initial['parent_modulus']
    report0=json.loads(source.read_bytes())
    pool=[p for p in (*report0['entries'],*report0['coefficient_frontier_variants']) if p['modulus']==M]
    parent=next((p for p in pool if inverse_leaf_fingerprint(p)==initial['parent_fingerprint']),None)
    if parent is None:raise ValueError('verified seed parent absent from this catalog snapshot')
    chart=dict(certified_chart(parent),modulus=M);B=chart['B'];n=parent['variables']
    free,labels,kernels=free_basis(chart);L,R=chart['L'],chart['R']
    target=planes8(-L*((L*R-1)//M)%8)
    original=initial['coefficients']; replay_decoder(chart,original,kernels)
    support=[raw_cell(B,c['axes'],c['mask'],c['offset']) for c in original if c['kind']=='count']
    row=dict(status='running',parent_modulus=M,child_modulus=8*M,parent_fingerprint=inverse_leaf_fingerprint(parent),
             parent_variables=n,initial_cells=len(support),bank=kind,improvements=[])

    def publish(chosen,reason):
        _,w=first_witness(free,chosen,target)
        meta=[*labels,*(dict(kind='count',axes=a,mask=p,offset=o) for a,p,o,_ in chosen)]
        cert=[dict(spec,weight=k) for i,spec in enumerate(meta) if (k:=digit8(w,i))]
        proof=replay_decoder(chart,cert,kernels)
        count=sum(c['kind']=='count' for c in cert)
        row['improvements'].append(dict(reason=reason,cells=count,arity=dict(Counter(
            len(c['axes']) for c in cert if c['kind']=='count'))))
        row.update(best_cells=count,constructed_variable_count=n+3+count,coefficients=cert,decoder_replay=proof)
        atomic_json(output,row)
        print('THREE BIT',M,len(support),'->',count,reason,flush=True)

    publish(support,'initial_exact_witness');deadline=time.monotonic()+seconds
    columns=[(1<<len(B))-1,*map(pack,B.T)];extra={};stats=None
    if kind=='hub':extra,stats=ranges(columns,0,25)
    # Evaluate all permitted shapes exactly. Their outputs are physical
    # zero-chart functions, not parity surrogates.
    bank=[raw_cell(B,q,0,0) for k in (2,3) for q in combinations(range(n),k)]
    bank.extend(raw_cell(B,q,p,o) for q,(p,o) in extra.items())
    bank=list(dict.fromkeys(bank));bank.sort(key=lambda a:-len(a[0]))
    if exact_one:
        chosen,row_exact=exact_one_search(free,target,support,bank,deadline)
        if len(chosen)<len(support):publish(chosen,'complete_kernel_one_wider_cell')
        rounds=[row_exact]
    elif pair:
        winner,stats_pair=paired_search(free,target,support,bank,deadline,allow_zero=True)
        chosen=support if winner is None else winner
        if winner is not None:publish(winner,'two_wider_cells')
        rounds=[stats_pair]
    else:
        chosen,rounds=search(free,target,support,bank,deadline,max_clean=max_clean,publish=publish)
    row.update(status='finished',num_bank_cells=len(bank),bank_range_census=stats,passes=rounds,pair_search=pair,
               exact_one=exact_one,
               final_support_size=len(chosen),cutoff_cells=51-n-3 if M==16384 else 48-n-3)
    atomic_json(output,row)
    print('THREE BIT completed',M,row['best_cells'],rounds,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json')
    p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--bank',choices=('literal','hub'),default='hub')
    p.add_argument('--seconds',type=int,default=100)
    p.add_argument('--max-clean',type=int,default=12)
    p.add_argument('--pair',action='store_true')
    p.add_argument('--exact-one',action='store_true')
    a=p.parse_args();run(a.source,a.seed,a.output,a.bank,a.seconds,a.max_clean,a.pair,a.exact_one)
