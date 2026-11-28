"""Search the exact Z4 repair after fixing the odd states of a three-bit lift."""

import argparse
from collections import Counter,defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.block2_rewrite_context import Atom, digits, times4
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.mod4_sparse_support import SparseSupport
from compiler.three_bit_tangent_module import ZERO8,add8,digit8,even_residual,neg8,planes8
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_three_bit_weighted_rewrite import free_basis,native_scores,raw_cell,times8
from scripts.probe_wider_hub_counts import ranges


class Conditioned:
    def __init__(self,catalog,source):
        entries=json.loads(catalog.read_bytes())['entries'];raw=json.loads(source.read_bytes())
        self.seed=raw.get('best',raw)
        M=self.seed['parent_modulus'];p=next(x for x in entries if x['modulus']==M
                        and inverse_leaf_fingerprint(x)==self.seed['parent_fingerprint'])
        self.C=C=dict(certified_chart(p),modulus=M);self.M=M;self.n=p['variables'];self.B=B=C['B']
        self.F,self.labels,self.kernels=free_basis(C);L,R=(C[k] for k in ('L','R'))
        self.T=planes8(-L*((L*R-1)//M)%8)
        self.odd=[];self.inc=[]
        for s in self.seed['coefficients']:
            if s['kind']!='count':continue
            a=Atom(*raw_cell(B,s['axes'],s['mask'],s['offset']))
            (self.odd if s['weight']&1 else self.inc).append(a)
        self.full=(1<<len(B))-1;self.columns=tuple(map(pack,B.T))
        replay_decoder(C,self.seed['coefficients'],self.kernels)
        self.rhs,self.anchor,self.shifts,retune=even_residual(self.F,[(a.bits,0,0) for a in self.odd],self.T)
        self.free=tuple(v for v,_ in self.shifts)+tuple(retune)
        self.base=Mod4Basis()
        for v in self.free:self.base.insert(v)
        self.replay(self.inc)

    def replay(self,even,bundle=None):
        Q=Mod4Basis()
        for v in (*self.free,*((a.bits,0) for a in even)):Q.insert(v)
        if bundle is not None:
            for v in bundle.bits:Q.insert((v,0))
        r,w=Q.solve(self.rhs)
        if r!=ZERO or w is None:raise AssertionError('conditioned support cannot reconstruct the correction')
        coeff=self.anchor;s=len(self.shifts);off=len(self.free)
        for j,(_,word) in enumerate(self.shifts):coeff=add8(coeff,times8(word,digits(w,j)))
        cells=[(a,1+2*digits(w,s+j)) for j,a in enumerate(self.odd)]
        cells.extend((a,2*digits(w,off+j)) for j,a in enumerate(even) if digits(w,off+j))
        extra=[];extra_count=0
        if bundle is not None:
            u,v=(2*digits(w,off+len(even)+i) for i in (0,1))
            if u or v:
                extra=[dict(kind='count_pair',axes=list(bundle.axes),mask=bundle.mask,
                            offset=bundle.offset,weights=[u,v])];extra_count=bundle.cost
                if bundle.multiplicities:extra[0]['multiplicities']=list(bundle.multiplicities)
                if bundle.cost<2:extra[0]['reuse']=bundle.reuse
        val=ZERO8
        for j,c in enumerate(self.F):val=add8(val,times8(c,digit8(coeff,j)))
        for a,k in cells:val=add8(val,times8((a.bits,0,0),k))
        if extra:
            for bits,k in zip(bundle.bits,extra[0]['weights']):val=add8(val,times8((bits,0,0),k))
        if add8(val,neg8(self.T))!=ZERO8:raise AssertionError('exact modulo-eight reconstruction mismatch')
        choice=[dict(x,weight=k) for j,x in enumerate(self.labels) if (k:=digit8(coeff,j))]
        choice.extend(dict(a.spec(k),kind='count') for a,k in cells);choice.extend(extra)
        proof=replay_decoder(self.C,choice,self.kernels)
        return dict(parent_modulus=self.M,child_modulus=8*self.M,parent_fingerprint=self.seed['parent_fingerprint'],
                    odd_cells=len(self.odd),paid_even_cells=len(cells)-len(self.odd)+extra_count,
                    constructed_variable_count=self.n+3+len(cells)+extra_count,coefficients=choice,decoder_replay=proof)


def range_windows(columns,full,axes,mask):
    """Return all certified four-consecutive-value windows of a signed count."""
    ge=[full]+[0]*len(axes)
    for i,j in enumerate(axes):
        x=columns[j]^(full if mask>>i&1 else 0)
        for k in range(i+1,0,-1):ge[k]|=ge[k-1]&x
    lo=max((i for i,v in enumerate(ge) if v==full),default=0)
    hi=max((i for i,v in enumerate(ge) if v),default=0)
    return [(off,ge[off+2]) for off in range(max(0,hi-3),min(len(axes)-3,lo)+1)]


def bank(g,hub,cap,deadline):
    first,info=ranges([g.full,*g.columns],hub,22)
    result={a:(len(a.axes),a.mask.bit_count()) for a in g.inc}
    for k in (2,3):
        for axes in combinations(range(g.n),k):
            P=[g.columns[j] for j in axes]
            value=P[0]&P[1] if k==2 else (P[0]&P[1])|(P[0]&P[2])|(P[1]&P[2])
            result[Atom(axes,0,0,value)]=(k,0)
    for axes,(p,o) in first.items():
        for off,v in range_windows(g.columns,g.full,axes,p):
            if off==o:result[Atom(axes,p,o,v)]=(len(axes),p.bit_count())
    # Allow shapes that don't touch the designated hub if they already
    # occur in a short union of paid states; these are useful wide patches.
    current=[a.axes for a in (*g.odd,*g.inc)]
    local=sorted({tuple(sorted(set(a)|set(b))) for a,b in combinations(current,2)
           if len(set(a)&set(b))>=2 and 4<=len(set(a)|set(b))<=7},key=lambda a:(-len(a),a))
    wider=[*local,*(a for a in combinations(range(g.n),4) if hub in a),*first]
    examined=0;done=True;vis=set()
    for axes in wider:
        if axes in vis:continue
        vis.add(axes)
        if len(result)>=cap or time.monotonic()>=deadline:done=False;break
        for p in range(0,1<<len(axes),2): # global complement is redundant
            for o,val in range_windows(g.columns,g.full,axes,p):
                a=Atom(axes,p,o,val);result[a]=(len(axes),p.bit_count())
        examined+=1
    return list(result),dict(first_orientation_scope=info,expanded_scope_complete=done,
                expanded_supports=examined,bank_sizes=dict(Counter(len(a.axes) for a in result)),
                union_shapes=len(local),hub=hub)


def triple_rooms(groups,reduce,end,stats):
    """Two nonzero low classes plus a genuine top-plane class."""
    low=defaultdict(list)
    for q in groups:
        if q[0]:low[q[0]].append(q)
    stats['low_buckets']=len(low)
    for _,A in sorted(low.items(),key=lambda item:(len(item[1]),item[0])):
        for i,c in enumerate(A):
            for d in A[i:]:
                stats['same_low_pairs']+=1
                if (stats['same_low_pairs']>=1000000 or
                        stats['same_low_pairs']&1023==0 and time.monotonic()>=end):
                    stats['complete']=False;return
                e=reduce(neg4(add4(c,d)))
                if e[0]:raise AssertionError('equal low classes did not cancel')
                if e!=ZERO and e in groups and (c!=d or len(groups[c])>1):
                    yield c,d,e


def matched_quartet_queries(groups,reduce,witness,prefix,limit,end,stats):
    """Match two pairs, each with equal nonzero lower classes."""
    low=defaultdict(list)
    for q in groups:
        if q[0]:low[q[0]].append(q)
    matches=defaultdict(list);tested=0;yielded=0
    for _,A in sorted(low.items(),key=lambda item:(len(item[1]),item[0])):
        for i,c in enumerate(A):
            for d in A[i:]:
                tested+=1
                if tested&511==0 and time.monotonic()>=end:
                    stats.update(complete=False,class_pairs=tested,scored=yielded);return
                top=reduce(add4(c,d))
                if top==ZERO:continue
                if top[0]:raise AssertionError('quartet pair did not lose its low class')
                M=matches[top]
                L=groups[c];R=groups[d]
                for n,(a,_,u) in enumerate(L):
                    for b,_,v in R[n+1 if c==d else 0:]:
                        if a==b:continue
                        if len(M)>=96:
                            stats['pair_bucket_clipped']=True;break
                        w=witness(add4(add4(u,v),neg4(top)))
                        for x,y,z in M:
                            if a in (x,y) or b in (x,y):continue
                            if yielded>=limit or time.monotonic()>=end:
                                stats.update(complete=False,class_pairs=tested,scored=yielded);return
                            # top has order two. Two exact residual witnesses
                            # consequently close the whole four-cell sum.
                            yield (a,b,x,y),add4(prefix,neg4(add4(w,z)))
                            yielded+=1
                        M.append((a,b,w))
                    if len(M)>=96:break
    stats.update(complete=not stats['pair_bucket_clipped'],class_pairs=tested,scored=yielded)


def permitted_support(origin,kernel,ban):
    choices=[]
    for w in kernel:
        r=add4(origin,w);b=r[0]|r[1]
        if not b&ban:choices.append((b.bit_count(),b))
    return min(choices,default=None)


def scan(g,support,atoms,deadline,*,with_pairs=True,with_triples=False,with_quartets=False,max_queries=60000,
         choice_key=lambda a:(),compatible=lambda ab:True,ban_mask=lambda ab,s:0):
    E=Mod4Basis()
    for v in (*g.free,*((a.bits,0) for a in support)):E.insert(v)
    r,w=E.solve(g.rhs)
    if r!=ZERO:raise AssertionError('seed is not in the conditioned module')
    K=SparseSupport(g.base,[(a.bits,0) for a in support]).kernel(maximum=16384)
    max_queries=min(max_queries,750000000//len(K));offset=len(g.free);mask=(1<<len(support))-1
    selected=set(support)|set(g.odd);prefix=tuple((p>>offset)&mask for p in w)
    strict,_=g.base.quotient();reduce,_=E.quotient();seen=set();groups=defaultdict(list)
    full=True;processed=0
    def witness(u):
        t,v=E.solve(u)
        if t!=ZERO or v is None:raise AssertionError('quotient witness failed original membership')
        return tuple((p>>offset)&mask for p in v)
    for a in atoms:
        if a in selected:continue
        if processed&255==0 and time.monotonic()>=deadline-24:full=False;break
        processed+=1
        for k in (1,2,3):
            val=times4((a.bits,0),k);sig=strict(val)
            key=(sig,choice_key(a))
            if sig==ZERO or key in seen:continue
            seen.add(key);groups[reduce(sig)].append((a,k,sig))
    origin=[()];queries=[prefix];complete=True
    for a,k,v in groups.get(ZERO,[]):
        if len(queries)>=max_queries:complete=False;break
        queries.append(add4(prefix,neg4(witness(v))));origin.append((a,))
    num_single=len(queries)-1;pairs=0;rooms=0
    def split(q):return [(a,witness(add4(v,neg4(q)))) for a,_,v in groups[q]]
    if with_pairs:
        sched=[]
        for c,L in groups.items():
            d=reduce(neg4(c));R=groups.get(d)
            if R is None or d<c:continue
            slots=len(L)*(len(L)-1)//2 if c==d else len(L)*len(R)
            if slots:sched.append((c,d,L,R,slots))
        sched.sort(key=lambda s:(s[0]==ZERO,s[4]))
        for c,d,L,R,_ in sched:
            if not complete or time.monotonic()>=deadline-18:complete=False;break
            U=split(c);V=U if c==d else split(d)
            f=add4(prefix,neg4(witness(add4(c,d))))
            for j,(a,u) in enumerate(U):
                x=add4(f,neg4(u))
                for k in range(j+1 if c==d else 0,len(V)):
                    b,v=V[k]
                    if a==b or not compatible((a,b)):continue
                    if len(queries)>=max_queries:complete=False;break
                    queries.append(add4(x,neg4(v)));origin.append((a,b));pairs+=1
                if not complete:break
            if not complete:break
            rooms+=1
    tickets=dict(scored=0,matched_rooms=0,same_low_pairs=0,complete=True)
    if with_triples:
        # The all-contained chamber is generally tiny. It can reduce the
        # old support even when all one- and two-cell trials have failed.
        for trio in combinations(groups.get(ZERO,[]),3):
            if len(queries)>=max_queries or time.monotonic()>=deadline-18:
                tickets['complete']=False;break
            A=[a for a,_,_ in trio]
            if len(set(A))<3 or not compatible(A):continue
            start=prefix
            for _,_,v in trio:start=add4(start,neg4(witness(v)))
            queries.append(start);origin.append(tuple(A));tickets['scored']+=1
        # Use exact residue classes for the remaining matches. This does
        # not claim to exhaust triples of three distinct nonzero low classes.
        if tickets['complete']:
            for c,d,e in triple_rooms(groups,reduce,deadline-18,tickets):
                if len(queries)>=max_queries or time.monotonic()>=deadline-18:
                    tickets['complete']=False;break
                U=split(c);V=U if c==d else split(d);W=split(e)
                t=add4(prefix,neg4(witness(add4(c,add4(d,e)))))
                for i,(a,x) in enumerate(U):
                    z=add4(t,neg4(x))
                    for j in range(i+1 if c==d else 0,len(V)):
                        b,y=V[j]
                        if a==b:continue
                        u=add4(z,neg4(y))
                        for f,w0 in W:
                            if f in (a,b) or not compatible((a,b,f)):continue
                            if len(queries)>=max_queries or time.monotonic()>=deadline-18:
                                tickets['complete']=False;break
                            queries.append(add4(u,neg4(w0)));origin.append((a,b,f));tickets['scored']+=1
                        if not tickets['complete']:break
                    if not tickets['complete']:break
                if not tickets['complete']:break
                tickets['matched_rooms']+=1
    quart=dict(scored=0,pair_bucket_clipped=False,complete=True)
    if with_quartets:
        direct=0
        for group in combinations(groups.get(ZERO,[]),4):
            if len(queries)>=max_queries or time.monotonic()>=deadline-18:break
            A=tuple(a for a,_,_ in group)
            if len(set(A))<4 or not compatible(A):continue
            a0=prefix
            for _,_,v in group:a0=add4(a0,neg4(witness(v)))
            queries.append(a0);origin.append(A);direct+=1
        for A,q in matched_quartet_queries(groups,reduce,witness,prefix,max_queries-len(queries),deadline-18,quart):
            if compatible(A):queries.append(q);origin.append(A)
        quart['all_contained_scored']=direct
    scores=native_scores([(*x,0) for x in K],[(*x,0) for x in queries],modulus=4)
    winner=None;leading=len(support);banned_checks=0
    for j,(s,i) in enumerate(scores):
        u=add4(queries[j],K[i]);bits=u[0]|u[1];z=s+len(origin[j])
        if bits.bit_count()!=s:raise AssertionError('native score failed bit-exact verification')
        if z<leading:
            bad=ban_mask(origin[j],support)
            if bits&bad:
                # The native unconstrained minimum is an admissible lower
                # bound. Only re-score possible gains if a chart mutation
                # invalidates an incumbent coordinate used by that word.
                banned_checks+=1;valid=permitted_support(queries[j],K,bad)
                if valid is None:continue
                s,bits=valid;z=s+len(origin[j])
        if z<leading:
            leading=z;winner=[a for h,a in enumerate(support) if bits>>h&1]+list(origin[j])
    return winner,dict(start=len(support),best=leading,kernel_words=len(K),weighted_atoms=len(seen),
        bank_finished=full,query_scope_finished=complete,visited_atoms=processed,scored_singles=num_single,
        scored_pairs=pairs,pair_rooms_completed=rooms,query_cap=max_queries,
        triple_slice=tickets if with_triples else None,quartet_slice=quart if with_quartets else None,
        constraints_rescored=banned_checks)


def run(a):
    if (a.output.exists() or not 60<=a.seconds<=160 or not 20000<=a.cap<=100000
            or not 1<=a.max_passes<=16):
        raise ValueError('bounded new conditioned search required')
    def live_atoms(atoms,point):
        keep={(tuple(c['axes']),c['mask'],c['offset']) for c in point['coefficients']
              if c['kind']=='count' and not c['weight']&1}
        return [x for x in atoms if (x.axes,x.mask,x.offset) in keep]
    g=Conditioned(a.catalog,a.seed);deadline=time.monotonic()+a.seconds;live=g.inc
    point=g.replay(live);record=dict(status='running',best=point,passes=[],bank=None)
    atomic_json(a.output,record)
    atoms,record['bank']=bank(g,a.hub,a.cap,deadline-40)
    # The 65536 catalog already has 48 variables; continue past that
    # width if a strict variable-count improvement is still reachable.
    cutoff=8 if g.M==16384 else 12
    while time.monotonic()<deadline-24 and len(live)>cutoff and len(record['passes'])<a.max_passes:
        p,s=scan(g,live,atoms,deadline,with_pairs=not a.one_only,with_triples=a.triples,with_quartets=a.quartets)
        record['passes'].append(s)
        if p is None:break
        new=g.replay(p)
        if new['constructed_variable_count']>=point['constructed_variable_count']:
            raise AssertionError('candidate did not replay a strict improvement')
        point=record['best']=new;live=live_atoms(p,new);atomic_json(a.output,record)
        print('CONDITIONED',g.M,s,point['constructed_variable_count'],flush=True)
    record.update(status='finished',target_paid_even_cells=cutoff)
    atomic_json(a.output,record)
    print('CONDITIONED END',g.M,record['passes'],point['constructed_variable_count'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--hub',type=int,default=0)
    p.add_argument('--cap',type=int,default=52000);p.add_argument('--seconds',type=int,default=125)
    p.add_argument('--max-passes',type=int,default=4)
    p.add_argument('--one-only',action='store_true');p.add_argument('--triples',action='store_true')
    p.add_argument('--quartets',action='store_true');run(p.parse_args())
