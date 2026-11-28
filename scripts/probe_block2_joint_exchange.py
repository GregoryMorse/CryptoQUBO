"""Exact candidate replay for bounded weighted Z4 block cell replacements."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.block2_rewrite_context import Atom,Context,times4
from compiler.two_bit_tangent_module import ZERO
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_two_bit_tangent_module import scalar
from scripts.probe_wider_hub_counts import ranges


LOW=(1<<32)-1
def plus(a,b):return a^b^(((a&b)&LOW)<<32)
def neg(a):return a^((a&LOW)<<32)


def homomorphism(basis,rows,seed=2706):
    """32 random Z4 characters, independently annihilating the free module."""
    R=Random(seed);units=sorted(basis.unit.items());evens=sorted(basis.even.items());lambdas=[]
    for _ in range(32):
        a=R.getrandbits(rows);b=R.getrandbits(rows)
        for p,(v,_) in evens:
            if (a&v).bit_count()&1:a^=1<<p
        for p,(v,_) in units:
            q=scalar((a,b),v)
            if q&1:raise AssertionError('sampled character missed doubled unit')
            if q:b^=1<<p
        if any(scalar((a,b),v) for _,(v,_) in units) or any((a&v).bit_count()&1 for _,(v,_) in evens):
            raise AssertionError('sampled mod-four character missed a generator')
        lambdas.append((a,b))
    def f(v):
        h=0
        for i,x in enumerate(lambdas):
            k=scalar(x,v);h|=(k&1)<<i;h|=(k>>1)<<(i+32)
        return h
    return f


def native(exe,keys,seed,seconds,width,saving,hits):
    d=len(seed)
    source=f'{len(keys)} {d} {seconds} {hits} {width} {saving}\n'+ ' '.join(map(str,keys))+'\n'+' '.join(map(str,seed))+'\n'
    q=subprocess.run([str(exe)],input=source,text=True,timeout=seconds+9,check=True,capture_output=True)
    rows=q.stdout.splitlines(); tag,status,phase,count,windows,steps=rows[-1].split()
    if tag!='RESULT':raise ValueError('invalid block-four native protocol')
    result=[]
    for row in rows[:-1]:
        if row.startswith('COMPLETE '):continue
        label,drop,*add=row.split(); drop=int(drop);add=tuple(map(int,add))
        if (label!='HIT' or not 0<drop<1<<d or drop.bit_count()>width or len(add)>2
                or drop.bit_count()-len(add)<saving or any(not 0<=j<len(keys) for j in add)):
            raise ValueError('invalid block-four candidate window')
        result.append((drop,add))
    if len(result)!=int(count):raise ValueError('block-four hit count changed')
    return result,dict(native_status=status,complete=phase=='2',completed_windows=int(windows),
                       native_iterations=int(steps),hash_hits=len(result))


def weighted_union(items):
    collected={}
    for a,k in items:collected[a]=(collected.get(a,0)+k)%4
    return [(a,k) for a,k in collected.items() if k]


def build_bank(g,kind,fingerprint,cap):
    Q,_=g.base.quotient();pairs={p:g.ordinary[p[0]+1]&g.ordinary[p[1]+1] for p in combinations(range(g.d),2)}
    widths={};range_info=None
    if kind=='hub':widths,range_info=ranges(g.ordinary,0,25)
    keys=[];items=[];bucket={};norms={};seen=Counter();aliases=0;complete=True
    def component(z,weight):return times4((z,0),weight)
    for c in (*pairs,*combinations(range(g.d),3),*widths):
        sig=0
        for p in combinations(c,2):sig^=pairs[p]
        opts=((p,0) for p in range(1<<len(c))) if len(c)<=3 and kind=='literal' else (widths.get(c,(0,0)),)
        for p,o in opts:
            seen[len(c)]+=1
            at=((p.bit_count()-o)//2)&1; affine=g.ordinary[0] if at else 0
            for i,j in enumerate(c):
                if at^((((p^(1<<i)).bit_count()-o)//2)&1):affine^=g.ordinary[j+1]
            z=sig^affine; f=fingerprint((z,0));a=Atom(c,p,o,z)
            for weight,h in ((1,f),(2,(f&LOW)<<32),(3,neg(f))):
                group=bucket.get(h)
                if group is not None:
                    v=Q(component(z,weight));same=False
                    for i in group:
                        if i not in norms:norms[i]=Q(component(items[i][0].bits,items[i][1]))
                        if v==norms[i]:same=True;break
                    if same:aliases+=1;continue
                    norms[len(items)]=v
                if len(items)==cap:complete=False;break
                bucket.setdefault(h,[]).append(len(items));keys.append(h);items.append((a,weight))
            if not complete:break
        if not complete:break
    return keys,items,dict(bank_size=len(keys),signature_aliases_removed=aliases,options_tested=dict(seen),
        complete_weighted_bank=complete and (range_info is None or range_info['complete_centered_hub_range_census']),
        range_census=range_info)


def run(source,output,seconds,max_removed,saving,kind,cap):
    if output.exists() or not 15<=seconds<=100 or not 4<=max_removed<=8 or not 1<=saving<=3 or not 1000<=cap<=150000:
        raise ValueError('bounded joint weighted rewrite required')
    old=json.loads(source.read_bytes())['best']['certificate'];g=Context(old)
    option=g.report();atomic_json(output,option);f=homomorphism(g.base,len(g.B))
    keys,atoms,info=build_bank(g,kind,f,cap)
    seed=g.incumbent;current=seed
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='cryptoqubo-joint-block-') as tmp:
        exe=Path(tmp)/'block4_patch_join.exe'
        subprocess.run(['g++','-std=c++17','-O3','-o',str(exe),str(ROOT/'compiler'/'block4_patch_join.cpp')],
                       check=True,timeout=16,capture_output=True)
        for j in range(3):
            left=int(seconds-(time.monotonic()-start)-1)
            if left<5 or len(current)<3:break
            hashes=[f(times4((a.bits,0),k)) for a,k in current]
            hits,scope=native(exe,keys,hashes,left,max_removed,saving,1024)
            best=None;replayed=0;invalid=0
            for drop,new in hits:
                leaf=weighted_union([*(t for i,t in enumerate(current) if not drop>>i&1),*(atoms[i] for i in new)])
                if len(leaf)>=len(current) or g.base.solve(g.residual(leaf))[0]!=ZERO:
                    invalid+=1;continue
                replayed+=1
                if best is None or len(leaf)<len(best):best=leaf
            option['attempts'].append(dict(scope,**info,starting_count=len(current),exact_replayed=replayed,
                                           rejected=invalid,new_count=None if best is None else len(best)))
            print('JOINT BLOCK',option['attempts'][-1],flush=True)
            if best is None:break
            current=best
            if len(current)<=9:break
    if len(current)<len(seed):option['best']=g.rebuild(current)
    option['status']='bounded_tangent_probe_complete';atomic_json(output,option)
    print('JOINT RANK',None if option['best'] is None else option['best']['rank'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=95);p.add_argument('--max-removed',type=int,default=5)
    p.add_argument('--min-saving',type=int,default=1);p.add_argument('--bank',choices=('literal','hub'),required=True)
    p.add_argument('--bank-cap',type=int,default=130000)
    a=p.parse_args();run(a.source,a.output,a.seconds,a.max_removed,a.min_saving,a.bank,a.bank_cap)
