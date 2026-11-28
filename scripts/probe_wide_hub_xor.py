"""Shape-first exact one/two-cell search for the next certified dyadic lift."""
import argparse
import json
from itertools import combinations
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.dyadic_tangent_lift import attach,cell_column,combine,construct,recover,stage,verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def shape_join(d,hub,arity,hashed,target,seconds=75,maximum_hits=20000,other_hub=None):
    if not 4<=arity<=min(d,7) or not 0<=hub<d<=48 or not 1<=seconds<=110 or not 1<=maximum_hits<=20000:
        raise ValueError('bounded exact hub shape join required')
    if (not 0<=target<2**64 or sorted(hashed)!=list(combinations(range(d),2))
            or any(type(v) is not int or not 0<=v<2**64 for v in hashed.values())):
        raise ValueError('complete canonical pair hash table required')
    if other_hub is not None and (not 0<=other_hub<d or other_hub==hub):
        raise ValueError('distinct alternate count hub required')
    lines=[f'{d} {hub} {d if other_hub is None else other_hub} {arity} {seconds} {maximum_hits} {target}',
           ' '.join(str(hashed[p]) for p in combinations(range(d),2))]
    with tempfile.TemporaryDirectory(prefix='cryptoqubo-wide-hub-') as work:
        exe=Path(work)/'wide_hub_xor.exe'
        subprocess.run(['g++','-std=c++17','-O3','-o',str(exe),str(ROOT/'compiler'/'wide_hub_xor.cpp')],
                       timeout=15,check=True,capture_output=True)
        done=subprocess.run([str(exe)],input='\n'.join(lines)+'\n',text=True,timeout=seconds+8,
                            check=True,capture_output=True)
    raw=done.stdout.splitlines()
    tag,state,visit,total,hits,work,*sizes=raw[-1].split()
    if tag!='RESULT' or len(raw)!=int(hits)+1 or len(sizes)!=arity-1 or sum(map(int,sizes))!=int(visit):
        raise ValueError('native shape join protocol mismatch')
    if state=='complete' and total!=visit:raise ValueError('native completion count mismatch')
    result=[]
    for line in raw[:-1]:
        tag,x,y=line.split(); x=int(x);y=int(y)
        if tag!='HIT' or not 0<x<1<<d or not 0<=y<1<<d or x==y:raise ValueError('invalid literal support')
        shapes=tuple(tuple(j for j in range(d) if m>>j&1) for m in (x,y) if m)
        if any(not 2<=len(s)<=arity or (len(s)>3 and hub not in s and other_hub not in s) for s in shapes):
            raise ValueError('out-of-scope shape in native hit')
        result.append(shapes)
    return result,dict(native_status=state,checked_shapes=int(visit),nominal_shapes=int(total),
        checked_by_arity={k:int(n) for k,n in enumerate(sizes,2)},native_hash_hits=int(hits),
        native_table_steps=int(work),shape_search_complete=state=='complete',other_hub=other_hub)


def count_options(cell,ordinary):
    """All signed ranges of width three, exactly on parent rows."""
    if len(cell)<=3:return ((0,0),)
    one,*bits=ordinary
    result=[]
    pool=[bits[i] for i in cell]
    for mask in range(1<<len(cell)):
        hist=[one]
        for j,x in enumerate(pool):
            if mask>>j&1:x^=one
            z=x^one
            high=[hist[0]&z]
            high.extend((a&x)|(b&z) for a,b in zip(hist,hist[1:]))
            high.append(hist[-1]&x);hist=high
        lo=next(i for i,v in enumerate(hist) if v)
        hi=max(i for i,v in enumerate(hist) if v)
        result.extend((mask,o) for o in range(max(0,hi-3),min(lo,len(cell)-3)+1))
    # Prefer centered certificates, which typically avoid local fields.
    return tuple(sorted(result,key=lambda t:(abs(2*t[1]+3-len(cell)),t[0],t[1])))


def run(source,output,hub,arity,seconds,other_hub=None):
    raw=json.loads(source.read_bytes()); parent=raw['best']['certificate']; n=parent['modulus'];d=parent['variables']
    if output.exists() or n!=65536:raise ValueError('new bounded next-width report required')
    data=dict(certified_chart(parent),modulus=n);r=n.bit_length()-1
    g=combine([stage(data,1<<s) for s in range((r+1)//2,r)])
    S=g['span']; ordinary=g['ordinary']; target=g['residue']
    report=dict(status='running',modulus=n,next_modulus=2*n,parent_variables=d,
        parent_fingerprint=inverse_leaf_fingerprint(parent),hub=hub,maximum_arity=arity,
        complete_parent_rows=len(data['B']),attempts=[],best=None)
    atomic_json(output,report)
    pairs={p:S.reduce(cell_column(p,ordinary))[0] for p in combinations(range(d),2)}
    V=BinarySpan(tuple(pairs.values())); Q=BinarySpan(tuple(v for v,_ in V.basis.values()))
    residual,target_code=Q.reduce(target)
    chosen=None; candidates=0; exact=0; failures=0; cache={}
    if residual:
        info=dict(native_status='outside_full_quadratic_span',shape_search_complete=True)
    elif not target:
        info=dict(native_status='affine',shape_search_complete=True); chosen=()
    else:
        rng=Random(2690); salts=[rng.getrandbits(64) for _ in Q.basis]
        def fingerprint(x):
            h=0
            while x:
                bit=x&-x;h^=salts[bit.bit_length()-1];x^=bit
            return h
        hashes={p:fingerprint(Q.reduce(c)[1]) for p,c in pairs.items()}
        hits,info=shape_join(d,hub,arity,hashes,fingerprint(target_code),seconds=seconds,other_hub=other_hub)
        for supports in hits:
            candidates+=1; v=target
            for support in supports:
                for p in combinations(support,2):v^=pairs[p]
            if v:continue
            exact+=1
            choices=[]
            for c in supports:
                if c not in cache:cache[c]=count_options(c,ordinary)
                if not cache[c]:break
                choices.append(cache[c][0])
            if len(choices)<len(supports):failures+=1;continue
            if chosen is None or len(supports)<len(chosen):
                chosen=supports; g['range_cells']=dict(zip(supports,choices))
    info.update(g['report'],hash_candidates_replayed=candidates,exact_quadratic_matches=exact,
        range_failed_matches=failures,distinct_matching_ranges_checked=len(cache),match=chosen,
        rank_of_quadratic_quotient=len(Q.basis))
    report['attempts'].append(info)
    if chosen is not None:
        spec=recover(g,chosen); point=attach(parent,construct(parent,spec),spec); proof=verify(point)
        point['metrics']=metrics(point)
        point['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
        report['best']=dict(rank=shared_leaf_rank(point),certificate=point)
    report['status']='bounded_tangent_probe_complete';atomic_json(output,report)
    print('WIDE SHAPES',info,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--hub',type=int,default=0)
    p.add_argument('--arity',type=int,default=7)
    p.add_argument('--other-hub',type=int)
    p.add_argument('--seconds',type=int,default=90)
    a=p.parse_args();run(a.source,a.output,a.hub,a.arity,a.seconds,a.other_hub)
