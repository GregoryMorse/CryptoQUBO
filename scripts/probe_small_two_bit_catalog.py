"""Exact small-word controls and catalog gain search for the block-two lift."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.current_care_technology import pack
from compiler.two_bit_tangent_lift import construct,verify
from compiler.two_bit_tangent_module import Mod4Basis,ZERO,add4,neg4,planes,tangent4
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_wide_hub_xor import count_options


def synthesize(M,arity):
    parent=compile_shared_inverse_leaf(M);ctx=dict(certified_chart(parent),modulus=M)
    B,L,R=(ctx[k] for k in ('B','L','R')); d=parent['variables']
    if not 8<=M<=512 or d>12 or arity not in (3,4,5):raise ValueError('bounded small block control required')
    ordinary=[(1<<len(B))-1,*map(pack,B.T)]
    S=Mod4Basis();tags=[];kernels={}
    def install(v,tag):S.insert(v);tags.append(tag)
    for j,u in enumerate(ordinary):install((u,0),('affine',j))
    for p in range(1,M.bit_length()-1):
        D=1<<p
        if D*D<2*M or M//D<2:continue
        G,_,K=tangent4(ctx,D,with_kernel=True);kernels[D]=K
        for j,v in enumerate(G):install(v,('translation',D,j))
    target=planes(-L*((L*R-1)//M)%4); quotient,even=S.quotient();q=quotient(target)
    if q==ZERO:found=()
    else:found=None
    prior={};tested=0
    for k in range(2,min(d,arity)+1):
        if found is not None and len(found)<2:break
        for axes in combinations(range(d),k):
            opts=[(p,0) for p in range(1<<k)] if k<=3 else count_options(axes,ordinary)
            for p,o in opts:
                W=(B[:,axes]^[(p>>j)&1 for j in range(k)]).sum(axis=1)-o
                z=(pack(W//2),0);tested+=1
                s1=quotient(z);e=even(s1[0])
                for w,s in enumerate((s1,(0,e),(s1[0],s1[1]^e)),1):
                    if s==ZERO:continue
                    here=(axes,p,o,w,z)
                    if s==q:found=(here,);break
                    if found is None:
                        other=prior.get(quotient(add4(q,neg4(s))))
                        if other is not None and other[:3]!=here[:3]:found=(other,here)
                    prior.setdefault(s,here)
                if found is not None and len(found)==1:break
            if found is not None and len(found)==1:break
    if found is None:return None,dict(tested=tested,distinct_signatures=len(prior),scope_complete=True)
    remaining=target
    for *_,w,z in found:
        for _ in range(w):remaining=add4(remaining,neg4(z))
    residual,x=S.solve(remaining)
    if residual!=ZERO or x is None:raise AssertionError('small block match did not replay')
    phase=[0]*(d+1);trans={D:[0]*(2*(d+1)) for D in kernels}
    for j,tag in enumerate(tags):
        c=(x[0]>>j&1)+2*(x[1]>>j&1)
        if not c:continue
        if tag[0]=='affine':phase[tag[1]]=c
        else:
            _,D,col=tag;trans[D]=[(u-c*int(v))%(4*(M//D)) for u,v in zip(trans[D],kernels[D][:,col])]
    recipe=dict(phase=phase,cells=[dict(axes=list(a),mask=p,offset=o,weight=w) for a,p,o,w,_ in found],
                translations=[dict(D=D,left=v[:d+1],right=v[d+1:]) for D,v in trans.items() if any(v)])
    leaf=construct(parent,recipe);proof=verify(leaf);leaf['metrics']=metrics(leaf)
    leaf['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
    report=dict(status='bounded_tangent_probe_complete',modulus=M,next_modulus=4*M,
                parent_fingerprint=inverse_leaf_fingerprint(parent),best=dict(rank=shared_leaf_rank(leaf),certificate=leaf))
    return report,dict(tested=tested,distinct_signatures=len(prior),scope_complete=len(found)==2,cell_count=len(found))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,nargs='+',required=True)
    p.add_argument('--arity',type=int,default=5);p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args()
    for m in a.modulus:
        out=a.output_dir/f'block_{m*4}.json'
        if out.exists():raise ValueError('will not overwrite an existing small-block report')
        report,info=synthesize(m,a.arity)
        old=compile_shared_inverse_leaf(m*4);prev=shared_leaf_rank(old)
        rank=None if report is None else report['best']['rank']
        row=dict(parent=m,target=m*4,incumbent=prev,candidate=rank,**info)
        if report is None:report=dict(status='complete_bounded_small_block_no_match',**row)
        else:report['comparison']=row
        atomic_json(out,report);print('SMALL BLOCK',row,flush=True)


if __name__=='__main__':main()
