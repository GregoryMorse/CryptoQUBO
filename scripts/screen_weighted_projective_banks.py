"""Chart-first test for exact weighted-sum digit banks."""

import argparse
from itertools import combinations_with_replacement,product
import json
from math import gcd
from pathlib import Path
import sys
import time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import PARENT_FIELDS,_parent_chart
from scripts.search_projective_banks_from_energy import readout_from_bank
from scripts.screen_three_state_projective_palettes import UNIVERSAL_DIGITS
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(p,s,maxweight,extent,seconds):
    raw=compile_shared_inverse_leaf(p)
    parent={k:raw[k] for k in PARENT_FIELDS}
    p,d,roots,rows,_,_,x,y=_parent_chart(parent,None)
    mask=rows[:,1:]
    if not np.array_equal(mask[:len(mask)//2],1-mask[len(mask)//2:][::-1]):
        raise ValueError('no exact complement chart')
    if (2*extent+1)**d>2_000_000:
        raise ValueError('bounded target palette is too large')
    vv=np.asarray(list(product(range(-extent,extent+1),repeat=d)),dtype=np.int16)
    tt=vv@(2*mask[:len(mask)//2]-1).T
    # Complemented roots have the same nonzero projective slope.  Across
    # two different slopes, sharing a target fiber kills every digit change.
    # Filter on distinct reflectively identified targets before solving a kernel.
    v=np.sort(np.abs(tt),axis=1)
    ok=(np.diff(v,axis=1)!=0).all(axis=1)
    tt=tt[ok];vv=vv[ok];v=v[ok]
    digit=UNIVERSAL_DIGITS[p];R=np.random.default_rng(2824)
    bit=(np.arange(1<<s)[:,None]>>np.arange(s))&1
    total=0;qualified=0;fits=0;profiles=0;arith=0;ans=None;best_fibers=0;cut=False
    stop=time.monotonic()+seconds
    for w in combinations_with_replacement(range(1,maxweight+1),s):
        if time.monotonic()>=stop:
            cut=True;break
        if gcd(*w)!=1:
            continue
        S=sum(w);count=np.bincount(bit@w,minlength=S+1)
        total+=1
        good=np.flatnonzero(count[:S//2+1]>=3)
        best_fibers=max(best_fibers,len(good))
        if len(good)<len(roots)//2:
            continue
        qualified+=1
        mask=((v[:,0]%2)==(S%2))&(v[:,-1]<=S)
        at=np.flatnonzero(mask)
        if len(at):
            r=(S-np.abs(tt[at]))//2
            at=at[(count[r]>=3).all(axis=1)]
        truth=bit@w; done=set()
        for j in at:
            if time.monotonic()>=stop:
                cut=True;break
            low=(S+tt[j])//2
            # Deduplicate genuinely identical thresholds, not their signs.
            sid=tuple(map(int,low))
            if sid in done:
                continue
            done.add(sid); fits+=1
            z=[np.flatnonzero(truth==i) for i in (*low,*(S-low[::-1]))]
            status,vals=readout_from_bank(rows,(x,y),bit,z,p,digit,R)
            profiles+=status>=1;arith+=status>=2
            if vals is not None:
                ans=dict(output_radix=w,scaled_input_slope=vv[j].tolist(),output_targets=list(map(int,low)),
                         readout=vals,ground_words=[x.tolist() for x in z])
                break
        if ans or cut:
            break
    return dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_width=d,bank_width=s,
                number_of_digits=len(digit),maximum_output_weight=maxweight,root_slope_extent=extent,
                bank_radixes_checked=total,maximum_usable_target_pairs=best_fibers,
                enough_ground_fibers=qualified,affine_target_charts=fits,exposed_linear_kernels=profiles,
                possible_three_state_readouts=arith,timeout=cut,candidate=ans)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('output',type=Path)
    a.add_argument('--prime',type=int,choices=(11,13,29),default=13)
    a.add_argument('--width',type=int,choices=range(4,9),default=6)
    a.add_argument('--maxweight',type=int,choices=range(2,13),default=9)
    a.add_argument('--extent',type=int,choices=range(1,6),default=4)
    a.add_argument('--seconds',type=int,choices=range(1,91),default=40)
    q=a.parse_args()
    if q.output.exists():
        a.error('fresh receipt required')
    r=run(q.prime,q.width,q.maxweight,q.extent,q.seconds)
    atomic_json(q.output,r);print(r,flush=True)
