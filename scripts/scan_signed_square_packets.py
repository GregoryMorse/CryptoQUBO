"""Exact width screen for one shared top-precision square packet."""

import argparse
from itertools import combinations, product
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_midpoint_extension import pair_keys
from compiler.ternary_shifted_series import _exposed_midpoint,_recycled_midpoint,normal_form
from compiler.ternary_square_packet import balanced_carry_weights,check_midpoint_pairs
from scripts.polish_streaming_fixed_leaf import atomic_json


def pair_cost(vals,modulus,forced=False):
    if not any(vals) and not forced:
        return 0
    diff=[(vals[i+2]-vals[i+3])%modulus for i in (0,4)]
    carry=any((3*vals[i]+vals[i+1]+d)%modulus for i,d in zip((0,4),diff))
    return 2+bool(any(diff))+bool(carry or forced)


def scan(r,maximum_support):
    m=3**r; top=m//3
    A,D=map(dict,_exposed_midpoint(r) if r==12 else _recycled_midpoint(r))
    cert=check_midpoint_pairs(r,A,D)
    x,y=normal_form(r,5 if r==12 else 3)
    strides=tuple(ab for ab in product((0,1,2),repeat=2) if ab!=(0,0))
    existing={}; delta={}
    exact_readouts={(1,3),(2,4)} if r==12 else set()
    for ij in combinations(range(1,r),2):
        forms=pair_keys(r,*ij)
        z=[a.get(k,0) for a in (x,y) for k in forms]
        force=ij in exact_readouts
        old=existing[ij]=pair_cost(z,m,force)
        for a,b in strides:
            for off in range(4):
                for w in (-1,1):
                    z2=z.copy()
                    z2[off]=(z[off]-2*top*w*a)%m
                    z2[4+off]=(z[4+off]-2*top*w*b)%m
                    delta[ij,off,w,a,b]=old-pair_cost(z2,m,force)
    rows=[]
    # One feature per trit: the raw signed t or its signed square s*t*t.
    # Fix the sign of the first feature because a global negation leaves a
    # square unchanged. The packet may be used by either or both decoders.
    offsets={(0,0):0,(1,1):1,(1,0):2,(0,1):3}
    for k in range(2,maximum_support+1):
        nr=0; winners=0; best=None
        cost=2+len(balanced_carry_weights((k+1)//3))
        for sites in combinations(range(1,r),k):
            links=[((sites[i],sites[j]),i,j) for i,j in combinations(range(k),2)]
            for kinds in product((0,1),repeat=k):
                templates=[(ij,offsets[kinds[i],kinds[j]],i,j) for ij,i,j in links]
                for rest in product((-1,1),repeat=k-1):
                    signs=(1,*rest)
                    for a,b in strides:
                        saved=sum(delta[ij,off,signs[i]*signs[j],a,b] for ij,off,i,j in templates)
                        nr+=1; net=saved-cost
                        winners+=net>0
                        if best is None or net>best['net_variable_saving']:
                            best=dict(net_variable_saving=net,pair_variables_removed=saved,packet_added=cost,
                                      sites=sites,feature_kinds=kinds,signs=signs,decoder_coefficients=(a,b))
        rows.append(dict(support=k,examined=nr,positive_width_cases=winners,best=best))
    return dict(exponent=r,leading_pairs=cert,pair_template_variables=2*r-1+sum(existing.values()),
                scope='one mod-three packet, one feature per trit, no side constraints on input trits',results=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path);p.add_argument('--support',type=int,choices=range(2,6),default=4)
    p.add_argument('--exponents',type=int,nargs='+',choices=range(5,13),default=(11,12))
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh exact packet receipt required')
    data=[]
    for r in a.exponents:
        row=scan(r,a.support);data.append(row);atomic_json(a.output,data)
        print(r,[(x['support'],x['examined'],x['best']['net_variable_saving'],x['positive_width_cases']) for x in row['results']],flush=True)
