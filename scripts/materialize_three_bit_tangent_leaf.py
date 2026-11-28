"""Convert a replayed three-bit count witness into a portable typed QUBO."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.bounded_next_carry_profile import certified_chart
from compiler.two_bit_tangent_lift import construct,verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_tangent_module import replay_decoder
from scripts.probe_three_bit_weighted_rewrite import free_basis


def materialize(parent, choice, kernels):
    """Accumulate decoder shifts, leaving the affine parent polynomial intact."""
    M,n=parent['modulus'],parent['variables'];phase=[0]*(n+1)
    shifts={D:np.zeros(2*(n+1),dtype=np.int64) for D in kernels};cells=[];bundles=[]
    for c in choice:
        w=c.get('weight')
        if c['kind']=='affine':
            j=c['axis'];phase[j]=(phase[j]+w)%8
        elif c['kind']=='translation':
            D=c['D'];shifts[D]-=w*kernels[D][:,c['column']]
        elif c['kind']=='count':
            cells.append({**{key:c[key] for key in ('mask','offset','weight')},'axes':list(c['axes'])})
        elif c['kind']=='count_pair':
            b={**{key:c[key] for key in ('mask','offset','weights')},'axes':list(c['axes'])}
            if 'multiplicities'in c:b['multiplicities']=list(c['multiplicities'])
            if 'reuse'in c:b['reuse']=c['reuse']
            bundles.append(b)
        else:raise ValueError('unknown three-bit witness label')
    actions=[]
    for D,x in shifts.items():
        x=x%(8*(M//D))
        if np.any(x):actions.append(dict(D=D,left=x[:n+1].tolist(),right=x[n+1:].tolist()))
    spec=dict(phase=phase,translations=actions,cells=cells)
    if bundles:spec['bundles']=bundles
    return construct(parent,spec,block_bits=3)


def run(catalog,witness,output):
    from scripts.publish_verified_tangent_lift import independent_zeros
    if output.exists():raise ValueError('typed materialization cannot overwrite an existing artifact')
    raw=json.loads(witness.read_bytes());r=raw.get('best',raw);d=json.loads(catalog.read_bytes())
    parent=next(x for x in (*d['entries'],*d.get('coefficient_frontier_variants',[]))
                if x['modulus']==r['parent_modulus'] and inverse_leaf_fingerprint(x)==r['parent_fingerprint'])
    chart=dict(certified_chart(parent),modulus=parent['modulus']);_,_,K=free_basis(chart)
    replay_decoder(chart,r['coefficients'],K)
    leaf=materialize(parent,r['coefficients'],K);v=verify(leaf)
    independent_zeros(leaf,v['all_zero_words'])
    leaf['metrics']=metrics(leaf);leaf['verification']={k:q for k,q in v.items() if k!='all_zero_words'}
    rank=shared_leaf_rank(leaf)
    atomic_json(output,dict(status='bounded_tangent_probe_complete',source_witness=witness.as_posix(),
        parent_fingerprint=r['parent_fingerprint'],best=dict(rank=rank,certificate=leaf),
        automatic_admission=False))
    print(rank,leaf['metrics'],v['unit_pairs'],v['independent_basis_points'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--witness',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.witness,a.output)
