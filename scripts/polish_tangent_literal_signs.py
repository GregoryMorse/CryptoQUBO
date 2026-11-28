"""Exactly minimize the raw QUBO rank over the signs of a fixed tangent lift."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.dyadic_tangent_lift import _atom,attach,construct,verify
from compiler.zero_chart_dyadic_lift import cell_q
from sat_qubo.shared_inverse_leaf import metrics,shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def polish(point):
    parent=point['affine_port_lift']['parent']
    spec=dict(point['affine_port_lift']['spec'])
    cells=spec['cells']
    n,width=parent['variables'],point['variables']
    if (not 1<=len(cells)<=6 or any(len(c) not in (2,3) for c in cells)
            or max(map(abs,point['coefficients']))>32768):
        raise ValueError('fixed six-cell bounded polarity census required')
    base=construct(parent,dict(spec,literal_masks=[0]*len(cells)))
    m=parent['modulus']
    # Polarity only adds multiples of m to the decoded values.
    # This test certifies the unequal-radix tie-break is constant.
    if (base['left_offset']%m==base['right_offset']%m and
            sorted(x%m for x in base['left_weights'])==sorted(x%m for x in base['right_weights'])):
        raise ValueError('cannot ignore varying equal-radix tie break')
    change=[]
    for i,cell in enumerate(cells):
        atom=np.asarray([cell_q(width,n+i,dict(kind='and' if len(cell)==2 else 'majority',
                                               inputs=cell,phase=mask))
                         for mask in range(1<<len(cell))],dtype=np.int64)
        change.append(atom-atom[0])
    q=np.asarray(base['coefficients'],dtype=np.int64)
    active=np.any(np.vstack(change),axis=0)
    frozen=np.abs(q[~active]); pmax=int(frozen.max(initial=0))
    nnz=int(np.count_nonzero(frozen)); norm=int(frozen.sum())
    dims=[range(len(c)) for c in change]
    half=len(cells)//2
    right=list(product(*dims[half:]))
    right_effect=np.asarray([sum((change[i][p,active] for i,p in enumerate(mask,half))) for mask in right])
    best=None
    visited=0
    for left in product(*dims[:half]):
        influence=sum((change[i][p,active] for i,p in enumerate(left)))
        variants=np.abs(q[active]+influence+right_effect)
        qmax=np.maximum(pmax,variants.max(axis=1,initial=0))
        qnnz=nnz+np.count_nonzero(variants,axis=1)
        ql1=norm+variants.sum(axis=1)
        j=int(np.lexsort((ql1,qnnz,qmax))[0])
        candidate=(int(qmax[j]),int(qnnz[j]),int(ql1[j]),left+right[j])
        if best is None or candidate<best:best=candidate
        visited+=len(right)
    spec['literal_masks']=list(best[3])
    result=attach(parent,construct(parent,spec),spec)
    metric=metrics(result)
    if (metric['maxQ'],metric['nnz'],metric['L1'])!=best[:3]:
        raise AssertionError('literal score differs from rebuilt integer polynomial')
    return result,dict(assignments_visited=visited,active_coefficients=int(active.sum()),
                       best_masks=spec['literal_masks'],exact_fixed_cells=True,
                       before=shared_leaf_rank(point),after=shared_leaf_rank(result))


def polish_ranges(point):
    """Exact polarity/interval scan over fixed two- to five-input cells."""
    from compiler.bounded_next_carry_profile import certified_chart
    parent=point['affine_port_lift']['parent']; spec=dict(point['affine_port_lift']['spec'])
    cells=spec['cells']; n=parent['variables']; width=point['variables']; m=parent['modulus']
    if not 1<=len(cells)<=7 or not all(2<=len(c)<=5 for c in cells):
        raise ValueError('bounded seven-cell care range scan required')
    B=certified_chart(parent)['B']; options=[]; atoms=[]
    for j,cell in enumerate(cells):
        allowed=[]
        for mask in range(1<<len(cell)):
            high=B[:,cell]^np.asarray([(mask>>i)&1 for i in range(len(cell))])
            sums=high.sum(axis=1); lo,hi=int(np.min(sums)),int(np.max(sums))
            for offset in range(max(0,hi-3),min(lo,max(0,len(cell)-3))+1):
                allowed.append((mask,offset))
        if not allowed:raise AssertionError('published cell lost its range')
        options.append(allowed)
        atoms.append(np.asarray([_atom(width,n+j,cell,p,o) for p,o in allowed],dtype=np.int64))
    base=construct(parent,dict(spec,literal_masks=[o[0][0] for o in options],
                                     count_offsets=[o[0][1] for o in options]))
    if (base['left_offset']%m==base['right_offset']%m and
            sorted(x%m for x in base['left_weights'])==sorted(x%m for x in base['right_weights'])):
        raise ValueError('cannot ignore varying equal-radix tie break')
    total=math.prod(map(len,options))
    if total>18000000:raise ValueError('bounded exact care sign census work guard')
    delta=[o-o[0] for o in atoms]; del atoms
    active=np.any(np.vstack(delta),axis=0)
    q=np.asarray(base['coefficients'],dtype=np.int64); frozen=np.abs(q[~active]); current=q[active]
    fixed=(int(frozen.max(initial=0)),int(np.count_nonzero(frozen)),int(frozen.sum()))
    # Balance both sides by option count, not cell count. The largest
    # temporary contains only the changed coefficient slice.
    sides=[[],[]]; sizes=[1,1]
    for j in sorted(range(len(cells)),key=lambda i:(-len(options[i]),i)):
        i=int(sizes[1]<sizes[0]); sides[i].append(j);sizes[i]*=len(options[j])
    def sequences(side):return product(*(range(len(options[i])) for i in side))
    left,right=sides
    assert max(sizes)*max(1,int(active.sum()))<=8000000
    suffix=tuple(sequences(right))
    effects=np.asarray([sum((delta[i][p,active] for i,p in zip(right,o)),np.zeros_like(current)) for o in suffix])
    best=None; visited=0
    for pre in sequences(left):
        baseline=current+sum((delta[i][p,active] for i,p in zip(left,pre)),np.zeros_like(current))
        Q=np.abs(baseline+effects)
        peak=np.maximum(fixed[0],Q.max(axis=1,initial=0)); nnz=fixed[1]+np.count_nonzero(Q,axis=1)
        l1=fixed[2]+Q.sum(axis=1); j=int(np.lexsort((l1,nnz,peak))[0]); visited+=len(suffix)
        candidate=(int(peak[j]),int(nnz[j]),int(l1[j]),tuple(sorted(zip(left+right,pre+suffix[j]))))
        if best is None or candidate<best:best=candidate
    opts=[options[i][v] for i,v in best[3]]
    spec['literal_masks']=[p for p,_ in opts]; spec['count_offsets']=[o for _,o in opts]
    result=attach(parent,construct(parent,spec),spec); metric=metrics(result)
    if (metric['maxQ'],metric['nnz'],metric['L1'])!=best[:3] or visited!=total:
        raise AssertionError('integer exact care polarity census did not replay')
    return result,dict(assignments_visited=visited,active_coefficients=int(active.sum()),
        option_counts=list(map(len,options)),best_masks=spec['literal_masks'],best_offsets=spec['count_offsets'],
        exact_fixed_cells=True,before=shared_leaf_rank(point),after=shared_leaf_rank(result))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--care-ranges',action='store_true')
    args=p.parse_args()
    if args.output.exists():raise ValueError('polarity report already exists')
    report=json.loads(args.source.read_bytes())
    candidate,summary=(polish_ranges if args.care_ranges else polish)(report['best']['certificate'])
    proof=verify(candidate)
    candidate['metrics']=metrics(candidate)
    candidate['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
    report['best']=dict(rank=shared_leaf_rank(candidate),certificate=candidate)
    report['literal_optimization']=summary
    atomic_json(args.output,report)
    print('TANGENT_LITERAL_POLARITY',summary,flush=True)


if __name__=='__main__':main()
