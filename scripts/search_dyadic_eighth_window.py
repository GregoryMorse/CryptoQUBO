#!/usr/bin/env python3
"""Release five terminal states collectively, replacing them with four digits.

The old group contributes512*(5*M7+2*M8+4*(M9+M10+F)) modulo4096.
Unlike the quarter window, M7 is not forced to retain its old majority meaning.
Seven earlier majority ports remain. Both1124and1234digit layouts cover all
eight labels twice. The mixed extra digit3is intentional, not a dyadic-only
assumption. Integer whole-cube audits remain mandatory; no family proof claimed.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_dyadic_quarter_window import run
from scripts.search_free_parent_semantic_cell import split_geometry,energy_grid
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,RIGHT,folded_bits,PARENT_GATES
from sat_qubo.modular_cache import _zero_auxiliary_vector


DIGITS={'eighth_dyadic':(1,1,2,4),'eighth_mixed':(1,2,3,4),'control':(5,2,4,4,4)}


def eighth_geometry(layout='eighth_dyadic',offset=0):
    if layout not in DIGITS or offset not in range(8):raise ValueError('supported layout and eighth offset required')
    if layout=='control' and offset:raise ValueError('source control uses offset0')
    raw=((np.arange(256)[:,None]>>np.arange(8))&1).astype(np.int64)
    old=np.asarray([folded_bits(tuple(row)) for row in raw]);parents=old[:,:15]
    group=old[:,15:20]@np.asarray((1,2,4,8,16));seen=sorted(set(map(int,group)))
    labels=np.asarray([(sum(w*((g>>i)&1) for i,w in enumerate(DIGITS['control']))-offset)%8 for g in range(32)])
    weights=DIGITS[layout];outputs=len(weights);n=15+outputs;options={}
    for g in seen:
        if layout=='control':
            swapped=(g&19)|(((g>>2)&1)<<3)|(((g>>3)&1)<<2)
            options[g]=tuple(dict.fromkeys((g,swapped)))
        else:
            options[g]=tuple(code for code in range(1<<outputs)
                if sum(w*((code>>i)&1) for i,w in enumerate(weights))%8==labels[g])
        if not options[g]:raise AssertionError('observed group has no representation')
    base=parents@np.asarray([1<<i for i in range(15)])
    words=np.concatenate([base|(code<<15) for code in range(1<<outputs)]).astype(np.uint64)
    _,matrix=features(words,n)
    decoded=np.asarray([sum(w*((code>>i)&1) for i,w in enumerate(weights))%8 for code in range(1<<outputs)])
    threshold=(np.repeat(decoded,256)!=np.tile(labels[group],1<<outputs)).astype(np.int64)
    left=(*LEFT[:11],*LEFT[11:18],*(512*w for w in weights));right=(*RIGHT,*([0]*(7+outputs)))
    left_offset=1+offset*512;state_width=7+outputs
    states=((np.arange(1<<state_width)[:,None]>>np.arange(state_width))&1)
    x=(left_offset+(raw@np.asarray(left[:8]))[:,None]+(states@np.asarray(left[11:]))[None,:])%4096
    y=1+raw@np.asarray(right[:8]);parent_codes=parents[:,8:]@np.asarray([1<<i for i in range(7)])
    initial_codes=np.asarray([options[int(g)][0] for g in group])
    semantic=split_geometry(8,state_width,x*y[:,None]%4096==1,parent_codes+(initial_codes<<7))
    linear=[0]*n;pairs={}
    for j,nodes in enumerate(PARENT_GATES[:7]):
        at=8+j;linear[at]+=3
        for i in range(3):
            for k in range(i+1,3):
                key=tuple(sorted((nodes[i],nodes[k])));pairs[key]=pairs.get(key,0)+1
            key=tuple(sorted((nodes[i],at)));pairs[key]=pairs.get(key,0)-2
    domain=tuple(_zero_auxiliary_vector(0,linear,pairs));p=energy_grid(semantic,np.asarray(domain))
    if np.any(p<0) or np.sum(p==0)!=len(words):raise AssertionError('seven-parent domain mismatch')
    expected=semantic['threshold'][np.arange(256)[None,:],
        parent_codes[None,:]+(np.arange(1<<outputs)[:,None]<<7)].ravel()
    if not np.array_equal(expected,threshold):raise AssertionError('group labels disagree with actual inverse semantics')
    # Only identical-weight output permutations are an exact gauge. For1234
    # there is no such permutation; fixing the first chosen code would be wrong.
    gauge=None
    if layout=='eighth_dyadic':gauge=next((g for g in seen if labels[g]==1),None)
    elif layout=='control':gauge=next((g for g in seen if len(options[g])>1),None)
    return dict(layout=layout,offset=offset,granularity='signature',n=n,outputs=outputs,
        parents=parents,parent_count=7,base_width=15,group=group,selector_keys=group,
        selector_signatures={g:g for g in seen},options=options,labels=labels,base=base,
        words=words,matrix=matrix,threshold=threshold,semantic=semantic,domain=domain,
        domain_energy=p,left=left,right=right,left_offset=left_offset,offset_step=512,
        digit_weights=weights,permutation_gauge_key=gauge)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layout',choices=DIGITS,default='eighth_dyadic')
    parser.add_argument('--offset',type=int,choices=range(8),default=0)
    parser.add_argument('--seconds',type=float,default=30)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();case=eighth_geometry(args.layout,args.offset)
    run(args.output,seconds=args.seconds,case_override=case)
