"""Independent product polarities with exact linear trace compensation.

For z=(a xor c)(b xor d), ab=(-1)**(c+d)*z+d*a+c*b-c*d.
This identity changes the Boolean relation geometry without changing decoded
arithmetic or retaining another state. One incident polarity per input is
fixed by global input complementation; the six-edge1024 graph has128 classes.
Each class has an independently checked integer AND-cell feasibility seed.
Only exact full-cube and fully counted COPY/offset results may be reported.
"""
from __future__ import annotations
import argparse
from itertools import combinations,product
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_sector_trace_mobius_leaf import class_problem,compile_leaf,verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.search_trace_relation_window import solve_window,assert_counted_geometry
from scripts.search_free_orbit_fiber_rechart import copied_quality


def polarity_classes():
    parent=class_problem(10,folded_high=True);k=parent['k']
    edges=[tuple(i for i in range(k) if mask>>i&1) for mask in parent['masks'][k:]]
    if any(len(edge)!=2 for edge in edges):raise AssertionError('pairwise graph required')
    anchors=set();seen=set()
    for e,edge in enumerate(edges):
        for port,node in enumerate(edge):
            if node not in seen:anchors.add((e,port));seen.add(node)
    free=[(e,p) for e in range(len(edges)) for p in range(2) if (e,p) not in anchors]
    if len(free)!=7:raise AssertionError('expected128 global-input gauge classes')
    rows=[]
    for values in product((0,1),repeat=len(free)):
        corners=[[0,0] for _ in edges]
        for (e,p),v in zip(free,values):corners[e][p]=v
        rows.append(tuple(map(tuple,corners)))
    return tuple(rows)


def polarity_case(corners):
    parent=class_problem(10,folded_high=True);k=parent['k'];g=len(parent['masks']);m=1024
    edges=[tuple(i for i in range(k) if mask>>i&1) for mask in parent['masks'][k:]]
    corners=tuple(map(tuple,corners))
    if len(corners)!=len(edges) or any(len(t)!=2 or any(v not in (0,1) for v in t) for t in corners):
        raise ValueError('one Boolean corner per nonlinear product required')
    linear=[0]*g;pairs={};constant=0
    trace=list(parent['trace_weights']);offset=parent['trace_offset']
    for e,((a,b),(c,d)) in enumerate(zip(edges,corners)):
        z=k+e;sa=1-2*c;sb=1-2*d;w=parent['trace_weights'][z]
        constant+=c*d;linear[a]+=sa*d;linear[b]+=sb*c;linear[z]+=3-2*c-2*d
        for i,j,value in ((a,b,sa*sb),(a,z,-2*sa),(b,z,-2*sb)):
            key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+value
        trace[a]=(trace[a]+w*d)%m;trace[b]=(trace[b]+w*c)%m
        trace[z]=w*sa*sb%m;offset=(offset-w*c*d)%m
    known=tuple(linear)+tuple(pairs.get(pair,0) for pair in combinations(range(g),2))+(constant,)
    selected=[]
    for word in range(1<<k):
        row=[(word>>i)&1 for i in range(k)]
        row.extend((row[a]^c)*(row[b]^d) for (a,b),(c,d) in zip(edges,corners))
        selected.append(sum(v<<i for i,v in enumerate(row)))
    selected=np.asarray(selected,dtype=np.int64)
    bits,F=features(np.arange(1<<g,dtype=np.uint64),g)
    u=(1+bits.astype(np.int64)@np.asarray(parent['right_weights']))%m
    t=(offset+bits.astype(np.int64)@np.asarray(trace))%m
    valid=(t-u)*u%m==1
    energy=F.astype(np.int64)@np.asarray(known,dtype=np.int64)
    if np.any(energy<(~valid).astype(np.int64)) or np.any(energy[selected]):
        raise AssertionError('independent polarity/trace compensation failed its complete cube')
    problem=dict(parent,masks=tuple(range(g)),coefficients=known,zero_rows=bits[selected].tolist(),
                 trace_weights=tuple(trace),trace_offset=offset)
    case=dict(problem=problem,bits=bits,F=F.astype(float),integerF=F.astype(np.int64),
        valid=valid,selected=selected,known_cell_q=known,force_seeded_master=True,
        family='independently_oriented_product_cells_with_exact_trace_compensation',
        corners=corners,edges=edges)
    assert_counted_geometry(problem,0)
    if copied_quality(compile_leaf(problem))[0]!=26:raise AssertionError('polarity changed the variable budget')
    verify_sector_witnesses(problem,compile_leaf(problem))
    return case


def run(shard,output,seconds=45,maximum_gauges=48):
    import gurobipy as gp
    if not 0<=shard<8 or not 1<=seconds<=60 or not 1<=maximum_gauges<=128:
        raise ValueError('bounded sixteen-class polarity shard required')
    started=time.monotonic();deadline=started+seconds;records=[];best=None;bounded=None
    classes=polarity_classes();indices=list(range(16*shard,16*(shard+1)))
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for index in indices:
            if time.monotonic()>=deadline:break
            case=polarity_case(classes[index]);limit=min(deadline,time.monotonic()+seconds/16)
            leaf,solves,proof=solve_window(case,env,limit,maximum_gauges=maximum_gauges)
            row=dict(index=index,corners=classes[index],solves=solves,negative_proof=proof)
            if leaf is not None:
                leaf['class_product_masks']=[];leaf['polarity_corners']=classes[index]
                row['COPY_quality']=leaf['COPY_quality']
                if best is None or tuple(leaf['COPY_quality'])<tuple(best['COPY_quality']):best=leaf
                if leaf['COPY_quality'][1]<=2 and (bounded is None or tuple(leaf['COPY_quality'])<tuple(bounded['COPY_quality'])):
                    bounded=leaf;print(dict(event='verified26_port_maxQ2',shard=shard,index=index,quality=leaf['COPY_quality']),flush=True)
            records.append(row)
    result=dict(format='cryptoqubo.independent-product-polarity.v1',modulus=1024,shard=shard,
        tested=len(records),proposed=len(indices),canonical_product_polarity_classes=128,records=records,
        best_variable_first_certificate=best,best_maxQ2_certificate=bounded,seconds=time.monotonic()-started,
        public_catalog_mutated=False,global_minimality_proved=False,uniform_linear_recurrence_proved=False,
        scope='All128 corner assignments modulo global input-complement equivalence, split into8 shards. Finite gauge/time search within each known-feasible graph; absence of maxQ2 is not global infeasibility.')
    atomic_json(output,result);print(dict(shard=shard,tested=len(records),best=best['COPY_quality'] if best else None),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--shard',type=int,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--maximum-gauges',type=int,default=48)
    a=p.parse_args();run(a.shard,a.output,a.seconds,a.maximum_gauges)
