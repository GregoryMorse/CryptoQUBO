"""Release retained low product coordinates using exact majority identities.

bd=MAJ(a,b,d)+2abd-ab-ad; 2abc=ab+ac+bc-MAJ(a,b,c).
Both change real exposed radix coordinates, not just gauges or a Sidon proxy.
At2048, compress equal half-modulus outputs only AFTER these exact rewrites.
Feasibility is unbounded LP first. Every positive faces complete integer cube
and all-unit audits; all COPY and affine offset ports remain counted.
"""
from pathlib import Path
from itertools import combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_sector_trace_mobius_leaf import class_problem,compile_leaf,verify_sector_witnesses
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.search_trace_relation_window import solve_window,assert_counted_geometry
from scripts.search_free_orbit_fiber_rechart import copied_quality


def partitions(size,blocks):
    if not 3<=size<=5 or blocks not in (2,3):raise ValueError('small finite cell grammar only')
    rows=[]
    def visit(index,current):
        if index==size:
            if len(current)==blocks:rows.append(tuple(tuple(group) for group in current))
            return
        for group in current:
            group.append(index);visit(index+1,current);group.pop()
        if len(current)<blocks:
            current.append([index]);visit(index+1,current);current.pop()
    visit(0,[])
    return tuple(rows)


def rewritten_trace(variant):
    if variant not in ('pair','cubic','cubic_pair'):raise ValueError('explicit majority identity variant required')
    parent=class_problem(11,folded_high=True);m=2048;trace=list(parent['trace_weights'])
    right=list(parent['right_weights']);rows=[list(row) for row in parent['zero_rows']]
    roles=list(parent['masks']);index={mask:i for i,mask in enumerate(roles)}
    if variant in ('cubic','cubic_pair'):
        weight=trace[index[7]]
        if weight%2:raise ValueError('even cubic weight is required; no fractional radix allowed')
        for mask in (3,5,6):trace[index[mask]]=(trace[index[mask]]+weight//2)%m
        trace[index[7]]=-weight//2%m;roles[index[7]]='MAJ(a,b,c)'
        for row in rows:row[index[7]]=int(row[0]+row[1]+row[2]>=2)
    if variant in ('pair','cubic_pair'):
        weight=trace[index[10]]
        for mask in (3,9):trace[index[mask]]=(trace[index[mask]]-weight)%m
        roles[index[10]]='MAJ(a,b,d)'
        for row in rows:
            row[index[10]]=int(row[0]+row[1]+row[3]>=2)
            row.append(row[0]*row[1]*row[3])
        trace.append(2*weight%m);right.append(0);roles.append('AND(a,b,d)')
    for old,new in zip(parent['zero_rows'],rows):
        if (sum(a*b for a,b in zip(old,parent['trace_weights']))-
                sum(a*b for a,b in zip(new,trace)))%m:
            raise AssertionError('majority rewrite changed the exact trace residue')
    return dict(parent,trace_weights=tuple(trace),right_weights=tuple(right),zero_rows=rows,
                masks=tuple(range(len(trace))),state_roles=roles,variant=variant)


def majority_case(variant,partition):
    raw=rewritten_trace(variant);m=raw['modulus'];half=m//2;k=raw['k']
    top=tuple(i for i in range(k,len(raw['masks'])) if raw['trace_weights'][i]==half)
    if sorted(v for group in partition for v in group)!=list(range(len(top))):
        raise ValueError('complete disjoint top-sector partition required')
    keep=tuple(i for i in range(len(raw['masks'])) if i not in top)
    rows=[[row[i] for i in keep]+[sum(row[top[j]] for j in group)%2 for group in partition]
          for row in raw['zero_rows']]
    g=len(rows[0]);trace=tuple(raw['trace_weights'][i] for i in keep)+(half,)*len(partition)
    right=tuple(raw['right_weights'][i] for i in keep)+(0,)*len(partition)
    bits,F=features(np.arange(1<<g,dtype=np.uint64),g)
    selected=np.asarray([sum(int(v)<<i for i,v in enumerate(row)) for row in rows],dtype=np.int64)
    u=(1+bits.astype(np.int64)@np.asarray(right))%m
    t=(2+bits.astype(np.int64)@np.asarray(trace))%m;valid=(t-u)*u%m==1
    if len(set(map(int,selected)))!=1<<k or not np.all(valid[selected]):
        raise AssertionError('majority rechart lost an input or unit witness')
    problem=dict(raw,masks=tuple(range(g)),zero_rows=rows,trace_weights=trace,right_weights=right,
        coefficients=(0,)*(g*(g+1)//2+1))
    case=dict(problem=problem,bits=bits,F=F.astype(float),integerF=F.astype(np.int64),valid=valid,
        selected=selected,family='majority_identity_low_radix_rechart_and_collective_top_parity',
        variant=variant,partition=partition,raw_removed_roles=tuple(raw['state_roles'][i] for i in top))
    if variant=='pair' and tuple(map(tuple,partition))==((0,3,4),(1,),(2,)):
        # abc+abd+cd = MAJ(ab,c,d) in GF(2), because ab is already exposed.
        # This specific three-output graph has a direct AND/MAJ circuit, not
        # merely arithmetically valid witness metadata. Audit the whole cube.
        linear=[0]*g;pairs={}
        gates=[('AND',(0,1),6),('AND',(0,2),7),('AND',(1,2),8),
               ('AND',(0,3),9),('MAJ',(0,1,3),10),('AND',(0,4),11),
               ('MAJ',(6,2,3),12),('AND',(1,4),13),('AND',(0,5),14)]
        for kind,inputs,out in gates:
            linear[out]+=3
            for i,j in combinations(inputs,2):
                key=tuple(sorted((i,j)));pairs[key]=pairs.get(key,0)+1
            for i in inputs:
                key=tuple(sorted((i,out)));pairs[key]=pairs.get(key,0)-2
        known=tuple(linear)+tuple(pairs.get(pair,0) for pair in combinations(range(g),2))+(0,)
        energy=case['integerF']@np.asarray(known,dtype=np.int64)
        if np.any(energy<(~valid).astype(np.int64)) or np.any(energy[selected]):
            raise AssertionError('the explicit majority circuit failed its full integer cube')
        case.update(known_cell_q=known,force_seeded_master=True)
        problem['coefficients']=known
    assert_counted_geometry(problem,0)
    if copied_quality(compile_leaf(problem))[0]!=g+k+10:raise AssertionError('unaccounted COPY/offset port')
    verify_sector_witnesses(problem,compile_leaf(problem))
    return case


def proposals(mode):
    if mode=='pair_two':return [('pair',p) for p in partitions(5,2)]
    if mode=='pair_three':return [('pair',p) for p in partitions(5,3)]
    if mode=='cubic_two':return ([('cubic',p) for p in partitions(3,2)]+
                               [('cubic_pair',p) for p in partitions(4,2)])
    raise ValueError('finite majority rechart mode required')


def run(mode,output,seconds=90):
    import gurobipy as gp
    if not 1<=seconds<=120:raise ValueError('finite majority-window budget required')
    begin=time.monotonic();deadline=begin+seconds;pending=proposals(mode);records=[];best=None;bounded=None
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for variant,partition in pending:
            if time.monotonic()>=deadline:break
            case=majority_case(variant,partition);g=case['bits'].shape[1]
            objective='COPY' if g+case['problem']['k']+10==30 else 'shared'
            limit=min(deadline,time.monotonic()+seconds/len(pending))
            leaf,solves,proof=solve_window(case,env,limit,maximum_gauges=48,objective=objective)
            row=dict(variant=variant,partition=partition,objective=objective,solves=solves,fixed_graph_negative_proof=proof)
            if leaf:
                leaf['class_product_masks']=[];leaf['majority_identity_variant']=variant;leaf['top_partition']=partition
                row['COPY_quality']=leaf['COPY_quality'];row['shared_metrics']=leaf['metrics']
                rank=lambda l:(l['variables'],l['metrics']['maxQ'],l['metrics']['nnz'],l['metrics']['L1'])
                if best is None or rank(leaf)<rank(best):best=leaf
                if leaf['metrics']['maxQ']<=2 and (bounded is None or rank(leaf)<rank(bounded)):bounded=leaf
                print(dict(event='verified_majority_rechart',variant=variant,partition=partition,
                           shared=(leaf['variables'],leaf['metrics']['maxQ']),COPY=leaf['COPY_quality']),flush=True)
            records.append(row)
    report=dict(format='cryptoqubo.majority-trace-rechart.v1',modulus=2048,mode=mode,tested=len(records),
        proposed=len(pending),records=records,best_certificate=best,best_shared_maxQ2_certificate=bounded,
        seconds=time.monotonic()-begin,public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        scope='Three exact majority identities on finite retained low coordinates, then fixed XOR partitions of equal top weights. Other representatives and radices are not excluded by a negative or timeout.')
    atomic_json(output,report);print(dict(mode=mode,tested=len(records),best=best['COPY_quality'] if best else None),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--mode',choices=('pair_two','pair_three','cubic_two'),required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=90)
    a=p.parse_args();run(a.mode,a.output,a.seconds)
