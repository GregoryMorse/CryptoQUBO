"""Bounded exact one- or two-cell screen for the next dyadic modulus.

The bank contains every AND / majority and all tested centered four-/five-
literal counts using one nominated hub. Timed-out support enumeration is
explicitly scoped to what was actually tested.
"""
import argparse
from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.bounded_next_carry_profile import certified_chart
from compiler.dyadic_tangent_lift import attach,cell_column,combine,construct,recover,stage,verify
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics
from scripts.polish_streaming_fixed_leaf import atomic_json


def ranges(columns,hub,seconds):
    full,*B=columns; n=len(B); stop=time.monotonic()+seconds
    if not 4<=n<=48 or not 0<=hub<n or not 1<=seconds<=60:
        raise ValueError('bounded hub range input required')
    both=[(x,full^x) for x in B]
    intersections={(i,j):tuple(both[i][p&1]&both[j][p>>1]
                                  for p in range(4)) for i,j in combinations(range(n),2)}
    root=(B[hub],full^B[hub]); leaves=[i for i in range(n) if i!=hub]
    count=Counter(); certified={}; completed=True
    for length in (3,4):
        for I in combinations(leaves,length):
            count[length+1]+=1
            if count[length+1]&1023==0 and time.monotonic()>=stop:
                completed=False;break
            left=intersections[I[:2]]
            right=both[I[-1]] if length==3 else intersections[I[2:]]
            flipmask=(1<<length)-1
            for p in range(1<<length): # hub polarity fixed without loss (both holes)
                q=p^flipmask
                if not(root[0]&left[p&3]&right[p>>2]) and not(root[1]&left[q&3]&right[q>>2]):
                    ids=tuple(sorted((hub,*I)))
                    bits={k:(p>>j)&1 for j,k in enumerate(I)}
                    certified[ids]=(sum(bits.get(k,0)<<j for j,k in enumerate(ids)),1)
                    break
        if not completed:break
    return certified,dict(tested_supports=dict(count),complete_centered_hub_range_census=completed,
        nominal_support_count={4:math.comb(n-1,3),5:math.comb(n-1,4)},
        certified_supports=dict(Counter(map(len,certified))))


def run(source,output,hub,seconds):
    raw=json.loads(source.read_bytes()); parent=raw['best']['certificate']; n=parent['modulus']
    if output.exists() or n!=65536:raise ValueError('expected a new bounded 131072 frontier report')
    C=dict(certified_chart(parent),modulus=n); r=n.bit_length()-1
    graphs=[stage(C,1<<i) for i in range((r+1)//2,r)]
    g=combine(graphs); Z=g['span']; columns=g['ordinary']; count=g['residue']; d=parent['variables']
    report=dict(status='running',modulus=n,next_modulus=2*n,hub=hub,parent_variables=d,
                parent_fingerprint=inverse_leaf_fingerprint(parent),attempts=[],best=None,
                complete_parent_rows=len(C['B']))
    atomic_json(output,report)
    extra,info=ranges(columns,hub,seconds);g['range_cells']=extra
    P={v:Z.reduce(cell_column(v,columns))[0] for v in combinations(range(d),2)}
    bank={}
    for cell in (*P,*combinations(range(d),3),*extra):
        value=0
        for ij in combinations(cell,2):value^=P[ij]
        if value:bank.setdefault(value,cell)
    chosen=() if not count else ((bank[count],) if count in bank else None)
    if chosen is None:
        for x,c in bank.items():
            if count^x in bank:
                chosen=(c,bank[count^x]);break
    row=dict(g['report'],**info,bank_size=len(bank),bank_by_arity=dict(Counter(map(len,bank.values()))),
             exact_one_and_two_cell_scope_complete=True,match=chosen)
    report['attempts'].append(row)
    if chosen is not None:
        spec=recover(g,chosen)
        leaf=attach(parent,construct(parent,spec),spec); proof=verify(leaf);leaf['metrics']=m=metrics(leaf)
        leaf['verification']={k:v for k,v in proof.items() if k!='all_zero_words'}
        report['best']=dict(rank=(leaf['variables'],m['maxQ'],m['nnz'],m['L1']),certificate=leaf)
    report['status']='bounded_tangent_probe_complete';atomic_json(output,report)
    print('WIDER HUB',row,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--hub',type=int,default=0)
    p.add_argument('--seconds',type=int,default=52)
    a=p.parse_args();run(a.source,a.output,a.hub,a.seconds)
