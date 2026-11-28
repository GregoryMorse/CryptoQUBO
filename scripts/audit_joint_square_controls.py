"""Independent direct-integer audit of the one-shot model's control outputs."""
from pathlib import Path
from itertools import combinations
import argparse
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify_positive(record):
    p=record['modulus'];L=record['left_basis'];R=record['right_basis'];nx=len(L);n=nx+len(R)
    a=record.get('left_offset',0);b=record.get('right_offset',0);q=record['coefficients']
    if len(q)!=n*(n+1)//2+1 or any(type(v)is not int for v in q):raise ValueError('integer flat coefficients required')
    seen=set();zeros=0;minimum=None;minimum_invalid=None
    pairs=list(combinations(range(n),2))
    for word in range(1<<n):
        bits=[word>>i&1 for i in range(n)]
        x=(a+sum(w*bits[i]for i,w in enumerate(L)))%p
        y=(b+sum(w*bits[nx+i]for i,w in enumerate(R)))%p
        valid=x*x%p==y
        energy=q[-1]+sum(q[i]*bits[i]for i in range(n))+sum(c*bits[i]*bits[j]for(i,j),c in zip(pairs,q[n:-1]))
        if energy<int(not valid):raise ValueError('negative energy or invalid zero in control')
        minimum=energy if minimum is None else min(minimum,energy)
        if not valid:minimum_invalid=energy if minimum_invalid is None else min(minimum_invalid,energy)
        if not energy:seen.add(x);zeros+=1
    if seen!=set(range(p)):raise ValueError('control loses arithmetic input coverage')
    return dict(modulus=p,variables=n,all_words_checked=1<<n,zero_words=zeros,
                covered_inputs=len(seen),minimum_energy=minimum,minimum_invalid_energy=minimum_invalid,
                maxQ=max(map(abs,q)),verified=True)


def run(source,output):
    raw=source.read_bytes();d=json.loads(raw)
    records=[verify_positive(r)for r in d['records']]
    if'unseeded'in d:records.append(verify_positive(d['unseeded']))
    negative=d['Hall_negative'];p=negative['modulus'];L=negative['left_basis'];R=negative['right_basis']
    if p!=7 or negative['solver_status']!=3:raise ValueError('unexpected negative control')
    left=[sum(w*(z>>i&1)for i,w in enumerate(L))%p for z in range(1<<len(L))]
    right=[sum(w*(z>>i&1)for i,w in enumerate(R))%p for z in range(1<<len(R))]
    neighbors=set();classes=[]
    for square in(1,2,4):
        if right.count(square)!=1:raise ValueError('negative control output is not uniquely represented')
        roots=[x for x in range(1,p)if x*x%p==square]
        pairs={(a&b,a^b)for a,x in enumerate(left)for b,y in enumerate(left)if x==roots[0]and y==roots[1]}
        neighbors.update(pairs);classes.append(square)
    if len(neighbors)>=len(classes):raise ValueError('negative control lacks Hall obstruction')
    report=dict(status='joint_square_controls_independently_integer_checked',source_sha256=hashlib.sha256(raw).hexdigest(),
                positive_records=records,negative=dict(modulus=7,square_classes=classes,
                complete_neighbor_signatures=[list(v)for v in sorted(neighbors)],Hall_left=len(classes),Hall_neighbors=len(neighbors)),
                no_search_producer_module_imported=True)
    atomic_json(output,report);print(report['status'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    a=parser.parse_args();run(a.source,a.output)
