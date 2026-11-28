"""Try packed root-literal transitions on the complete prime root chart."""

import argparse
from itertools import product
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import _parent_chart
from scripts.fit_projective_transition_cells import Cell, allowed_transitions
from scripts.polish_streaming_fixed_leaf import atomic_json


def survey(packed,old,seconds):
    p,d,words,*_=_parent_chart(old['parent_in'],None)
    if list(words)!=packed['root_words'] or packed['prime']!=p:
        raise ValueError('different prepared root chart')
    roots=tuple(w|(v<<d) for w,v in zip(words,old['feature'],strict=True))
    events=[]; seen=set(); cells={}; best=None
    deadline=time.monotonic()+seconds
    for i,proto in enumerate(packed['prototypes']):
        family=proto['ports'];s=len(family)
        if s not in cells:
            cells[s]=Cell(d+1,s,roots)
        cell=cells[s]
        for bits in product((0,1),repeat=s):
            if time.monotonic()>=deadline:
                return dict(status='bounded_unresolved',tests=events)
            ports=tuple(((b[0],1-b[1]),(a[0],1-a[1])) if k else (tuple(a),tuple(b))
                        for (a,b,_),k in zip(family,bits,strict=True))
            care=allowed_transitions(roots,ports)
            tag=tuple((w,*sorted(care[w])) for w in sorted(care))
            if tag in seen:
                continue
            seen.add(tag)
            f=cell.fit(care,seconds=2.5,integer=True,cap=48)
            events.append(dict(prototype=i,flips=bits,result={k:v for k,v in f.items() if not k.endswith('_proof')}))
            if f.get('integer_proof') or f.get('rational_proof'):
                best=dict(ports=ports,readouts=[v for _,_,v in family],fit=f,prototype=i)
                if f.get('integer_proof'):
                    return dict(status='candidate',candidate=best,tests=events)
    return dict(status='candidate' if best else 'no_fit_in_tested_layouts',candidate=best,tests=events)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('packed','prepared','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,91),default=45)
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    left,right=(json.loads(f.read_bytes())['records'][0] for f in (a.packed,a.prepared))
    r=survey(left,right,a.seconds);atomic_json(a.output,r)
    print(r['status'],len(r['tests']),flush=True)
