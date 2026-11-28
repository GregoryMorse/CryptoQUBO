"""Test exact reuse of a paid downstream count as a same-cost parent output."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_conditioned_even_rewrite import Conditioned
from scripts.probe_parent_shape_substitutions import repair_labels
from scripts.probe_parent_signed_mutations import rebuild


def run(catalog,seed,output):
    if output.exists():raise ValueError('new downstream-promotion report required')
    g=Conditioned(catalog,seed);p=next(x for x in json.loads(catalog.read_bytes())['entries']
            if inverse_leaf_fingerprint(x)==g.seed['parent_fingerprint'])
    record=p['affine_port_lift'];spec=record['spec'];d=record['parent']['variables']
    functions=[*g.odd,*g.inc];used={i for f in functions for i in f.axes}
    affine=BinarySpan((g.full,*g.columns[:d]));supports=set(map(tuple,spec['cells']))
    slots=[(j,affine.reduce(g.columns[d+j])[0]) for j in range(len(spec['cells'])) if d+j not in used]
    count=Counter();attempts=[];gains=[]
    for a in functions:
        if max(a.axes)>=d or a.axes in supports:continue
        count['eligible_downstream_cells']+=1
        residue=affine.reduce(a.bits)[0]
        for j,v in slots:
            if v!=residue:continue
            count['matching_parent_parity_slots']+=1
            parent=repair_labels(p,spec,g.C,j,a.axes,a.mask,a.offset)
            if parent is None:continue
            entry=dict(new_parent_fingerprint=inverse_leaf_fingerprint(parent),axes=a.axes,slot=j)
            try:
                point=rebuild(parent,[b for b in functions if b!=a]);entry['point']=point
                gains.append((point['constructed_variable_count'],parent,point))
            except AssertionError as e:entry['failure']=str(e)
            attempts.append(entry)
    result=dict(status='finished',parent_modulus=g.M,parent_fingerprint=inverse_leaf_fingerprint(p),
        paid_states=len(functions),unused_parent_slots=len(slots),counts=dict(count),attempts=attempts,best=None)
    if gains:
        _,parent,best=min(gains,key=lambda q:q[0]);result.update(best=best,new_parent=parent)
    atomic_json(output,result);print('PAID-TO-PARENT',g.M,dict(count),None if not gains else result['best']['constructed_variable_count'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--seed',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.catalog,a.seed,a.output)
