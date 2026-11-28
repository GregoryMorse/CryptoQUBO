"""Audit and optionally admit a fitted projective transition square."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.projective_transition_square import program, _literal_affine
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def build(record):
    parent=record['parent_in'];p=parent['modulus'];f=parent['variables']+1
    g=record['gate']['integer_proof'];b=record['candidate'];q=b['bank']['integer_proof']
    cols=record['cols'];k=len(cols)+1
    # Half-anchor or Boolean-anchor template: each output switches either
    # between a constant and one literal, or between two opposite literals.
    ports=tuple(tuple((cols[i],c) if i>=0 else (i,c) for i,c in row) for row in b['ports'])
    readouts=[]
    for j,(u,v) in enumerate(ports):
        diff=_literal_affine(v,f)-_literal_affine(u,f)
        inv=pow(int(diff[1+cols[j]])%p,-1,p)
        readouts.append(tuple(int(inv*b['direction'][i])%p for i in (j+1,k+j+1)))
    if b.get('all_root_inputs'):
        raise ValueError('a care-only bank requires separately priced guard weights')
    return program(parent,record['feature'],g,cols,ports,readouts,q,deadline=time.monotonic()+45)[0]


def main(a):
    source=json.loads(a.source.read_bytes())
    row,=(x for x in source['records'] if x['prime']==a.prime)
    leaf=build(row);m=leaf['modulus'];proof=verify_shared_leaf_certificate(leaf,deadline=time.monotonic()+45)
    independent=component_cube_audit(leaf['coefficients'],leaf['variables'],row['parent_in']['variables']+1,
                                    deadline=time.monotonic()+45)
    if independent['all_zero_words']!=proof['all_zero_words']:
        raise ValueError('independent full-cube proof disagreed about zero states')
    stats=metrics(leaf)
    leaf.update(verification=proof,metrics=stats,source='compiler/projective_transition_square.py')
    raw=SHARED_CATALOG.read_bytes(); data=json.loads(raw)
    old=next((r for r in data['entries'] if r['modulus']==m),None)
    eligible=(leaf['variables']<=4*(m-1).bit_length() and stats['maxQ']<=16
              and (old is None or shared_leaf_rank(leaf)<shared_leaf_rank(old)))
    receipt=dict(published=False,eligible=eligible,prior=metrics(old) if old else None,leaf=leaf,
                 before_sha256=sha256(raw).hexdigest(),fingerprint=inverse_leaf_fingerprint(leaf),
                 independent={k:v for k,v in independent.items() if k!='all_zero_words'})
    if a.commit:
        if not eligible or SHARED_CATALOG.read_bytes()!=raw:
            raise ValueError('no eligible improvement or concurrent catalog change')
        if old:
            data['entries'].remove(old)
            archive=data.setdefault('adapter_frontier_variants',[])
            if inverse_leaf_fingerprint(old) not in {inverse_leaf_fingerprint(u) for u in archive}:
                archive.append(old)
        data['entries'].append(leaf);data['entries'].sort(key=lambda e:e['modulus'])
        output=shared_summary(data)
        atomic_text(a.output.parent/'before_transition_catalog.json',raw.decode('utf-8'))
        atomic_json(SHARED_CATALOG,data);atomic_text(SHARED_CATALOG.with_suffix('.txt'),output)
        receipt.update(published=True,after_sha256=sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(a.output,receipt)
    print(m,leaf['variables'],stats,proof['unit_pairs'],eligible,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--prime',type=int,default=23);p.add_argument('--commit',action='store_true')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    main(a)
