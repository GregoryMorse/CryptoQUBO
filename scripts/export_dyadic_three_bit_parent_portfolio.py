"""Fingerprint a bounded catalog portfolio, including typed proof ancestors."""

import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def collect(catalog,moduli):
    entries={};provenance={}
    def walk(c,route,depth):
        if not isinstance(c,dict) or 'left_weights' not in c or depth>6:return
        if c['modulus'] in moduli and c['target']==1:
            fp=inverse_leaf_fingerprint(c)
            entries.setdefault(fp,c);provenance.setdefault(fp,[]).append(route)
        for key in ('affine_port_lift','free_high_orbit','affine_count_dag'):
            for n in ('parent','source','core'):
                link=c.get(key,{})
                if isinstance(link,dict):walk(link.get(n),f'{route}/{key}/{n}',depth+1)
    for k in ('entries','coefficient_frontier_variants','binary_controller_variants'):
        for i,p in enumerate(catalog.get(k,[])):walk(p,f'{k}[{i}]',0)
    return entries,provenance


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();d=json.loads(a.catalog.read_bytes())
    if a.output.exists():raise ValueError('a new immutable parent portfolio is required')
    e,pr=collect(d,(8192,16384))
    atomic_json(a.output,dict(entries=list(e.values()),coefficient_frontier_variants=[],provenance=pr))
    for fp,p in e.items():print(p['modulus'],p['variables'],fp,pr[fp][0])
