"""Bounded gauge/split portfolio between the live mod-59 cap points."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.positive_radix_split import overflow_covers
from compiler.positive_radix_split_certificate import verify
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.compress_catalog_affine_ports import digest
from scripts.probe_positive_radix_split import scan
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(caps, parent_width=18, parent_cap=98, extra=4):
    stamp = digest(SHARED_CATALOG)
    db = json.loads(SHARED_CATALOG.read_bytes())
    pool = [e for g in ('entries','coefficient_frontier_variants') for e in db[g] if e['modulus']==59]
    parent = next(e for e in pool if e['variables']==parent_width and metrics(e)['maxQ']==parent_cap)
    p = {k:parent[k] for k in ('modulus','target','variables','auxiliary_bits','coefficients',
                              'left_offset','right_offset','left_weights','right_weights')}
    fingerprint = inverse_leaf_fingerprint(p)
    _,_,pair = _zero_auxiliary_terms(p['coefficients'],parent_width)
    ranks = []
    for cap in caps:
        count = sum(abs(q)>cap for q in pair.values())
        cover = list(overflow_covers([0]*parent_width,pair,cap,8))
        need = min(map(len,cover),default=None)
        stats,leaf = scan(parent,cap,extra,'parallel')
        record = dict(cap=cap,over_cap_edges=count,minimum_split_endpoint_cover=need,scan=stats,candidate=None)
        if leaf is not None:
            leaf['positive_radix_split'] = dict(parent=p,parent_fingerprint=fingerprint,
                complement_word=leaf['selected_complement_gauge_word'],
                axes=[s['axis'] for s in leaf['positive_radix_split_stages']])
            leaf['verification'] = verify(leaf)
            peak = leaf['metrics']['maxQ']
            ref = min((e for e in pool if metrics(e)['maxQ']<=peak),key=shared_leaf_rank,default=None)
            record.update(candidate=leaf,useful=ref is None or shared_leaf_rank(leaf)<shared_leaf_rank(ref),
                          rank=shared_leaf_rank(leaf),reference=shared_leaf_rank(ref) if ref else None)
        print('SPLIT',cap,need,record.get('rank'),record.get('useful'),flush=True)
        ranks.append(record)
    if digest(SHARED_CATALOG)!=stamp:
        raise ValueError('source catalog changed during the split fit')
    return dict(source_shared_sha256=stamp,parent_fingerprint=fingerprint,modulus=59,records=ranks,
                parent_width=parent_width,parent_cap=parent_cap,extra=extra,
                scope='Minimum heavy-edge cover concerns this fixed polynomial under all gauges. The constructive scan tests the original gauge, all zero-word gauges and their one-flip neighbors, with a bounded two-view split.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--caps',type=int,nargs='+',default=(64,72,80,88,96))
    p.add_argument('--parent-width',type=int,choices=range(15,20),default=18)
    p.add_argument('--parent-cap',type=int,choices=range(32,150),default=98)
    p.add_argument('--extra',type=int,choices=range(1,7),default=4)
    a = p.parse_args()
    if a.output.exists() or len(a.caps)>8 or not all(20<=q<a.parent_cap for q in a.caps):
        p.error('fresh receipt and bounded intermediate cap menu required')
    atomic_json(a.output,run(a.caps, a.parent_width, a.parent_cap, a.extra))


if __name__=='__main__':
    main()
