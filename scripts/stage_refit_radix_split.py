"""Route a verified native refit below a tighter cap without another MILP."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.positive_radix_split import overflow_covers, parallel_split
from compiler.positive_radix_split_certificate import verify as verify_split
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, complement_shared_leaf, inverse_leaf_fingerprint,
    shared_leaf_rank, verify_shared_leaf)
from scripts.compress_catalog_affine_ports import digest
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_routed_leaf_separator import FIELDS
from scripts.publish_routed_leaf_frontier import eligible
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def stage(paths, cap, copies):
    stamp = digest(SHARED_CATALOG)
    best = None
    for path in paths:
        rec = json.loads(path.read_bytes())
        source = compile_shared_inverse_leaf(rec['modulus'])
        native = eligible(rec,source,stamp)
        if rec['copies']:
            raise ValueError('verified native refit required before splitting')
        cert = verify_shared_leaf(native)
        for gauge in cert['all_zero_words']:
            g = complement_shared_leaf(native,gauge)
            _, h, pairs = _zero_auxiliary_terms(g['coefficients'],g['variables'])
            for axes in overflow_covers(h,pairs,cap,copies):
                axes = tuple(sorted(axes))
                if not axes or (best and g['variables']+len(axes)>best[0][0]):
                    continue
                for sign in (-1,1):
                    child, stages = parallel_split(g,axes,rounding_sign=sign)
                    rank = shared_leaf_rank(child)
                    if rank[2]>cap or (best and rank>=best[0]):
                        continue
                    parent = {k:g[k] for k in FIELDS}
                    child.update(construction_type='solver_free_split_of_refitted_leaf',source_variables=g['variables'],
                                 forced_coordinate_copies=len(axes),positive_radix_split_stages=stages,
                                 positive_radix_split=dict(parent=parent,parent_fingerprint=inverse_leaf_fingerprint(parent),
                                                           axes=axes,complement_word=0))
                    best = rank,child,rec,gauge,path
    if best is None:
        return None
    rank,child,rec,gauge,path = best
    child['verification'] = verify_split(child)
    axes = child['positive_radix_split']['axes']
    assert digest(SHARED_CATALOG)==stamp
    return dict(status='verified',modulus=rec['modulus'],copies=len(axes),source_shared_sha256=stamp,
                parent_fingerprint=rec['parent_fingerprint'],cap=rank[2],
                profiles=[dict(axes=axes,gauge=gauge^rec['profiles'][0]['gauge'])],
                split_of_receipt=path.as_posix(),candidate=child)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('refits',type=Path,nargs='+')
    p.add_argument('--cap',type=int,default=64)
    p.add_argument('--copies',type=int,choices=range(1,7),default=5)
    a = p.parse_args()
    if a.output.exists() or not 1<=len(a.refits)<=6 or not 2<=a.cap<=128:
        p.error('fresh bounded receipt required')
    out = stage(a.refits,a.cap,a.copies)
    if out:
        print('COMPOSITIONALLY VERIFIED',out['modulus'],out['candidate']['variables'],out['cap'],flush=True)
    atomic_json(a.output,out if out else dict(status='no_covered_split_found'))


if __name__=='__main__':
    main()
