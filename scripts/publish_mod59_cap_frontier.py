"""Publish independently audited cut points of the mod-59 shared frontier."""

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.positive_radix_split_certificate import verify
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, inverse_leaf_fingerprint, metrics,
    shared_leaf_rank,verify_shared_leaf,
)
from scripts.compress_catalog_affine_ports import digest
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def chosen(points,cap):
    return min((e for e in points if metrics(e)['maxQ']<=cap),key=shared_leaf_rank,default=None)


def publish(paths,out):
    stamp = digest(SHARED_CATALOG)
    db = json.loads(SHARED_CATALOG.read_bytes())
    frontier = db['coefficient_frontier_variants']
    live = [e for e in (*db['entries'],*frontier) if e['modulus']==59]
    protected = {p:digest(p) for p in SHARED_CATALOG.parent.glob('qubo_mod_n_eq_k*') if p.is_file()
                 and p not in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'))}
    parents = {inverse_leaf_fingerprint(e) for e in live}
    proposals = {}
    for p in paths:
        data = json.loads(p.read_bytes())
        if data['source_shared_sha256']!=stamp or data['modulus']!=59:
            raise ValueError('wrong or stale source frontier')
        for rec in data.get('records',[data]):
            e = rec.get('candidate')
            if not e:
                continue
            peak = metrics(e)['maxQ']
            if (e['modulus']!=59 or e['target']!=1 or e['auxiliary_bits'] or
                    not 18<=e['variables']<=22 or not 3<=peak<=97 or data['parent_fingerprint'] not in parents):
                raise ValueError('bounded mod-59 cap variant required')
            proposals[inverse_leaf_fingerprint(e)] = (e,p)
    better = [r for r in proposals.values() if chosen(live,metrics(r[0])['maxQ']) is None or
              shared_leaf_rank(r[0])<shared_leaf_rank(chosen(live,metrics(r[0])['maxQ']))]
    all_points = [*live,*(e for e,_ in better)]
    added = []
    for e,p in better:
        cap = metrics(e)['maxQ']
        if inverse_leaf_fingerprint(chosen(all_points,cap))!=inverse_leaf_fingerprint(e):
            continue
        deadline = time.monotonic()+35
        proof = verify(e,deadline=deadline) if 'positive_radix_split' in e else verify_shared_leaf(e,deadline=deadline)
        oracle = GrayHalfCubeOracle(dict(e,width=e['variables']))
        bad,audit = oracle.scan(e['coefficients'],exact=True,deadline=deadline)
        if bad or audit['status']!='verified' or audit['all_zero_words']!=proof['all_zero_words'] or (
                audit['assignments']!=1<<e['variables'] or proof['unit_pairs']!=58):
            raise ValueError('independent mod-59 full-cube replay disagrees')
        e.update(verification=proof,independent_audit=audit,metrics=metrics(e),
                 source_campaign=p.resolve().relative_to(ROOT).as_posix(),source_campaign_sha256=digest(p),
                 coefficient_frontier_variant=True,selected_by_explicit_coefficient_cap_only=True,
                 coefficient_tradeoff_not_hardware_fit=True)
        old = chosen(live,cap)
        added.append(dict(coefficient_cap=cap,previous_rank=shared_leaf_rank(old) if old else None,
                          new_rank=shared_leaf_rank(e),audited_cube_rows=audit['assignments'],unit_pairs=58,
                          fingerprint=inverse_leaf_fingerprint(e)))
        frontier.append(e)
        print('AUDITED',cap,e['variables'],audit['assignments'],flush=True)
    if not added:
        raise ValueError('no verified frontier gain for this catalog revision')
    frontier.sort(key=lambda e:(e['modulus'],shared_leaf_rank(e)))
    txt = shared_summary(db)
    default = next(e for e in db['entries'] if e['modulus']==59)
    if digest(SHARED_CATALOG)!=stamp or any(digest(p)!=d for p,d in protected.items()):
        raise ValueError('catalog changed during replay')
    atomic_json(SHARED_CATALOG,db)
    atomic_text(SHARED_CATALOG.with_suffix('.txt'),txt)
    if inverse_leaf_fingerprint(compile_shared_inverse_leaf(59))!=inverse_leaf_fingerprint(default):
        raise AssertionError('uncapped default was changed')
    for r in added:
        loaded=compile_shared_inverse_leaf(59,coefficient_cap=r['coefficient_cap'])
        if inverse_leaf_fingerprint(loaded)!=r['fingerprint']:
            raise AssertionError('capped API did not pick the audited variant')
    if any(digest(p)!=d for p,d in protected.items()):
        raise AssertionError('protected catalog changed')
    atomic_json(out,dict(status='published_mod59_coefficient_frontier',before_sha256=stamp,
                         after_sha256=digest(SHARED_CATALOG),unchanged={p.name:d for p,d in protected.items()},
                         entries=added))
    print('PUBLISHED',added,flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('receipts',type=Path,nargs='+')
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh publication receipt required')
    publish(a.receipts,a.output)


if __name__=='__main__':
    main()
