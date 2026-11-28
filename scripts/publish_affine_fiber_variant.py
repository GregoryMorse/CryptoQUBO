"""Publish verified bounded-width affine-fiber improvements as cap variants."""

import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,compile_shared_inverse_leaf,
    inverse_leaf_fingerprint,metrics,shared_leaf_rank,
)
from scripts.compress_catalog_affine_ports import digest
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def publish(paths,out):
    stamp = digest(SHARED_CATALOG)
    db = json.loads(SHARED_CATALOG.read_bytes())
    cap2 = json.loads(SHARED_MAXQ2_CATALOG.read_bytes())
    protected = [SHARED_CATALOG.with_name(n) for n in (
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json',
        'qubo_mod_n_eq_k_maxQ2.txt','qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
    )]
    safe = {p.name:digest(p) for p in protected if p.exists()}
    defaults = {r['modulus']:inverse_leaf_fingerprint(r) for r in db['entries']}
    frontier = db.setdefault('coefficient_frontier_variants',[])
    active = [*db['entries'],*frontier,*cap2['entries']]
    seeds = {inverse_leaf_fingerprint(r) for r in active+db.get('adapter_frontier_variants',[])}
    checked = []
    selected = []
    for path in paths:
        data = json.loads(path.read_bytes())
        if data['source_shared_sha256']!=stamp:
            raise ValueError('candidate source revision no longer matches the live catalog')
        for row in data['records']:
            if row['status']!='verified' or not row.get('useful'):
                continue
            c = dict(row['candidate'])
            m,n = c['modulus'],c['variables']
            if (m not in (25,29,37) or c['target']!=1 or c['auxiliary_bits'] or n>12 or
                    row['parent_fingerprint'] not in seeds):
                raise ValueError('candidate falls outside the reviewed small affine-fiber family')
            scalar,vector = independent_check(c)  # n<=12 is enforced above
            c['verification'],c['metrics'] = vector,metrics(c)
            cap = c['metrics']['maxQ']
            if not 3<=cap<=64:
                raise ValueError('this publisher leaves strict maxQ2 profiles alone')
            candidates = [q for q in active if q['modulus']==m and metrics(q)['maxQ']<=cap]
            before = min(candidates,key=shared_leaf_rank,default=None)
            if before is not None and shared_leaf_rank(c)>=shared_leaf_rank(before):
                continue
            c.update(source_campaign=path.resolve().relative_to(ROOT).as_posix(),
                     source_campaign_sha256=digest(path),coefficient_frontier_variant=True,
                     selected_by_explicit_coefficient_cap_only=True,independent_scalar_audit=scalar)
            selected.append(c)
            active.append(c)
            checked.append(dict(modulus=m,cap=cap,previous=shared_leaf_rank(before) if before else None,
                                new=shared_leaf_rank(c),audit_rows=1<<n,unit_pairs=vector['unit_pairs'],
                                invalid_semantic_gap=vector['invalid_semantic_gap'],
                                fingerprint=inverse_leaf_fingerprint(c)))
    if not selected:
        raise ValueError('no independently verified improvement to publish')
    frontier.extend(selected)
    frontier.sort(key=lambda r:(r['modulus'],shared_leaf_rank(r)))
    summary = shared_summary(db)
    if digest(SHARED_CATALOG)!=stamp or any(digest(p)!=safe[p.name] for p in protected if p.name in safe):
        raise ValueError('catalog changed during the independent replay')
    atomic_json(SHARED_CATALOG,db)
    atomic_text(SHARED_CATALOG.with_suffix('.txt'),summary)
    for item in checked:
        m = item['modulus']
        if inverse_leaf_fingerprint(compile_shared_inverse_leaf(m,coefficient_cap=item['cap']))!=item['fingerprint']:
            raise AssertionError('published cap lookup did not select the new candidate')
        if inverse_leaf_fingerprint(compile_shared_inverse_leaf(m))!=defaults[m]:
            raise AssertionError('default selection should not change in a cap-only publication')
    if any(digest(p)!=safe[p.name] for p in protected if p.name in safe):
        raise AssertionError('protected catalog changed')
    atomic_json(out,dict(status='published_affine_fiber_coefficient_variants',before_sha256=stamp,
                         after_sha256=digest(SHARED_CATALOG),protected_sha256=safe,records=checked))
    print('PUBLISHED',checked,flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('receipts',type=Path,nargs='+')
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh immutable publication receipt required')
    publish(a.receipts,a.output)


if __name__=='__main__':
    main()
