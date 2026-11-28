"""Replay a signed-section receipt, price zero gauges, and audit any gains."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.prime_square_parent_lift import PARENT_FIELDS
from compiler.signed_projective_square import _gauge, _half_chart, _program
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, compile_shared_inverse_variant,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.admit_anchored_prime_squares import component_cube_audit
from scripts.compile_ternary_joint_window import ZeroGaugeSearch
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def price(parent, records):
    parent = {k:parent[k] for k in PARENT_FIELDS}
    halves,best = {},None
    for spec in records:
        sign = spec['sign']
        if sign not in halves:
            halves[sign] = _half_chart(parent,sign)
        raw,words = _program(parent,halves[sign],sign,spec['active_columns'],
                             spec['anchor'],spec['projective_row'])
        n = raw['variables']
        bits = (np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1 if n<63 else np.array(
            [[w>>j&1 for j in range(n)] for w in words],dtype=np.int8)
        optimizer = ZeroGaugeSearch(raw)
        optimizer.observe(bits)
        leaf,_ = _gauge(raw,words,optimizer.word)
        if best is None or shared_leaf_rank(leaf)<shared_leaf_rank(best):
            best = leaf
    return best


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--commit',action='store_true')
    args = cli.parse_args()
    staged_path = args.output.with_name(args.output.stem+'_verified_leaves.json')
    if args.output.exists() or staged_path.exists():
        cli.error('fresh result files required')
    raw = SHARED_CATALOG.read_bytes()
    summary_path = SHARED_CATALOG.with_suffix('.txt')
    before_txt = summary_path.read_bytes()
    bank = json.loads(raw)
    catalog = {e['modulus']:e for e in bank['entries']}
    alternatives = bank.setdefault('adapter_frontier_variants',[])
    coeff = bank.setdefault('coefficient_frontier_variants',[])
    old_ids = {inverse_leaf_fingerprint(v) for v in (*alternatives,*coeff)}
    found,rows = [],[]
    source = args.source.read_bytes()
    for record in json.loads(source)['records']:
        if not record.get('records'):
            rows.append(dict(prime=record['prime'],status='no_candidate_in_screen'))
            continue
        parent = compile_shared_inverse_leaf(record['prime'])
        parent_id = inverse_leaf_fingerprint(parent)
        if parent_id!=record['parent']:
            raise ValueError('signed section source no longer matches its parent fingerprint')
        best = price(parent,record['records'])
        m,n = best['modulus'],best['variables']
        if n!=record['candidate_width']:
            raise ValueError('replayed width differs from arithmetic screen')
        proof = verify_shared_leaf_certificate(best,deadline=time.monotonic()+45)
        audit = component_cube_audit(best['coefficients'],n,parent['variables'],
                                     deadline=time.monotonic()+45)
        if (proof['all_zero_words']!=audit['all_zero_words'] or audit['assignments']!=1<<n
                or audit['minimum_invalid_energy']<1 or metrics(best)['maxh']!=0):
            raise ValueError('independent signed square audit disagreed')
        best.update(verification=proof,independent_component_cube_audit=audit,metrics=metrics(best),
                    construction_parent_fingerprint=parent_id,source='compiler/signed_projective_square.py')
        found.append(best)
        old = catalog.get(m)
        width_ok = n<=4*(m-1).bit_length()
        cap_ok = metrics(best)['maxQ']<=16
        improves = old is None or shared_leaf_rank(best)<shared_leaf_rank(old)
        eligible = width_ok and cap_ok and improves
        if eligible:
            compile_shared_inverse_variant(best)
            catalog[m] = best
            if old is not None:
                compile_shared_inverse_variant(old)
                f = inverse_leaf_fingerprint(old)
                if f not in old_ids:
                    old_ids.add(f)
                    bucket = coeff if metrics(old)['maxQ']<metrics(best)['maxQ'] else alternatives
                    bucket.append(dict(old,adapter_frontier_note='prior exact square decoder'))
        row = dict(modulus=m,eligible=eligible,width_ok=width_ok,cap_ok=cap_ok,improves=improves,
                   old_rank=shared_leaf_rank(old) if old else None,
                   new_rank=shared_leaf_rank(best),new_metrics=metrics(best),unit_pairs=proof['unit_pairs'],
                   cube_assignments=audit['assignments'],gap=audit['minimum_invalid_energy'],
                   parent=parent_id,fingerprint=inverse_leaf_fingerprint(best),proposals=len(record['records']))
        rows.append(row)
        print(m,row['old_rank'],row['new_rank'],eligible,flush=True)

    receipt = dict(published=False,before_sha256=sha256(raw).hexdigest(),
                   source_sha256=sha256(source).hexdigest(),records=rows)
    atomic_json(staged_path,found)
    if args.commit and any(r.get('eligible') for r in rows):
        backup = args.output.with_name(args.output.stem+'_before_catalog.json')
        backup_txt = backup.with_suffix('.txt')
        if backup.exists() or backup_txt.exists():
            raise ValueError('backup paths must be fresh')
        if SHARED_CATALOG.read_bytes()!=raw or summary_path.read_bytes()!=before_txt:
            raise ValueError('live catalog changed during exact audit')
        bank['entries'] = [catalog[m] for m in sorted(catalog)]
        rendered = shared_summary(bank)
        atomic_text(backup,raw.decode('utf-8'))
        atomic_text(backup_txt,before_txt.decode('utf-8'))
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(summary_path,rendered)
        receipt.update(published=True,after_sha256=sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(args.output,receipt)


if __name__=='__main__':
    main()
