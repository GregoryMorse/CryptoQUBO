"""Retain the capped frontier and recover omitted small known strict-Q2 cases.

This repairs API coverage, not a claim of five newly discovered QUBOs. Source
polynomials were already in the disjoint catalog. New cores receive both
independent scalar and sparse-vector complete-cube audits.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import (SHARED_MAXQ2_CATALOG, quotient_candidate,
    metrics, verify_shared_leaf, shared_coefficient_profile_summary)
from compiler.partial_alias_gauges import best_capped_gauge
from scripts.audit_partial_alias_candidate import audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    if output.exists():
        raise ValueError('fresh capped-profile completion report required')
    source=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    cache=load_modular_cache(source); before=SHARED_MAXQ2_CATALOG.read_bytes()
    payload=json.loads(before); entries={e['modulus']:e for e in payload['entries']}; changes=[]
    for (p,k,square),entry in sorted(cache.items()):
        if k!=1 or square or p in entries:
            continue
        leaf=quotient_candidate(p,entry)
        if leaf['auxiliary_bits']or leaf['variables']>13:
            raise ValueError('missing profile case exceeds reviewed cheap recovery guard')
        if leaf['variables']:
            result=best_capped_gauge(leaf)
            if result['candidate']is None:
                raise ValueError('missing case needs a nontrivial refinement;do not claim complete coverage')
            leaf=result['candidate']
        if metrics(leaf)['maxQ']>2:
            raise ValueError('recovered case lost its strict cap')
        proof=audit(leaf,entry)
        leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
        entries[p]=leaf;changes.append(dict(modulus=p,variables=leaf['variables'],metrics=metrics(leaf),independent_audit=proof))
    if not changes:
        raise ValueError('no omitted known cases to recover')
    backup=output.parent/'shared_maxQ2_before_coverage_completion.json'
    if backup.exists():
        raise ValueError('immutable coverage backup already exists')
    atomic_json(backup,json.loads(before))
    payload['entries']=[entries[p]for p in sorted(entries)]
    payload['all_existing_strict_disjoint_moduli_have_a_shared_profile']=True
    payload['known_case_recovery_is_NOT_new_modulus_discovery']=True
    atomic_json(SHARED_MAXQ2_CATALOG,payload)
    SHARED_MAXQ2_CATALOG.with_suffix('.txt').write_text(shared_coefficient_profile_summary(payload),encoding='utf-8')
    atomic_json(output,dict(status='known_strict_Q2_API_coverage_completed',changes=changes,
        old_profile_sha256=hashlib.sha256(before).hexdigest(),
        new_profile_sha256=hashlib.sha256(SHARED_MAXQ2_CATALOG.read_bytes()).hexdigest(),
        source_disjoint_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        profile_moduli=sorted(entries),new_modulus_discovery_claimed=False))
    print('RECOVERED_KNOWN',[(r['modulus'],r['variables'])for r in changes],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
