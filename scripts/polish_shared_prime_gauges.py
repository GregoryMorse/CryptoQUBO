"""Exact coordinate-gauge census and independent replay for small shared primes."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, complement_shared_leaf, inverse_leaf_fingerprint,
    metrics, scaled_target, shared_leaf_rank, verify_shared_leaf,
)
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def best_gauge(point, *, chunk=8192):
    """Enumerate every gauge, including the changed constant and radix tie."""
    n,m = point['variables'],point['modulus']
    if not 1<=n<=18 or not 1<=chunk<=16384 or sum(map(abs,point['coefficients']))>=2**27:
        raise ValueError('bounded exact gauge census required')
    const,linear,edges = _zero_auxiliary_terms(point['coefficients'],n)
    j = np.zeros((n,n),dtype=np.int64)
    for (a,b),v in edges.items():
        j[a,b] = j[b,a] = v
    fixed = max(map(abs,edges.values()),default=0)
    q_nnz = sum(bool(v) for v in edges.values())
    q_l1 = sum(map(abs,edges.values()))
    l,r = (np.asarray(point[side+'_weights'],dtype=np.int64) for side in ('left','right'))
    bias = point['left_offset']-point['right_offset']
    axis = np.arange(n,dtype=np.int64)
    incumbent = (*shared_leaf_rank(point)[2:],0)
    for start in range(0,1<<n,chunk):
        words = np.arange(start,min(start+chunk,1<<n),dtype=np.int64)
        bits = words[:,None]>>axis&1
        # BH is twice the contribution of a sparse off-diagonal term when
        # summed against B; a gauge's new constant is its original energy.
        bh = bits@j
        value = const+bits@linear+np.sum(bh*bits,axis=1)//2
        if np.any(value<0):
            raise ValueError('gauge census encountered a negative source energy')
        h = np.abs(bh+linear)
        peak = np.maximum.reduce((np.full(len(bits),fixed),h.max(axis=1),value))
        mask = peak<=incumbent[0]
        if not np.any(mask):
            continue
        same = np.zeros(len(bits),dtype=bool)
        possible = np.flatnonzero(mask & ((bias+bits@(l-r))%m==0))
        if len(possible):
            signs = 1-2*bits[possible]
            same[possible] = np.all(np.sort(signs*l%m,axis=1)==np.sort(signs*r%m,axis=1),axis=1)
        nnz = q_nnz+np.count_nonzero(h,axis=1)+(value!=0)
        l1 = q_l1+h.sum(axis=1)+value
        i = np.lexsort((words,l1,nnz,~same,peak))[0]
        incumbent = min(incumbent,(int(peak[i]),int(not same[i]),int(nnz[i]),int(l1[i]),int(words[i])))
    gauge = incumbent[-1]
    point_out = complement_shared_leaf(point,gauge)
    if shared_leaf_rank(point_out)[2:]!=incumbent[:-1]:
        raise AssertionError('exact gauge ordering did not replay')
    return point_out,dict(gauge=gauge,examined=1<<n,invariant_pair_floor=fixed,
                          old_rank=shared_leaf_rank(point),new_rank=shared_leaf_rank(point_out))


def same_cube_and_scaling(old,new,gauge):
    """The new chart needs its own complete vector and scalar certificates."""
    prior = verify_shared_leaf(old)
    target = verify_shared_leaf(new)
    scalar = gray_audit(new)
    if (target['all_zero_words']!=scalar['all_zero_words'] or
            target['all_zero_words']!=sorted(w^gauge for w in prior['all_zero_words']) or
            scalar['minimum_invalid_energy']!=target['invalid_semantic_gap'] or
            target['unit_pairs']!=scalar['unit_pairs']):
        raise ValueError('gauge transport, scalar cube audit and vector cube audit disagree')
    scaled = scaled_target(new,2)
    m,n = new['modulus'],new['variables']
    for w in target['all_zero_words']:
        x,y = ((scaled[s+'_offset']+sum(a*(w>>i&1) for i,a in enumerate(scaled[s+'_weights'])))%m
               for s in ('left','right'))
        if x*y%m!=2 or w>=1<<n:
            raise ValueError('shifted affine offsets do not preserve unit target scaling')
    return target,scalar


def run(output,moduli,commit):
    if output.exists() or not moduli <= {11,13,17,19,23,29,31,37,41,43,47,53,59,61,67}:
        raise ValueError('fresh output and reviewed native shared primes required')
    summary = SHARED_CATALOG.with_suffix('.txt')
    before = {p:p.read_bytes() for p in (SHARED_CATALOG,summary,SHARED_MAXQ2_CATALOG)}
    catalog = json.loads(before[SHARED_CATALOG])
    records = []
    variants = catalog.setdefault('adapter_frontier_variants',[])
    fingerprints = {inverse_leaf_fingerprint(p) for p in variants}
    for i,old in enumerate(catalog['entries']):
        if old['modulus'] not in moduli:
            continue
        point,report = best_gauge(old)
        changed = report['new_rank']<report['old_rank']
        rec = dict(modulus=point['modulus'],changed=changed,**report)
        if changed:
            proof,scalar = same_cube_and_scaling(old,point,report['gauge'])
            fingerprint = inverse_leaf_fingerprint(old)
            if fingerprint not in fingerprints:
                variants.append(old)
                fingerprints.add(fingerprint)
            point.update(metrics=metrics(point),verification=proof,
                         gauge_census_parent_fingerprint=fingerprint)
            catalog['entries'][i] = point
            rec.update(previous_fingerprint=fingerprint,new_fingerprint=inverse_leaf_fingerprint(point),
                       scalar=scalar,complete_gauge_census=True)
        records.append(rec)
        print(point['modulus'],report,flush=True)
    if {r['modulus'] for r in records}!=moduli:
        raise ValueError('requested prime is missing from the shared catalog')
    sha = lambda b: hashlib.sha256(b).hexdigest()
    report = dict(published=False,records=records,before_sha256=sha(before[SHARED_CATALOG]),
                  maxq2_sha256=sha(before[SHARED_MAXQ2_CATALOG]))
    if commit and any(r['changed'] for r in records):
        if any(p.read_bytes()!=raw for p,raw in before.items()):
            raise ValueError('catalog changed during complete cube replay')
        for p in (SHARED_CATALOG,summary):
            backup = output.parent/('before_prime_gauge'+p.suffix)
            if backup.exists():
                raise ValueError('fresh pre-publication backup required')
            atomic_text(backup,before[p].decode('utf-8'))
        variants.sort(key=lambda p:(p['modulus'],shared_leaf_rank(p)))
        atomic_json(SHARED_CATALOG,catalog)
        atomic_text(summary,shared_summary(catalog))
        report.update(published=True,after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(output,report)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--moduli',type=int,nargs='+',default=[41,43,59,61])
    p.add_argument('--commit',action='store_true')
    a = p.parse_args()
    run(a.output,set(a.moduli),a.commit)


if __name__ == '__main__':
    main()
