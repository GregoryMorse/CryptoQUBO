"""Publish the NEW coordinate retirement exposed by ANY coefficient polishing.

Retain the ten-variable Q2 alternative. Recover the already-known smaller
disjoint23 point for the variable-first API, rather than implying its larger
Q2 point is smallest. No legacy radix coefficients or recipe parents change.
"""
from pathlib import Path
import argparse
import copy
import json
import hashlib
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,shared_leaf_rank,verify_shared_leaf,
    inverse_leaf_fingerprint,metrics,quotient_candidate)
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.polish_small_shared_ternary import seed
from scripts.audit_partial_alias_candidate import audit
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def decoder_identity(leaf):
    aliases=leaf['decoder_source_aliases'];n=leaf['variables'];p=leaf['modulus']
    L,R=leaf['source_left_basis'],leaf['source_right_basis']
    if len(aliases)!=len(L)+len(R):raise ValueError('source decoder mapping width differs')
    for word in[0,*[1<<i for i in range(n)]]:
        old=[base+(0 if i is None else sign*(word>>i&1))for i,base,sign in aliases]
        if any(b not in(0,1)for b in old):raise ValueError('decoder alias is not Boolean')
        for side,weights,offset in zip(('left','right'),[L+[0]*len(R),[0]*len(L)+R],leaf['source_affine_offsets']):
            expected=(offset+sum(a*b for a,b in zip(weights,old)))%p
            actual=(leaf[side+'_offset']+sum(a*(word>>i&1)for i,a in enumerate(leaf[side+'_weights'])))%p
            if expected!=actual:raise ValueError('complete affine decoder identity failed')
    return dict(source_ports=len(aliases),identity_basis_points=n+1,source_energy_identity_NOT_claimed=True)


def run(snapshot,output):
    if output.exists():raise ValueError('fresh immutable retirement receipt required')
    before=SHARED_CATALOG.read_bytes();shared=json.loads(before);old={e['modulus']:e for e in shared['entries']}
    base=snapshot/'research_results/compact_campaign_20261001'
    campaign=json.loads((base/'round1423/campaign_summary.json').read_bytes())
    if campaign['status']!='complete' or any(j['returncode']for j in campaign['jobs']):
        raise ValueError('retirement campaign did not complete cleanly')
    source=base/'round1423/polish81_9.json';report=json.loads(source.read_bytes())
    local=seed('retired9')
    if inverse_leaf_fingerprint(local)!=inverse_leaf_fingerprint(report['source_record']):
        raise ValueError('replayed semantic alias differs from the actual server source')
    leaf=copy.deepcopy(report['best_certificate'])
    if leaf['variables']!=9 or leaf['auxiliary_bits'] or metrics(leaf)['maxQ']!=3:
        raise ValueError('reviewed nine-coordinate unit81 point missing')
    scalar,vector=independent_check(leaf);identity=decoder_identity(leaf)
    leaf.update(verification=vector,metrics=metrics(leaf),source_campaign=source.relative_to(ROOT).as_posix(),
        source_campaign_sha256=sha(source),source_polynomial_restriction_claimed=False,
        construction_type='ANY_polish_then_existential_literal_coordinate_retirement',
        global_minimality_proved=False,uniform_linear_recurrence_proved=False)
    # This is an API correction, not a new23 QUBO. The disjoint source is
    # already smaller than either capped alias point and must win by size.
    source23=load_modular_cache()[23,1,False]
    compatibility=quotient_candidate(23,source23);proof23=audit(compatibility,source23)
    compatibility.update(verification=verify_shared_leaf(compatibility),metrics=metrics(compatibility),
        published_disjoint_compatibility_source=True,
        source_quotient_reduction_claimed=compatibility['variables']<compatibility['source_variables'],
        recovered_known_legacy_case_NOT_new_discovery=True)
    changes=[]
    for candidate in(leaf,compatibility):
        p=candidate['modulus']
        if not shared_leaf_rank(candidate)<shared_leaf_rank(old[p]):raise ValueError('not a genuine variable-first improvement')
        changes.append(dict(modulus=p,old_rank=shared_leaf_rank(old[p]),new_rank=shared_leaf_rank(candidate)))
        shared['entries']=[candidate if e['modulus']==p else e for e in shared['entries']]
    protected=[DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt'),
        SHARED_MAXQ2_CATALOG,SHARED_MAXQ2_CATALOG.with_suffix('.txt'),
        SHARED_CATALOG.with_name('qubo_mod_n_eq_k_maxQ2.json'),
        SHARED_CATALOG.with_name('qubo_mod_n_eq_k_valuation_recipes.json')]
    protected_hashes={p.name:sha(p)for p in protected}
    backup=output.parent/'catalog_before_ANY_retirement';backup.mkdir(exist_ok=True,parents=True)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):
        target=backup/p.name
        if target.exists():raise ValueError('immutable backup exists')
        shutil.copy2(p,target)
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(
        construction='ANY_polish_then_literal_retirement',source=source.relative_to(ROOT).as_posix(),
        source_sha256=sha(source),changes=changes,cap2_alternatives_preserved=True))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if protected_hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected catalog changed')
    atomic_json(output,dict(status='nine_coordinate_unit81_published_with_ten_coordinate_Q2_retained',
        changes=changes,independent_scalar_81=scalar,independent_vector_81=vector,
        original_affine_decoder_identity=identity,source23_exact_replay=proof23,
        protected_catalog_hashes_unchanged=protected_hashes,
        shared_catalog_sha256=sha(SHARED_CATALOG),shared_Q2_sha256=sha(SHARED_MAXQ2_CATALOG),
        old_shared_catalog_sha256=hashlib.sha256(before).hexdigest(),
        uniform_linear_compiler_proved=False,global_minimality_proved=False))
    print('PUBLISHED',changes,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.snapshot.resolve(),a.output.resolve())
