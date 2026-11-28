"""Publish independently replayed small-chart gains and their cap frontier.

The variable-first entries and explicit-cap variants are selected together.
The existing maxQ2 profile is read-only in this transaction; a new Q2 point
requires an explicit profile-aware publication rather than silently drifting.
"""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,metrics,shared_leaf_rank,
    inverse_leaf_fingerprint,compile_shared_inverse_leaf)
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,proposals,output,reviewed_defaults=None):
    if output.exists():raise ValueError('fresh immutable small-chart publication receipt required')
    result=json.loads(source.read_bytes());proposal_data=json.loads(proposals.read_bytes())
    if result['status']!='finite_small_NAE_chart_resynthesis_complete':raise ValueError('terminal source campaign required')
    if proposal_data['source_catalog_sha256']!=sha(SHARED_CATALOG):raise ValueError('parent catalog changed; rebase before publication')
    shared=json.loads(SHARED_CATALOG.read_bytes());capped=json.loads(SHARED_MAXQ2_CATALOG.read_bytes())
    before={e['modulus']:e for e in shared['entries']};old_variants=copy.deepcopy(shared.get('coefficient_frontier_variants',[]))
    additions={};proofs={}
    for record in result['records']:
        point=record['candidate']
        if point is None:continue
        if point['variables']>=point['source_coordinate_proposal']['source_variables']or point['auxiliary_bits']:
            raise ValueError('expected a real zero-hidden-auxiliary variable reduction')
        point=copy.deepcopy(point);scalar,vector=independent_check(point)
        identity=inverse_leaf_fingerprint(point)
        proofs[identity]=dict(modulus=point['modulus'],variables=point['variables'],scalar=scalar,vector=vector)
        if metrics(point)['maxQ']<=2:raise ValueError('new Q2 result needs a profile-aware transaction')
        point['source_mapped_zero_words_before_final_complement']=point.pop('mapped_source_zero_words')
        point['source_coordinate_canonicalization_before_final_complement']=point.pop('coordinate_canonicalization')
        point.update(verification=vector,metrics=metrics(point),independent_scalar_audit=scalar,
            source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
            independent_scalar_replay_receipt=output.relative_to(ROOT).as_posix(),
            coordinate_projection_is_NOT_a_quadratic_energy_restriction=True,
            source_polynomial_restriction_claimed=False,global_minimality_proved=False,
            global_coefficient_minimality_proved=False,uniform_linear_recurrence_proved=False)
        additions.setdefault(point['modulus'],[]).append(point)
    reviewed_defaults=reviewed_defaults or {17:(9,3),23:(10,4),243:(13,10)}
    if set(additions)!=set(reviewed_defaults):raise ValueError('explicitly reviewed modulus set missing or changed')
    selected=dict(before);new_variants=[e for e in old_variants if e['modulus']not in additions]
    profile_fingerprints={inverse_leaf_fingerprint(e)for e in capped['entries']}
    changes=[];frontier_changes=[]
    for modulus,points in additions.items():
        pool=[before[modulus],*[e for e in old_variants if e['modulus']==modulus],
            *[e for e in capped['entries']if e['modulus']==modulus],*points]
        primary=copy.deepcopy(min(pool,key=shared_leaf_rank))
        for field in('coefficient_frontier_variant','selected_by_explicit_coefficient_cap_only'):primary.pop(field,None)
        selected[modulus]=primary
        if inverse_leaf_fingerprint(primary)!=inverse_leaf_fingerprint(before[modulus]):
            if not shared_leaf_rank(primary)<shared_leaf_rank(before[modulus]):raise ValueError('default regression')
            changes.append(dict(modulus=modulus,old_variables=before[modulus]['variables'],new_variables=primary['variables'],
                old_metrics=metrics(before[modulus]),new_metrics=metrics(primary)))
        winners={}
        for cap in sorted({metrics(e)['maxQ']for e in pool}):
            winner=min((e for e in pool if metrics(e)['maxQ']<=cap),key=shared_leaf_rank)
            winners[inverse_leaf_fingerprint(winner)]=winner
        for identity,winner in winners.items():
            if identity==inverse_leaf_fingerprint(primary)or identity in profile_fingerprints:continue
            variant=copy.deepcopy(winner);scalar,vector=independent_check(variant)
            variant.update(verification=vector,metrics=metrics(variant),coefficient_frontier_variant=True,
                selected_by_explicit_coefficient_cap_only=True)
            new_variants.append(variant)
            frontier_changes.append(dict(modulus=modulus,variables=variant['variables'],metrics=metrics(variant),fingerprint=identity))
    for modulus,wanted in reviewed_defaults.items():
        primary=selected[modulus]
        if (primary['variables'],metrics(primary)['maxQ'])!=tuple(wanted):
            raise ValueError('explicitly reviewed variable-first gain changed')
    if 23 in additions:
        expected_frontier=next(e for e in new_variants if e['modulus']==23)
        if expected_frontier['variables']!=12 or metrics(expected_frontier)['maxQ']!=3:
            raise ValueError('expected12-port Q3 unit23 frontier point')
    protected=[SHARED_CATALOG.with_name(name)for name in(
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    hashes={p.name:sha(p)for p in protected};oldhash=sha(SHARED_CATALOG)
    controllers=copy.deepcopy(shared.get('binary_controller_variants',[]))
    unchanged={m:inverse_leaf_fingerprint(e)for m,e in before.items()if m not in additions}
    backup=output.parent/'catalog_before_small_NAE_gains';backup.mkdir(parents=True,exist_ok=False)
    for p in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt')):shutil.copy2(p,backup/p.name)
    shared['entries']=[selected[m]for m in sorted(selected)]
    unique={inverse_leaf_fingerprint(e):e for e in new_variants}
    shared['coefficient_frontier_variants']=sorted(unique.values(),key=lambda e:(e['modulus'],shared_leaf_rank(e)))
    shared.setdefault('subsequent_verified_promotions',[]).append(dict(
        construction='signed_NAE_equal_column_coordinate_projection_then_unbounded_LP_feasibility',
        primary_changes=changes,frontier_changes=frontier_changes,receipt=output.relative_to(ROOT).as_posix(),
        uniform_linear_recurrence_proved=False))
    atomic_json(SHARED_CATALOG,shared);write_shared_summary(shared)
    if unchanged!={e['modulus']:inverse_leaf_fingerprint(e)for e in shared['entries']if e['modulus']not in additions}:
        raise ValueError('unrelated primary changed')
    if controllers!=shared.get('binary_controller_variants',[]):raise ValueError('binary-controller variant changed')
    if hashes!={p.name:sha(p)for p in protected}:raise ValueError('protected source/profile/recipe catalog changed')
    expected={}
    for modulus in additions:
        pool=[selected[modulus],*[e for e in new_variants if e['modulus']==modulus],
            *[e for e in capped['entries']if e['modulus']==modulus]]
        primary=selected[modulus]
        expected[modulus,None]=(primary['variables'],metrics(primary)['maxQ'])
        for cap in sorted({metrics(e)['maxQ']for e in pool}):
            winner=min((e for e in pool if metrics(e)['maxQ']<=cap),key=shared_leaf_rank)
            expected[modulus,cap]=(winner['variables'],metrics(winner)['maxQ'])
    api=[]
    for(modulus,cap),wanted in expected.items():
        entry=compile_shared_inverse_leaf(modulus,coefficient_cap=cap)
        actual=(entry['variables'],metrics(entry)['maxQ'])
        if actual!=wanted:raise ValueError(f'frontier API mismatch: {(modulus,cap)}:{actual}!={wanted}')
        api.append(dict(modulus=modulus,coefficient_cap=cap,variables=actual[0],maxQ=actual[1]))
    atomic_json(output,dict(status='verified_signed_NAE_gains_and_coefficient_frontiers_published',
        primary_changes=changes,frontier_changes=frontier_changes,independent_positive_proofs=proofs,
        API_checks=api,old_shared_sha256=oldhash,new_shared_sha256=sha(SHARED_CATALOG),
        protected_catalog_hashes_unchanged=hashes,source_campaign_sha256=sha(source),
        explicitly_reviewed_defaults={str(m):v for m,v in reviewed_defaults.items()},
        adapter_costs_included=False,global_minimality_proved=False,uniform_linear_recurrence_proved=False))
    print('PUBLISHED defaults',[(e['modulus'],e['new_variables'],e['new_metrics']['maxQ'])for e in changes],
        'retained coefficient frontiers',[(e['modulus'],e['variables'],e['metrics']['maxQ'])for e in new_variants],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--proposals',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--reviewed-defaults',nargs='+',help='Explicitly reviewed modulus:variables:maxQ results')
    a=p.parse_args()
    reviewed=None
    if a.reviewed_defaults:
        rows=[tuple(map(int,s.split(':')))for s in a.reviewed_defaults]
        if any(len(r)!=3 or min(r)<1 for r in rows)or len({r[0]for r in rows})!=len(rows):
            raise ValueError('unique positive modulus:variables:maxQ triples required')
        reviewed={m:(n,q)for m,n,q in rows}
    run(a.source.resolve(),a.proposals.resolve(),a.output.resolve(),reviewed)
