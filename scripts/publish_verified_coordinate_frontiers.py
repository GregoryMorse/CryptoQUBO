"""Explicitly reviewed, independently audited coordinate-catalog transaction.

Select variable-first and explicit coefficient-cap Pareto points together.
A new SHARED modulus must improve its existing legacy physical-bit count;
retain that exact legacy formula as a cap fallback when it is nondominated.
Nothing here claims a globally minimum encoding or a uniform compiler.
"""
from pathlib import Path
import argparse,copy,json,shutil,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,
    compile_shared_inverse_leaf,shared_coefficient_profile_summary)
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from scripts.seed_verified_disjoint_inverse_parents import literal_parent
from scripts.publish_compact_ternary_frontier import independent_check
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(review_path,reports,parent_reports,output,*,audit_maximum_variables=21):
    review_path=review_path.resolve();output=output.resolve()
    reports=[p.resolve()for p in reports];parent_reports=[p.resolve()for p in parent_reports]
    if output.exists():raise ValueError('fresh immutable coordinate publication required')
    review=json.loads(review_path.read_bytes())
    if sha(SHARED_CATALOG)!=review['source_shared_sha256']or sha(SHARED_MAXQ2_CATALOG)!=review['source_shared_maxQ2_sha256']:
        raise ValueError('reviewed source catalogs changed')
    shared=json.loads(SHARED_CATALOG.read_bytes());profile=json.loads(SHARED_MAXQ2_CATALOG.read_bytes())
    before={e['modulus']:e for e in shared['entries']};before2={e['modulus']:e for e in profile['entries']}
    old_variants=copy.deepcopy(shared.get('coefficient_frontier_variants',[]))
    expected={int(m):tuple(v)for m,v in review['primary_results'].items()}
    expected2={int(m):tuple(v)for m,v in review.get('maxQ2_results',{}).items()}
    parents={inverse_leaf_fingerprint(p):p for p in [*shared['entries'],*profile['entries'],*shared.get('coefficient_frontier_variants',[])]}
    for path in parent_reports:
        data=json.loads(path.read_bytes())
        for parent in data.get('verified_candidate_parent_portfolio',[]):parents[inverse_leaf_fingerprint(parent)]=parent
        for row in data.get('records',[]):
            for name in('candidate','source_parent'):
                if row.get(name)is not None:
                    parent=row[name];parents[inverse_leaf_fingerprint(parent)]=parent
    pools={m:[p]for m,p in before.items()}
    for p in [*profile['entries'],*shared.get('coefficient_frontier_variants',[])]:pools[p['modulus']].append(p)
    legacy=load_modular_cache();new_shared={m for m in expected if m not in before};fallbacks={}
    for m in new_shared:
        if (m,1,False)not in legacy:raise ValueError('new arithmetic moduli require a separate reviewed discovery workflow')
        p=literal_parent(m,legacy[m,1,False]);p['source_legacy_catalog_sha256']=sha(DEFAULT_MODULAR_CACHE)
        fallbacks[m]=p;pools[m]=[p];parents[inverse_leaf_fingerprint(p)]=p
    new_points={};point_sources={}
    for path in reports:
        data=json.loads(path.read_bytes())
        if not data['status'].startswith('finite_'):raise ValueError('terminal positive source required')
        for row in data['records']:
            if row.get('candidate')is None:continue
            p=copy.deepcopy(row['candidate']);identity=inverse_leaf_fingerprint(p)
            if p['auxiliary_bits']:raise ValueError('hidden auxiliaries are forbidden')
            if p['modulus']not in pools:raise ValueError('unreviewed new shared modulus in candidate report')
            p['metrics']=metrics(p);pools[p['modulus']].append(p);new_points[identity]=p;point_sources[identity]=(path,row)
            parents[identity]=p
            if row.get('verified_seed')is not None:
                seed=row['verified_seed'];parents[inverse_leaf_fingerprint(seed)]=seed
    primary={m:min(pool,key=shared_leaf_rank)for m,pool in pools.items()}
    q2={m:min((p for p in pool if metrics(p)['maxQ']<=2),key=shared_leaf_rank)
        for m,pool in pools.items()if any(metrics(p)['maxQ']<=2 for p in pool)}
    changed={m for m,p in primary.items()if m not in before or inverse_leaf_fingerprint(p)!=inverse_leaf_fingerprint(before[m])}
    changed2={m for m,p in q2.items()if m not in before2 or inverse_leaf_fingerprint(p)!=inverse_leaf_fingerprint(before2[m])}
    if changed!=set(expected)or changed2!=set(expected2):raise ValueError('actual improvements differ from explicit review')
    for choices,wanted in((primary,expected),(q2,expected2)):
        for m,target in wanted.items():
            if(choices[m]['variables'],metrics(choices[m])['maxQ'])!=target:raise ValueError('reviewed result changed')
    for m in new_shared:
        if primary[m]['variables']>=fallbacks[m]['variables']:raise ValueError('new shared entry does not compact the known legacy source')
    variants={}
    for m,pool in pools.items():
        for cap in sorted({metrics(p)['maxQ']for p in pool}):
            p=min((e for e in pool if metrics(e)['maxQ']<=cap),key=shared_leaf_rank);identity=inverse_leaf_fingerprint(p)
            if identity==inverse_leaf_fingerprint(primary[m])or(m in q2 and identity==inverse_leaf_fingerprint(q2[m])):continue
            variants[identity]=p
    for row in review['API_checks']:
        choices=([primary[row['modulus']]]if row['cap']is None else
            [p for p in pools[row['modulus']]if metrics(p)['maxQ']<=row['cap']])
        if not choices:raise ValueError('reviewed API cap has no planned candidate')
        planned=min(choices,key=shared_leaf_rank)
        if(planned['variables'],metrics(planned)['maxQ'])!=(row['variables'],row['maxQ']):
            raise ValueError('reviewed API result differs before any catalog mutation')
    # A referenced exact unit parent may never be silently rebound.
    recipes=json.loads(SHARED_CATALOG.with_name('qubo_mod_n_eq_k_valuation_recipes.json').read_bytes())
    for recipe in recipes['entries']:
        if recipe['parent_kind']=='shared_unit_catalog'and(1<<recipe['residual_width'])in changed:
            raise ValueError('changed recipe parent needs a separate fresh recipe reconstruction')
    audited={};proofs={}
    for p in [*primary.values(),*q2.values(),*variants.values()]:
        identity=inverse_leaf_fingerprint(p)
        if identity in audited:continue
        leaf=copy.deepcopy(p)
        if identity in new_points or p['modulus']in new_shared:
            scalar,vector=independent_check(leaf,maximum_variables=audit_maximum_variables)
            if identity in new_points:
                path,row=point_sources[identity]
                ancestor=leaf.get('source_coordinate_proposal',{}).get('source_fingerprint')
                if ancestor not in parents:raise ValueError('candidate lineage parent missing from source reports')
                independent_check(parents[ancestor],maximum_variables=audit_maximum_variables)
                leaf.update(source_campaign=path.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(path),
                    independent_replay_receipt=output.relative_to(ROOT).as_posix(),
                    coordinate_projection_is_NOT_a_quadratic_energy_restriction=True,
                    source_polynomial_restriction_claimed=False)
            leaf.update(verification=vector,metrics=metrics(leaf),independent_scalar_audit=scalar,
                global_minimality_proved=False,uniform_linear_recurrence_proved=False)
            for old,new in(('mapped_source_zero_words','source_mapped_zero_words_before_final_complement'),
                ('coordinate_canonicalization','source_coordinate_canonicalization_before_final_complement')):
                if old in leaf:leaf[new]=leaf.pop(old)
            proofs[identity]=dict(modulus=leaf['modulus'],variables=leaf['variables'],metrics=metrics(leaf),scalar=scalar,vector=vector)
        audited[identity]=leaf
    def prepared(p,variant=False):
        leaf=copy.deepcopy(audited[inverse_leaf_fingerprint(p)])
        for field in('coefficient_frontier_variant','selected_by_explicit_coefficient_cap_only'):leaf.pop(field,None)
        if variant:leaf.update(coefficient_frontier_variant=True,selected_by_explicit_coefficient_cap_only=True)
        return leaf
    protected=[SHARED_CATALOG.with_name(n)for n in('qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt',
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt')]
    hashes={p.name:sha(p)for p in protected};old_profile_hash=sha(SHARED_MAXQ2_CATALOG)
    controllers=copy.deepcopy(shared.get('binary_controller_variants',[]))
    # Render both planned summaries before the first catalog write. A missing
    # provenance field must not leave JSON ahead of TXT/profile publication.
    planned_shared=copy.deepcopy(shared)
    planned_shared['entries']=[prepared(primary[m])for m in sorted(primary)]
    planned_shared['coefficient_frontier_variants']=sorted((prepared(p,True)for p in variants.values()),key=lambda p:(p['modulus'],shared_leaf_rank(p)))
    planned_summary=shared_summary(planned_shared)
    planned_profile=copy.deepcopy(profile)
    planned_profile['entries']=[prepared(q2[m])for m in sorted(q2)]
    planned_profile_summary=shared_coefficient_profile_summary(planned_profile)
    backup=output.parent/'catalog_before_coordinate_frontiers';backup.mkdir(parents=True,exist_ok=False)
    for path in(SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'),SHARED_MAXQ2_CATALOG,SHARED_MAXQ2_CATALOG.with_suffix('.txt')):
        shutil.copy2(path,backup/path.name)
    if sha(SHARED_CATALOG)!=review['source_shared_sha256']or sha(SHARED_MAXQ2_CATALOG)!=review['source_shared_maxQ2_sha256']:
        raise ValueError('concurrent catalog change')
    shared['entries']=[prepared(primary[m])for m in sorted(primary)]
    shared['coefficient_frontier_variants']=sorted((prepared(p,True)for p in variants.values()),key=lambda p:(p['modulus'],shared_leaf_rank(p)))
    history=dict(construction='verified_coordinate_projection_and_fixed_face_coefficient_polish',
        primary_changed=sorted(changed),new_shared_moduli=sorted(new_shared),new_arithmetic_moduli=[],
        maxQ2_changed=sorted(changed2),receipt=output.relative_to(ROOT).as_posix(),uniform_linear_recurrence_proved=False)
    shared.setdefault('subsequent_verified_promotions',[]).append(history)
    atomic_json(SHARED_CATALOG,shared);atomic_text(SHARED_CATALOG.with_suffix('.txt'),planned_summary)
    if changed2:
        profile['entries']=[prepared(q2[m])for m in sorted(q2)]
        profile.setdefault('subsequent_verified_promotions',[]).append(history)
        atomic_json(SHARED_MAXQ2_CATALOG,profile)
        target=SHARED_MAXQ2_CATALOG.with_suffix('.txt');temporary=target.with_suffix('.txt.tmp')
        with temporary.open('w',encoding='utf-8',newline='\n')as f:f.write(planned_profile_summary)
        temporary.replace(target)
    elif sha(SHARED_MAXQ2_CATALOG)!=old_profile_hash:raise ValueError('unrelated Q2 profile changed')
    checks=[]
    for row in review['API_checks']:
        leaf=compile_shared_inverse_leaf(row['modulus'],coefficient_cap=row['cap'])
        if(leaf['variables'],metrics(leaf)['maxQ'])!=(row['variables'],row['maxQ']):raise ValueError('reviewed API frontier changed')
        checks.append(row)
    if hashes!={p.name:sha(p)for p in protected}or controllers!=shared.get('binary_controller_variants',[]):
        raise ValueError('protected catalogs or binary controllers changed')
    for m,p in before.items():
        if m not in changed and inverse_leaf_fingerprint(p)!=inverse_leaf_fingerprint(primary[m]):raise ValueError('unrelated primary changed')
    atomic_json(output,dict(status='reviewed_coordinate_frontiers_published',new_shared_moduli=sorted(new_shared),new_arithmetic_moduli=[],
        primary_changes=[dict(modulus=m,old_rank=shared_leaf_rank(before[m])if m in before else None,
            legacy_rank=shared_leaf_rank(fallbacks[m])if m in fallbacks else None,new_rank=shared_leaf_rank(primary[m]))for m in sorted(changed)],
        coefficient_frontier_changes=[dict(modulus=m,
            before=[shared_leaf_rank(p)for p in old_variants if p['modulus']==m],
            after=[shared_leaf_rank(p)for p in variants.values()if p['modulus']==m])
            for m in sorted(pools)if
                {inverse_leaf_fingerprint(p)for p in old_variants if p['modulus']==m}!=
                {inverse_leaf_fingerprint(p)for p in variants.values()if p['modulus']==m}],
        maxQ2_changes=sorted(changed2),independent_positive_proofs=proofs,API_checks=checks,
        old_shared_sha256=review['source_shared_sha256'],new_shared_sha256=sha(SHARED_CATALOG),
        old_shared_maxQ2_sha256=review['source_shared_maxQ2_sha256'],new_shared_maxQ2_sha256=sha(SHARED_MAXQ2_CATALOG),
        protected_catalog_hashes_unchanged=hashes,review_sha256=sha(review_path),uniform_linear_recurrence_proved=False))
    print('PUBLISHED',expected,'Q2 changes',expected2,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('review','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--reports',type=Path,nargs='+',required=True);p.add_argument('--parents',type=Path,nargs='*',default=[])
    p.add_argument('--audit-maximum-variables',type=int,choices=(21,22,23,24),default=21)
    a=p.parse_args();run(a.review,a.reports,a.parents,a.output,audit_maximum_variables=a.audit_maximum_variables)
