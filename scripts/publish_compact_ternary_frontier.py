"""Independently replay small shared cores and publish only lexicographic gains.

ANY-polished energies are NOT source-polynomial restrictions. Preserve their
decoder mapping separately, verify both complete cubes with independent scalar
and vector oracles, and leave all disjoint radix catalogs and recipe parents
unchanged. Existing capped points omitted from the ordinary API are recovered,
not reported as newly discovered primes.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,shared_leaf_rank,metrics,
    verify_shared_leaf,inverse_leaf_fingerprint,shared_coefficient_profile_summary)
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf,compact_signed_unit27_leaf
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_valuation_leaf import (
    compile_valuation_leaf,verify_valuation_components,witness,metrics as valuation_metrics)
from scripts.generate_dyadic_valuation_catalog import full_cube_audit,summary as recipe_summary


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def independent_check(leaf, *, maximum_variables=21):
    scalar=gray_audit(leaf,maximum_variables=maximum_variables);vector=verify_shared_leaf(leaf)
    if (scalar['all_zero_words']!=vector['all_zero_words'] or
            scalar['unit_pairs']!=vector['unit_pairs'] or
            scalar['minimum_invalid_energy']!=vector['invalid_semantic_gap']):
        raise ValueError('independent complete-cube oracles disagree')
    return scalar,vector


def run(snapshot,output):
    if output.exists():raise ValueError('fresh immutable promotion receipt required')
    base=snapshot/'research_results/compact_campaign_20261001'
    census_path=base/'round1420/affine_census.json'
    polish_path=base/'round1420/polish10.json'
    census=json.loads(census_path.read_bytes());polish=json.loads(polish_path.read_bytes())
    old=json.loads(SHARED_CATALOG.read_bytes());capped=json.loads(SHARED_MAXQ2_CATALOG.read_bytes())
    if (sha(SHARED_CATALOG)!=census['baseline_shared_sha256'] or
            sha(SHARED_MAXQ2_CATALOG)!='792dc1f31f4787eec8a19f6771e782f844328ec707bc2d2728b9315fb25581d6'):
        raise ValueError('reviewed source catalogs changed; rebase before promotion')
    for number in (1419,1420):
        campaign=json.loads((base/f'round{number}/campaign_summary.json').read_bytes())
        if campaign['status']!='complete' or any(j['returncode'] for j in campaign['jobs']):
            raise ValueError('related campaign is not terminal and successful')
    direct=copy.deepcopy(polish['best_certificate']);source=polish['source_record']
    if direct['modulus']!=81 or direct['variables']!=10 or metrics(direct)['maxQ']!=2:
        raise ValueError('expected reviewed ten-variable unit81 maxQ2 point')
    for key in ('variables','left_offset','left_weights','right_offset','right_weights'):
        if direct[key]!=source[key]:raise ValueError('polish silently changed the decoder chart')
    independent_check(source)
    # Only the AFFINE DECODERS still have the old alias identity. The energy
    # was reoptimized and deliberately drops redundant zero representatives.
    direct['decoder_source_aliases']=direct.pop('aliases')
    direct['decoder_source_complement_gauge_word']=direct.pop('selected_complement_gauge_word')
    direct.pop('cell_chart_is_before_complement',None)
    direct.update(source_polynomial_restriction_claimed=False,
        decoder_source_fingerprint=inverse_leaf_fingerprint(source),
        source_campaign=polish_path.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(polish_path),
        construction_type='verified_ANY_unit_fiber_coefficient_polish_of_compact_ternary_affine_chart',
        global_minimality_proved=False,global_coefficient_minimality_proved=False)
    candidates=[*old['entries'],*capped['entries'],*census['candidates'],
                free_signed_unit9_leaf(),compact_signed_unit27_leaf(),direct]
    selected={};cap_selected={}
    for leaf in candidates:
        if leaf['auxiliary_bits']:continue
        p=leaf['modulus']
        if p not in selected or shared_leaf_rank(leaf)<shared_leaf_rank(selected[p]):selected[p]=leaf
        if metrics(leaf)['maxQ']<=2 and(p not in cap_selected or shared_leaf_rank(leaf)<shared_leaf_rank(cap_selected[p])):
            cap_selected[p]=leaf
    previous={e['modulus']:e for e in old['entries']};previous_cap={e['modulus']:e for e in capped['entries']}
    proofs={};changes=[];cap_changes=[]
    for population,before,updates in ((selected,previous,changes),(cap_selected,previous_cap,cap_changes)):
        for p,leaf in list(population.items()):
            if p in before and inverse_leaf_fingerprint(leaf)==inverse_leaf_fingerprint(before[p]):
                population[p]=before[p];continue
            if p in before and not shared_leaf_rank(leaf)<shared_leaf_rank(before[p]):
                raise ValueError('non-improving catalog replacement')
            leaf=copy.deepcopy(leaf);identity=inverse_leaf_fingerprint(leaf)
            if identity not in proofs:
                scalar,vector=independent_check(leaf)
                proofs[identity]=dict(modulus=p,variables=leaf['variables'],scalar=scalar,vector=vector)
            leaf['verification']=proofs[identity]['vector'];leaf['metrics']=metrics(leaf)
            leaf['independent_scalar_replay_receipt']=output.relative_to(ROOT).as_posix()
            population[p]=leaf
            updates.append(dict(modulus=p,previous_rank=shared_leaf_rank(before[p])if p in before else None,
                new_rank=shared_leaf_rank(leaf),fingerprint=identity,
                new_prime_discovery=False,recovered_existing_case=p not in previous))
    if not {9,27,81}<={c['modulus']for c in changes}:raise ValueError('reviewed ternary gains missing')
    protected=[ROOT/'sat_qubo/data'/name for name in (
        'qubo_mod_n_eq_k.json','qubo_mod_n_eq_k.txt','qubo_mod_n_eq_k_maxQ2.json',
        'qubo_mod_n_eq_k_maxQ2.txt','qubo_mod_n_eq_k_valuation_recipes.json',
        'qubo_mod_n_eq_k_valuation_recipes.txt')]
    protected_hashes={p.name:sha(p) for p in protected[:4]}
    # A census also recovers a sparser equal-width unit256 gauge. Rebinding
    # its child recipe requires a NEW component proof AND full child cube,
    # not merely replacing the parent's fingerprint or old proof metadata.
    recipes=json.loads(protected[4].read_bytes())
    recipe_rebindings=[]
    for recipe in recipes['entries']:
        if recipe['parent_kind']=='shared_unit_catalog':
            p=1<<recipe['residual_width']
            if inverse_leaf_fingerprint(previous[p])!=inverse_leaf_fingerprint(selected[p]):
                child=compile_valuation_leaf(selected[p],recipe['valuation'],bounded_fanout=recipe['bounded_fanout'])
                fresh_metrics=valuation_metrics(child)
                if (fresh_metrics['variables'],fresh_metrics['maxQ'],fresh_metrics['quadratic_terms'])>(
                        recipe['metrics']['variables'],recipe['metrics']['maxQ'],recipe['metrics']['quadratic_terms']):
                    raise ValueError('recipe replacement would regress its size/coefficient/edge quality')
                proof=verify_valuation_components(child);cube=full_cube_audit(child)
                count=0
                for a in range(child['modulus']):
                    for b in range(child['modulus']):
                        if a*b%child['modulus']==child['target']:
                            witness(child,a,b);count+=1
                if count!=proof['valid_semantic_pairs']:raise ValueError('rebound recipe witness coverage differs')
                recipe.update(parent_leaf_sha256=inverse_leaf_fingerprint(selected[p]),metrics=fresh_metrics,
                    component_proof=proof,cube_audit=cube,every_semantic_pair_constructively_replayed=count)
                bounded=compile_valuation_leaf(selected[p],recipe['valuation'],bounded_fanout=True)
                recipe['bounded_fanout_variant']=dict(metrics=valuation_metrics(bounded),
                    component_proof=verify_valuation_components(bounded))
                recipe_rebindings.append(dict(modulus=recipe['modulus'],target=recipe['target'],
                    unit_parent=p,parent_leaf_sha256=recipe['parent_leaf_sha256'],component_proof=proof,cube_audit=cube))
    backup=output.parent/'catalog_before_ternary_frontier';backup.mkdir(parents=True,exist_ok=True)
    for p in (SHARED_CATALOG,SHARED_CATALOG.with_suffix('.txt'),SHARED_MAXQ2_CATALOG,SHARED_MAXQ2_CATALOG.with_suffix('.txt'),*protected[4:]):
        target=backup/p.name
        if target.exists():raise ValueError('immutable pre-promotion backup exists')
        shutil.copy2(p,target)
    updated=copy.deepcopy(old);updated['entries']=[selected[p]for p in sorted(selected)]
    updated.setdefault('subsequent_verified_promotions',[]).append(dict(
        construction='finite_signed_ternary_and_ANY_zero_reoptimization',changes=changes,
        source_census_sha256=sha(census_path),source_polish_sha256=sha(polish_path),
        no_uniform_linear_compiler_proved=True))
    cap_updated=copy.deepcopy(capped);cap_updated['entries']=[cap_selected[p]for p in sorted(cap_selected)]
    atomic_json(SHARED_CATALOG,updated);write_shared_summary(updated)
    atomic_json(SHARED_MAXQ2_CATALOG,cap_updated)
    SHARED_MAXQ2_CATALOG.with_suffix('.txt').write_text(shared_coefficient_profile_summary(cap_updated),encoding='utf-8')
    for recipe in recipes['entries']:
        if any(r['modulus']==recipe['modulus']and r['target']==recipe['target']for r in recipe_rebindings):
            recipe['parent_catalog_sha256']=sha(SHARED_CATALOG)
    if recipe_rebindings:
        recipes['subsequent_verified_parent_rebindings']=recipe_rebindings
        atomic_json(protected[4],recipes);protected[5].write_text(recipe_summary(recipes),encoding='utf-8')
    if protected_hashes!={p.name:sha(p)for p in protected[:4]}:raise ValueError('protected catalog changed')
    report=dict(status='independently_replayed_compact_ternary_and_existing_API_gains_published',
        changes=changes,capped_changes=cap_changes,independent_proofs=proofs,
        source_census_sha256=sha(census_path),source_polish_sha256=sha(polish_path),
        shared_catalog_sha256=sha(SHARED_CATALOG),shared_maxQ2_sha256=sha(SHARED_MAXQ2_CATALOG),
        protected_catalog_hashes_unchanged=protected_hashes,
        independently_rebuilt_recipe_parents=recipe_rebindings,recipe_catalog_sha256=sha(protected[4]),
        binary_controller_variants_unchanged=updated.get('binary_controller_variants')==old.get('binary_controller_variants'),
        old_81_default=(previous[81]['variables'],metrics(previous[81])['maxQ']),
        new_81_default=(selected[81]['variables'],metrics(selected[81])['maxQ']),
        mod27_information_optimality_proved=True,uniform_linear_compiler_proved=False,
        modular_adapter_costs_included=False,new_prime_discovery_claimed=False)
    atomic_json(output,report)
    print('PUBLISHED',[(r['modulus'],r['new_rank'][:3])for r in changes],flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--snapshot',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.snapshot.resolve(),a.output.resolve())
