"""Complete affine centering translations for the existing small group grammar.

This is a finite arithmetic portfolio, not a recurrence or energy lift.
Deduplicate proven decoder geometries BEFORE new feasibility calls. Every
candidate must receive independent full-cube integer audits.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.joint_decoder_group_coordinates import project,complement_centering_bases
from compiler.affine_decoder_equivalence import medium_decoder_geometry_key
from compiler.inverse_witness_groups import census
from compiler.arithmetic_unit_sections import paired_words
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.admit_real_coordinate_gains import audit
from scripts.admit_witness_orbit_gains import successful
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh centered-base experiment required')
    base=ROOT/'research_results/compact_campaign_20261001'
    source=base/'round2494/groups.json';successful(source.parent,1339)
    saved=json.loads(source.read_bytes());prior_path=base/'round2496/groups.json';successful(prior_path.parent,1339)
    prior=json.loads(prior_path.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or prior['source_catalog_sha256']!=EXPECTED:
        raise ValueError('same-epoch small-group portfolio required')
    started=time.monotonic();deadline=started+135
    report=dict(status='centered_group_base_portfolio_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source),prior_path.relative_to(ROOT).as_posix():sha(prior_path)},
        grammars=0,translations=0,prior_decoder_geometry_count=0,new_geometries=[],records=[],verified_candidates=[],
        coefficient_cap_before_feasibility=False,catalog_mutated=False,
        scope='All subgroup translations solving exact centering equations for THIS archived finite basis/radix grammar. '
              'Neither all radix charts nor all group bases; geometry dedup preserves only ANY existence, not maxQ caps.')
    parents={m:compile_shared_inverse_leaf(m)for m in(512,1024,2048)};seeds={}
    for old in saved['parents']:
        m=old['modulus'];parent=parents[m]
        if inverse_leaf_fingerprint(parent)!=old['fingerprint']:raise ValueError('native parent changed')
        seed={k:copy.deepcopy(parent[k])for k in('modulus','target','variables','auxiliary_bits',
            'left_offset','right_offset','left_weights','right_weights')}
        seed.update(arithmetic_only_NOT_a_QUBO=True,mapped_source_zero_words=old['parent']['verification']['all_zero_words'])
        seeds[m]=seed
    geometries={medium_decoder_geometry_key(r['chart'])for r in prior['records']}
    report['prior_decoder_geometry_count']=len(geometries);pool={};seen=set()
    for item in saved['proposals']:
        old=item['proposal'];m=old['modulus'];axes=old['axes'];generators=old['generators'];radices=old['local_radices']
        key=json.dumps([m,axes,generators,radices],separators=(',',':'))
        if key in seen:continue
        seen.add(key);report['grammars']+=1
        new=[tuple(w*v%m for v in g)for g,radix in zip(generators,radices)for w in radix]
        for offset in complement_centering_bases(seeds[m],axes,new):
            report['translations']+=1
            proposal=project(seeds[m],axes,generators,radices,base=offset)
            if proposal is None or proposal['proposed_variables']>17:continue
            chart=canonical_medium_chart(proposal);geometry=medium_decoder_geometry_key(chart)
            if geometry in geometries or geometry in pool:continue
            if any((2*chart[s+'_offset']+sum(chart[s+'_weights']))%m for s in('left','right')):
                raise ValueError('canonicalization lost exact complement-negation transport')
            pool[geometry]=dict(chart=chart,proposal=proposal,geometry=geometry,chart_id=chart_key(chart))
    report['new_geometries']=list(pool.values());atomic_json(output,report)
    print('CENTERED_BASE_GEOMETRIES',report['grammars'],report['translations'],len(geometries),len(pool),flush=True)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for geometry,item in sorted(pool.items(),key=lambda kv:(kv[1]['chart']['variables'],kv[1]['chart']['modulus'],kv[0])):
            if deadline-time.monotonic()<3:break
            chart=item['chart'];groups=census(chart)
            record=dict(chart_id=item['chart_id'],geometry=geometry,modulus=chart['modulus'],variables=chart['variables'],
                        group_counts={k:v for k,v in groups.items()if k!='groups'},sections=[])
            report['records'].append(record)
            for rule in('paired_lex','paired_low_weight','paired_balanced'):
                if deadline-time.monotonic()<2:break
                section=paired_words(chart,groups,rule)
                if any(section==r['result']['care_words']for r in record['sections']):continue
                result=solve_chart(chart,env,seconds=1.5,care=section,exact_vertex=True,active_row_limit=16384)
                row=dict(rule=rule,result=result);record['sections'].append(row)
                if result['exact_farkas']is not None:row['independent_conflict']=scalar_conflict(result)
                if result['candidate']is not None:
                    point=result['candidate'];point['verification'],point['independent_scalar_audit']=audit(point)
                    if deadline-time.monotonic()>10:
                        refined=polish(point,env,seconds=8);row['polish']=refined;point=refined['candidate']
                    point['verification'],point['independent_scalar_audit']=audit(point)
                    if shared_leaf_rank(point)<shared_leaf_rank(parents[point['modulus']]):
                        path=output.parent/f'private_centered_{point["modulus"]}_{len(report["verified_candidates"])}.json'
                        atomic_json(path,point);report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),
                            metrics=metrics(point),modulus=point['modulus'],fingerprint=inverse_leaf_fingerprint(point),
                            independent_admission_STILL_required=True))
                    break
            atomic_json(output,report)
    report.update(status='centered_group_base_portfolio_screened',seconds=time.monotonic()-started,
        declared_new_geometries=len(pool),tested_new_geometries=len(report['records']),
        all_declared_new_geometries_tested=len(pool)==len(report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
