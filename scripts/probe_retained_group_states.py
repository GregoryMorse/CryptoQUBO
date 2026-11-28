"""Retain original arithmetic state ports while recoding a high subgroup.

The preceding portfolio replaced every eligible high coordinate at once.
Here one or two original coordinates are retained, explicitly and without
hidden auxiliaries. All final separators are NEW and LP-first.
"""
from pathlib import Path
import argparse
import copy
from itertools import combinations
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.joint_decoder_group_coordinates import bases,order,project,complement_centering_bases
from compiler.affine_decoder_equivalence import medium_decoder_geometry_key
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_any_chart import solve_chart as any_chart
from compiler.mandatory_witness_relaxation import solve_chart as mandatory
from compiler.lazy_coefficient_polish import polish
from compiler.inverse_witness_groups import census
from compiler.arithmetic_unit_sections import paired_words
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion
from scripts.admit_witness_orbit_gains import successful
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh retained-state experiment required')
    base=ROOT/'research_results/compact_campaign_20261001';source=base/'round2494/groups.json'
    successful(source.parent,1339);saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('reviewed arithmetic parent epoch required')
    parents={m:compile_shared_inverse_leaf(m)for m in(1024,2048)};seeds={}
    for old in saved['parents']:
        m=old['modulus']
        if m not in parents:continue
        if inverse_leaf_fingerprint(parents[m])!=old['fingerprint']:raise ValueError('source leaf changed')
        seed={k:copy.deepcopy(parents[m][k])for k in('modulus','target','variables','auxiliary_bits',
            'left_offset','right_offset','left_weights','right_weights')}
        seed.update(arithmetic_only_NOT_a_QUBO=True,mapped_source_zero_words=old['parent']['verification']['all_zero_words'])
        seeds[m]=seed
    started=time.monotonic();deadline=started+175
    report=dict(status='retained_group_state_portfolio_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source)},proposals=[],records=[],ANY_records=[],verified_candidates=[],
        source_subsets=0,proposed_geometries=0,prior_geometry_duplicates=0,enumeration_budget_complete=True,
        coefficient_cap_before_feasibility=False,catalog_mutated=False,
        scope='THISboundedfirst-two-basis/binary-digit/one-or-two-retained-original-state grammar. '
              'Neither all radices nor all group bases. Retained ports have real decoder weights; no hidden energy or auxiliary.')
    prior=json.loads((base/'round2496/groups.json').read_bytes())
    centered=json.loads((base/'round2514/centered.json').read_bytes())
    for path in(base/'round2496/groups.json',base/'round2514/centered.json'):
        report['sources'][path.relative_to(ROOT).as_posix()]=sha(path)
    old_keys={medium_decoder_geometry_key(r['chart'])for r in prior['records']}
    old_keys.update(p['geometry']for p in centered['new_geometries']);pool={}
    for group in saved['groups']:
        m=group['modulus']
        if m not in seeds:continue
        original_axes=group['source_axes']
        for count in(1,2):
            for retained in combinations(original_axes,count):
                if time.monotonic()-started>55:
                    report['enumeration_budget_complete']=False;break
                axes=[i for i in original_axes if i not in retained];report['source_subsets']+=1
                columns=[(seeds[m]['left_weights'][i],seeds[m]['right_weights'][i])for i in axes]
                H,found=bases(columns,m,maximum=2)
                for generators in found:
                    radices=[[1<<j for j in range(order(g,m).bit_length()-1)]for g in generators]
                    n=len(seeds[m]['left_weights'])-len(axes)+sum(map(len,radices))
                    if n>=parents[m]['variables']or n>17:continue
                    new=[tuple(w*v%m for v in g)for g,radix in zip(generators,radices)for w in radix]
                    offsets=[(0,0),*map(tuple,complement_centering_bases(seeds[m],axes,new))]
                    for offset in dict.fromkeys(offsets):
                        proposal=project(seeds[m],axes,generators,radices,base=offset)
                        chart=canonical_medium_chart(proposal);geometry=medium_decoder_geometry_key(chart)
                        if geometry in old_keys:report['prior_geometry_duplicates']+=1;continue
                        if geometry in pool:continue
                        pool[geometry]=dict(proposal=proposal,chart=chart,geometry=geometry,chart_id=chart_key(chart),
                            retained_original_states=list(retained),original_group_axes=original_axes,quantum=group['quantum'],
                            parent_fingerprint=inverse_leaf_fingerprint(parents[m]))
            if not report['enumeration_budget_complete']:break
        if not report['enumeration_budget_complete']:break
    report['proposals']=list(pool.values());report['proposed_geometries']=len(pool)
    # Favor the less aggressive compact17/14-port backoffs first; within a
    # width include both parent moduli before another geometry from either.
    queues={m:sorted((p for p in pool.values()if p['chart']['modulus']==m),
        key=lambda p:(-p['chart']['variables'],len(p['retained_original_states']),p['geometry']))for m in(2048,1024)}
    queue=[queues[m][i]for i in range(max(map(len,queues.values()),default=0))for m in queues if i<len(queues[m])]
    atomic_json(output,report);print('RETAINED_GROUP_GEOMETRIES',report['source_subsets'],len(pool),report['enumeration_budget_complete'],flush=True)
    def retain(point,kind):
        point['verification'],point['independent_scalar_audit']=audit(point)
        if shared_leaf_rank(point)<shared_leaf_rank(parents[point['modulus']]):
            path=output.parent/f'private_retained_{point["modulus"]}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=point['modulus'],
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),kind=kind,
                independent_admission_STILL_required=True))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in queue:
            if deadline-time.monotonic()<30:break
            chart=item['chart'];result=solve_chart(chart,env,seconds=1.2,exact_vertex=True,active_row_limit=16384)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],fixed_result=result)
            report['records'].append(row)
            if result['exact_farkas']is not None:row['independent_fixed_conflict']=scalar_conflict(result)
            if result['candidate']is not None:
                refined=polish(result['candidate'],env,seconds=10);row['polish']=refined;retain(refined['candidate'],'mapped_original_section')
            relaxed=mandatory(chart,env,seconds=.5,seed_proof=result['exact_farkas']);row['mandatory_result']=relaxed
            if relaxed['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
                row['independent_ANY_exclusion']=audit_exclusion(chart,relaxed)
            if len(report['records'])%8==0:atomic_json(output,report)
        choices=[r for r in report['records']if 'independent_ANY_exclusion'not in r and r['fixed_result']['candidate']is None]
        choices.sort(key=lambda r:(-r['variables'],r['modulus'],r['chart_id']))
        for row in choices[:2]:
            if deadline-time.monotonic()<2:break
            chart=next(p['chart']for p in report['proposals']if p['chart_id']==row['chart_id'])
            groups=census(chart);proof=row['fixed_result']['exact_farkas']
            if groups['valid_native_words']>4096:continue
            result=any_chart(chart,env,seconds=min(12,deadline-time.monotonic()-1),seed_proofs=[proof]if proof else[],
                exact_vertex=True,active_row_limit=16384,max_iterations=256)
            report['ANY_records'].append(dict(chart_id=row['chart_id'],result=result))
            if result['candidate']is not None:retain(result['candidate'],'ANY_section')
    report.update(status='retained_group_state_portfolio_finished',seconds=time.monotonic()-started,
        tested_geometries=len(report['records']),all_declared_geometries_tested=len(report['records'])==len(pool))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
