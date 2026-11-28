"""Resolve arithmetic affine dependencies before trying final separators."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.modular_arithmetic_basis import prepare,quotient,proposals as basis_proposals
from compiler.rational_boolean_coordinates import enumerate_wide_forms,project_wide_numerator
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.witness_orbit_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.probe_small_NAE_merge_charts import canonical_lineage_chart,canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,inverse_leaf_fingerprint,shared_leaf_rank


def score(item):
    p=item['proposal'];m=p['modulus']
    return(p['proposed_variables'],sum(min(w,m-w)for side in('left','right')for w in p[side+'_weights']),item['chart_id'])


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh arithmetic-basis retirement destination required')
    source=ROOT/'research_results/compact_campaign_20261001/round2472/beams.json';saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('beam source epoch changed')
    started=time.monotonic();deadline=started+245;generation_deadline=started+55
    parents={r['modulus']:r['parent']for r in saved['parents']};best={m:p for m,p in parents.items()}
    published=json.loads(SHARED_CATALOG.read_bytes())
    for p in published['entries']:best[p['modulus']]=p
    pool={};report=dict(status='modular_arithmetic_basis_retirements_running',source_catalog_sha256=EXPECTED,
        source_beams_sha256=sha(source),basis_records=[],censuses=[],proposals=[],records=[],verified_candidates=[],
        catalog_mutated=False,intermediate_energy_certificates_claimed=False,
        scope='EXACTunit-pivotbasisofALLselectedarithmeticcare;retainoriginalredundantcoordinates '
              'asfinitefinalportfolio,andBooleanreadoutchildren. Noenergyinheritance. '
              'FinalunboundedLP/exactintegerproof/cubeauditbeforepolish. NOTallbasesorallradices.')
    roots=[]
    def save(proposal,seed_id,lineage):
        child=canonical_lineage_chart(proposal);identity=chart_key(child)
        item=dict(proposal=proposal,seed_id=seed_id,lineage=lineage,chart_id=identity)
        if child['variables']<=17 and identity not in pool and len(pool)<700:pool[identity]=item
        return child,item
    for seed_record in saved['seeds']:
        if time.monotonic()>generation_deadline:break
        seed=seed_record['chart']
        try:prepared,options,complete=basis_proposals(seed,maximum_variables=17,maximum=96)
        except ValueError as error:
            if 'nonunit torsion'not in str(error):raise
            report['basis_records'].append(dict(seed_id=seed_record['id'],status='nonunit_ring_profile_unresolved',error=str(error)));continue
        row=dict(seed_id=seed_record['id'],source_variables=seed['variables'],basis_variables=prepared['basis_variables'],
            reconstruction_rows=prepared['reconstruction_rows'],basis_columns=prepared['basis_columns'],
            declared_options=len(options),all_redundant_subsets_generated=complete)
        report['basis_records'].append(row)
        direct=quotient(seed,prepared)
        if direct is not None:
            child,item=save(direct,seed_record['id'],[dict(kind='modular_basis',proposal=direct)])
            roots.append((child,item))
        for proposal in options:
            save(proposal,seed_record['id'],[dict(kind='modular_basis',proposal=proposal)])
        print('MODULAR_BASIS',seed_record['id'],seed['variables'],prepared['basis_variables'],
            direct['proposed_variables']if direct is not None else None,len(options),flush=True)
    for depth in range(2):
        next_roots={}
        for chart,item in roots:
            if time.monotonic()>generation_deadline:break
            n=chart['variables'];words=chart['mapped_source_zero_words']
            B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
            try:census=enumerate_wide_forms(B)
            except ValueError as error:
                if 'full-rank exact minor'not in str(error):raise
                report['censuses'].append(dict(seed_id=item['seed_id'],variables=n,status='additional_arithmetic_dependency',error=str(error)));continue
            count=0
            for form in census['forms']:
                if time.monotonic()>generation_deadline:break
                for p in project_wide_numerator(chart,words,form):
                    child,child_item=save(p,item['seed_id'],[*item['lineage'],dict(kind='Boolean_numerator',proposal=p)])
                    count+=1
                    if child['variables']>17:next_roots[child_item['chart_id']]=(child,child_item)
            report['censuses'].append(dict(seed_id=item['seed_id'],variables=n,depth=depth,
                census=census,raw_children=count))
        roots=sorted(next_roots.values(),key=lambda pair:score(pair[1]))[:4]
        if not roots:break
    report['generation_seconds']=time.monotonic()-started;report['proposals']=list(pool.values());atomic_json(output,report)
    queues={m:[]for m in(73,79,71,67,53,49,41)}
    for item in pool.values():queues[item['proposal']['modulus']].append(item)
    for values in queues.values():values.sort(key=score)
    ordered=[]
    for i in range(max(map(len,queues.values()),default=0)):
        ordered.extend(values[i]for values in queues.values()if i<len(values))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        polished={}
        for item in ordered:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(item['proposal']);chart.update(arithmetic_coordinate_lineage=item['lineage'],
                arithmetic_coordinate_seed_id=item['seed_id'],arithmetic_coordinate_lineage_source=source.relative_to(ROOT).as_posix())
            result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],result=result);report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];m=point['modulus'];remaining=deadline-time.monotonic()
                if remaining>=5 and polished.get(m,0)<2:
                    refined=polish(point,env,seconds=min(12,remaining));row['polish']=refined;point=refined['candidate'];polished[m]=polished.get(m,0)+1
                point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
                if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
                    path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=point['variables'],
                        fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),independent_admission_STILL_required=True));best[m]=point
            if len(report['records'])%8==0 or result['candidate']is not None:atomic_json(output,report)
            print('MODULAR_BASIS_LP',chart['modulus'],chart['variables'],result['status'],metrics(best[chart['modulus']])['maxQ'],flush=True)
    report.update(status='modular_basis_private_gains_NEED_admission'if report['verified_candidates']else
        'modular_basis_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_final_charts=len(ordered),tested_final_charts=len(report['records']),
        all_declared_final_charts_tested=len(ordered)==len(report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
