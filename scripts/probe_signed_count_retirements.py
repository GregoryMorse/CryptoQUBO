"""Joint count-coordinate children of verified arithmetic unit sections."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.signed_count_coordinates import groups,project
from compiler.modular_arithmetic_basis import prepare,quotient
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.witness_orbit_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.probe_small_NAE_merge_charts import canonical_lineage_chart,canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,metrics,shared_leaf_rank,inverse_leaf_fingerprint


def score(item):
    p=item['proposal'];return(p['proposed_variables'],item['chart_id'])


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh signed-count arithmetic experiment required')
    source=ROOT/'research_results/compact_campaign_20261001/round2472/beams.json';saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('source epoch changed')
    seeds=list(saved['seeds']);parents={r['modulus']:r['parent']for r in saved['parents']}
    for m in(1024,2048):
        parent=compile_shared_inverse_leaf(m);parent['verification'],parent['independent_scalar_audit']=audit(parent);parents[m]=parent
        chart={k:parent[k]for k in('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights')}
        chart.update(mapped_source_zero_words=parent['verification']['all_zero_words'],arithmetic_only_NOT_a_QUBO=True,
            source_verified_parent_fingerprint=inverse_leaf_fingerprint(parent),arithmetic_section_rule='published_complete_zero_graph')
        seeds.insert(0,dict(id=f'{m}:published_complete_zero_graph',chart=chart))
    best={m:p for m,p in parents.items()}
    for p in json.loads(SHARED_CATALOG.read_bytes())['entries']:best[p['modulus']]=p
    started=time.monotonic();deadline=started+190;pool={};seen=set()
    report=dict(status='signed_count_arithmetic_retirements_running',source_catalog_sha256=EXPECTED,
        source_beams_sha256=sha(source),source_parents=[dict(modulus=m,parent=p)for m,p in parents.items()],
        seeds=seeds,transitions=[],proposals=[],records=[],verified_candidates=[],catalog_mutated=False,
        scope='EXISTINGequal-columnbinarycountquotientplusSIGNEDnormalizationandboundedpairedcountcodes. '
              'Depth3/beam4arithmetic-onlylineages,unit-pivotpruning; finalLP/integer/nativeproofONLY. '
              'Includescurrent1024/2048parityprojections. NOTanewgeneralcountquadratizationtheorem.')
    nodes=[dict(chart=r['chart'],seed_id=r['id'],lineage=[])for r in seeds]
    def save(p,seed_id,lineage):
        child=canonical_lineage_chart(p);key=chart_key(child);item=dict(proposal=p,seed_id=seed_id,lineage=lineage,chart_id=key)
        if child['variables']<=17 and key not in pool:pool[key]=item
        return child,item
    for depth in range(3):
        pending={}
        for node in nodes:
            chart=node['chart'];identity=chart_key(chart)
            if identity in seen:continue
            seen.add(identity)
            for axes in groups(chart):
                for mode,phase in(('binary',0),('bounded_paired',0),('bounded_paired',1)):
                    p=project(chart,axes,mode=mode,phase=phase)
                    if p is None:continue
                    lineage=[*node['lineage'],dict(kind='signed_count',proposal=p)]
                    child,item=save(p,node['seed_id'],lineage)
                    pending[item['chart_id']]=dict(item,chart=child)
                    report['transitions'].append(dict(modulus=chart['modulus'],source_variables=chart['variables'],
                        target_variables=child['variables'],seed_id=node['seed_id'],mode=mode,phase=phase,axes=axes))
                    try:
                        prepared=prepare(child);reduced=quotient(child,prepared)
                    except ValueError as error:
                        if 'nonunit torsion'not in str(error):raise
                        reduced=None
                    if reduced is not None:
                        small,small_item=save(reduced,node['seed_id'],[*lineage,dict(kind='modular_basis',proposal=reduced)])
                        pending[small_item['chart_id']]=dict(small_item,chart=small)
        by={}
        for item in pending.values():by.setdefault(item['proposal']['modulus'],[]).append(item)
        nodes=[item for values in by.values()for item in sorted(values,key=score)[:4]]
    report['proposals']=list(pool.values());atomic_json(output,report)
    queues={m:[]for m in(2048,1024,79,73,71,67,53,49,41)}
    for item in pool.values():queues[item['proposal']['modulus']].append(item)
    for values in queues.values():values.sort(key=score)
    ordered=[]
    for i in range(max(map(len,queues.values()),default=0)):ordered.extend(v[i]for v in queues.values()if i<len(v))
    print('SIGNED_COUNT_PROPOSALS',len(ordered),{m:len(v)for m,v in queues.items()},flush=True)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        polished={}
        for item in ordered:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(item['proposal']);chart.update(arithmetic_coordinate_lineage=item['lineage'],
                arithmetic_coordinate_seed_id=item['seed_id'],arithmetic_coordinate_lineage_source=output.relative_to(ROOT).as_posix())
            result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],result=result);report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];m=point['modulus'];remaining=deadline-time.monotonic()
                if remaining>=5 and polished.get(m,0)<2:
                    refined=polish(point,env,seconds=min(10,remaining));row['polish']=refined;point=refined['candidate'];polished[m]=polished.get(m,0)+1
                point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
                if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
                    path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=point['variables'],
                        fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),independent_admission_STILL_required=True));best[m]=point
            if len(report['records'])%8==0 or result['candidate']is not None:atomic_json(output,report)
            print('SIGNED_COUNT_LP',chart['modulus'],chart['variables'],result['status'],metrics(best[chart['modulus']])['maxQ'],flush=True)
    report.update(status='signed_count_private_gains_NEED_admission'if report['verified_candidates']else
        'signed_count_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_final_charts=len(ordered),tested_final_charts=len(report['records']),
        all_declared_final_charts_tested=len(ordered)==len(report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
