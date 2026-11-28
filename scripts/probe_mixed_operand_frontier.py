"""Fresh small inverse charts from whole-operand mixing, not inherited states."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.mixed_operand_radix_chart import construct
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_any_chart import solve_chart as any_chart
from compiler.mandatory_witness_relaxation import solve_chart as mandatory
from compiler.lazy_coefficient_polish import polish
from compiler.inverse_witness_groups import census
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion,scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.preserve_real_coordinate_lowQ_option import disjoint_point
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,SHARED_MAXQ2_CATALOG,metrics,shared_leaf_rank,inverse_leaf_fingerprint

TARGETS=(23,29,31,41,43,47,53,59,61,67,71,73,79)


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh whole-operand coordinate experiment required')
    cache=load_modular_cache();best={m:disjoint_point(m,cache[m,1,False])for m in TARGETS}
    published=json.loads(SHARED_CATALOG.read_bytes())
    for p in published['entries']:
        if p['modulus']in best:best[p['modulus']]=p
    cap_options={m:[best[m]]for m in TARGETS}
    for p in [*published.get('coefficient_frontier_variants',[]),
              *json.loads(SHARED_MAXQ2_CATALOG.read_bytes())['entries']]:
        if p['modulus']in cap_options:cap_options[p['modulus']].append(p)
    pool={};report=dict(status='mixed_operand_frontier_running',source_catalog_sha256=EXPECTED,
        proposals=[],records=[],ANY_records=[],verified_candidates=[],catalog_mutated=False,
        scope='Whole2x2invertibleoperandmixing,boundedcompletebinary-sizedradices,optionalsharedextradigit. '
              'NOoldparentstates,Qcap,orenergyinheritance. Fixedsectionsfirst,mandatory/ANYnext;finitefamilyONLY.')
    # A tiny fixed family, including sum/difference and triangular charts.
    matrices=[((1,0),(0,1)),((1,1),(1,-1)),((1,2),(0,1)),((1,0),(2,1)),
              ((1,2),(2,1)),((1,-2),(2,1)),((1,1),(2,1)),((1,2),(1,1))]
    for m in TARGETS:
        for g,h in matrices:
            for offset in((0,0),(1,1)):
                p=construct(m,g,h,offset);chart=canonical_medium_chart(p);key=chart_key(chart)
                pool.setdefault(key,dict(proposal=p,chart=chart,chart_id=key))
        for extra in((1,1),(1,-1),(1,2),(2,1),(1,0),(0,1)):
            p=construct(m,(1,0),(0,1),extra_column=extra);chart=canonical_medium_chart(p);key=chart_key(chart)
            pool.setdefault(key,dict(proposal=p,chart=chart,chart_id=key))
    report['proposals']=list(pool.values());queues={m:[]for m in TARGETS}
    for item in pool.values():queues[item['chart']['modulus']].append(item)
    for q in queues.values():q.sort(key=lambda i:(i['chart']['variables'],i['chart_id']))
    ordered=[]
    for i in range(max(map(len,queues.values()))):ordered.extend(q[i]for q in queues.values()if i<len(q))
    started=time.monotonic();deadline=started+260;atomic_json(output,report)
    def retain(point,kind):
        point['verification'],point['independent_scalar_audit']=audit(point);m=point['modulus']
        eligible=[p for p in cap_options[m]if metrics(p)['maxQ']<=metrics(point)['maxQ']]
        if not eligible or shared_leaf_rank(point)<shared_leaf_rank(min(eligible,key=shared_leaf_rank)):
            path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                kind=kind,primary_variable_first_gain=shared_leaf_rank(point)<shared_leaf_rank(best[m]),
                independent_admission_STILL_required=True));cap_options[m].append(point)
            if shared_leaf_rank(point)<shared_leaf_rank(best[m]):best[m]=point
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in ordered:
            if deadline-time.monotonic()<100:break
            chart=item['chart'];result=solve_chart(chart,env,seconds=.8,exact_vertex=True,active_row_limit=16384)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],result=result)
            report['records'].append(row)
            if result['candidate']is not None:
                refined=polish(result['candidate'],env,seconds=6);row['polish']=refined;retain(refined['candidate'],'fixed')
            else:
                relaxed=mandatory(chart,env,seconds=.3,seed_proof=result.get('exact_farkas'));row['mandatory_result']=relaxed
                if relaxed['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
                    row['independent_scalar_ANY_exclusion']=audit_exclusion(chart,relaxed)
            if len(report['records'])%16==0 or result['candidate']is not None:atomic_json(output,report)
        selected=[]
        for m in TARGETS:
            live=[r for r in report['records']if r['modulus']==m and r['result']['candidate']is None
                  and'independent_scalar_ANY_exclusion'not in r]
            live.sort(key=lambda r:(-r['variables'],r['mandatory_result']['group_census']['singleton_unit_groups'],r['chart_id']))
            selected.extend(live[:1])
        for row in selected:
            remaining=deadline-time.monotonic()
            if remaining<1:break
            chart=row['result']['chart'];groups=census(chart);scalar=scalar_groups(chart)
            if groups['groups']!=scalar['groups']:raise ValueError('mixed chart scalar/native groups disagree')
            if groups['valid_native_words']>4096:continue
            proof=row['result'].get('exact_farkas');proofs=[proof]if proof is not None else []
            result=any_chart(chart,env,seconds=min(6,remaining),seed_proofs=proofs,exact_vertex=True,
                active_row_limit=16384,max_iterations=256)
            record=dict(chart_id=row['chart_id'],modulus=row['modulus'],variables=row['variables'],result=result,
                scalar_conflict_audits=[scalar_conflict(dict(chart=chart,care_words=c['proof']['zero_rows'],exact_farkas=c['proof']))
                                       for c in result['learned_conflicts']])
            report['ANY_records'].append(record)
            if result['candidate']is not None:retain(result['candidate'],'ANY')
            atomic_json(output,report);print('MIXED_OPERAND_ANY',row['modulus'],row['variables'],result['status'],flush=True)
    report.update(status='mixed_operand_private_gains_NEED_admission'if report['verified_candidates']else
        'mixed_operand_finite_family_no_verified_gain',seconds=time.monotonic()-started,
        declared_charts=len(ordered),tested_charts=len(report['records']),all_declared_charts_tested=len(ordered)==len(report['records']),
        exact_mandatory_ANY_exclusions=sum('independent_scalar_ANY_exclusion'in r for r in report['records']))
    validate_current_catalog();atomic_json(output,report)
    print('MIXED_OPERAND_DONE',len(report['records']),len(ordered),len(report['verified_candidates']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
