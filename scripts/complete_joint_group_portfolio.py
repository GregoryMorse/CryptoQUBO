"""Finish the finite179-chart two-port group portfolio, reusing prior proofs."""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_any_chart import solve_chart as any_chart
from compiler.mandatory_witness_relaxation import solve_chart as mandatory
from compiler.inverse_witness_groups import census
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion,scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh finite group completion required')
    source=ROOT/'research_results/compact_campaign_20261001/round2494/groups.json';saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or not saved['all_selected_charts_tested']:
        raise ValueError('completed same-epoch finite group source required')
    parents={m:compile_shared_inverse_leaf(m)for m in(512,1024,2048)};best=copy.deepcopy(parents)
    old={r['chart_id']:r['result']for r in saved['records']};started=time.monotonic();deadline=started+260
    report=dict(status='joint_group_complete_portfolio_running',source_catalog_sha256=EXPECTED,source_sha256=sha(source),
        records=[],ANY_records=[],verified_candidates=[],catalog_mutated=False,
        scope='ALL179declaredsmalljoint-groupcharts;prior36fixedproofsreused. '
              'MandatorysingletonrelaxationcanexcludeALLtransversals;otherfailuresonlyfixedsections.')
    def retain(point,kind):
        point['verification'],point['independent_scalar_audit']=audit(point);m=point['modulus']
        if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
            path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
            report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                kind=kind,independent_admission_STILL_required=True));best[m]=point
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in saved['proposals']:
            if deadline-time.monotonic()<70:break
            chart=canonical_medium_chart(item['proposal']);key=chart_key(chart)
            if key!=item['chart_id']:raise ValueError('archived group projection canonicalization changed')
            chart['group_coordinate_native_parent_fingerprint']=item['parent_fingerprint']
            fixed=old.get(key)
            if fixed is None:fixed=solve_chart(chart,env,seconds=1.5,exact_vertex=True,active_row_limit=16384)
            row=dict(chart_id=key,modulus=chart['modulus'],variables=chart['variables'],chart=chart,
                fixed_result=fixed,reused_fixed_proof=key in old)
            report['records'].append(row)
            if fixed.get('exact_farkas')is not None:
                row['independent_fixed_conflict']=scalar_conflict(fixed)
            if fixed['candidate']is not None:retain(fixed['candidate'],'fixed')
            relaxed=mandatory(chart,env,seconds=.5,seed_proof=fixed.get('exact_farkas'));row['mandatory_result']=relaxed
            if relaxed['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
                row['independent_scalar_ANY_exclusion']=audit_exclusion(chart,relaxed)
            if len(report['records'])%12==0:atomic_json(output,report)
        queues={m:[]for m in parents}
        for row in report['records']:
            if 'independent_scalar_ANY_exclusion'in row or row['fixed_result']['candidate']is not None:continue
            if row['mandatory_result']['group_census']['valid_native_words']<=4096:queues[row['modulus']].append(row)
        selected=[]
        for q in queues.values():
            q.sort(key=lambda r:(-r['variables'],r['mandatory_result']['group_census']['singleton_unit_groups'],r['chart_id']))
            selected.extend(q[:3])
        report['selected_ANY_charts']=[r['chart_id']for r in selected]
        print('COMPLETE_GROUP_SCREEN',len(report['records']),len(saved['proposals']),
              sum('independent_scalar_ANY_exclusion'in r for r in report['records']),len(selected),flush=True)
        for row in selected:
            remaining=deadline-time.monotonic()
            if remaining<1:break
            chart=row['chart'];groups=census(chart);scalar=scalar_groups(chart)
            if groups['groups']!=scalar['groups']:raise ValueError('entire-native scalar/vector groups disagree')
            proof=row['fixed_result'].get('exact_farkas');proofs=[proof]if proof is not None else []
            result=any_chart(chart,env,seconds=min(8,remaining),seed_proofs=proofs,exact_vertex=True,
                active_row_limit=16384,max_iterations=256)
            record=dict(chart_id=row['chart_id'],modulus=row['modulus'],variables=row['variables'],result=result,
                scalar_conflict_audits=[scalar_conflict(dict(chart=chart,care_words=c['proof']['zero_rows'],exact_farkas=c['proof']))
                                       for c in result['learned_conflicts']])
            report['ANY_records'].append(record)
            if result['candidate']is not None:
                point=result['candidate']
                if deadline-time.monotonic()>8:
                    refined=polish(point,env,seconds=7);record['polish']=refined;point=refined['candidate']
                retain(point,'ANY')
            atomic_json(output,report)
            print('COMPLETE_GROUP_ANY',row['modulus'],row['variables'],result['status'],flush=True)
    report.update(status='complete_joint_group_private_gains_NEED_admission'if report['verified_candidates']else
        'joint_group_finite_portfolio_completed',seconds=time.monotonic()-started,declared_charts=len(saved['proposals']),
        tested_charts=len(report['records']),all_declared_charts_tested=len(saved['proposals'])==len(report['records']),
        exact_mandatory_ANY_exclusions=sum('independent_scalar_ANY_exclusion'in r for r in report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
