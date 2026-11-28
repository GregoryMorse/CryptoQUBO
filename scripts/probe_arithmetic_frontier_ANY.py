"""Screen compact arithmetic charts using mandatory zeros, then exact ANY.

Deduplicate the actual partition of all valid native assignments, not just
the preferred zero section. Only singleton groups force zeros. All learned
Farkas cuts receive independent scalar replay, and every positive receives
two complete native-cube audits before it is reported as a private gain.
"""
from pathlib import Path
import argparse
import copy
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.inverse_witness_groups import census
from compiler.mandatory_witness_relaxation import solve_chart as mandatory
from compiler.lazy_any_chart import solve_chart as any_chart
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_mandatory_ANY_exclusions import scalar_groups,audit_exclusion
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.search_dyadic_sat_lp_any import selection_cnf,verify_rup_proof
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,inverse_leaf_fingerprint,
    shared_leaf_rank,metrics)
from scripts.preserve_real_coordinate_lowQ_option import disjoint_point

SOURCES=('round2472/beams.json','round2474/basis.json','round2476/counts.json','round2482/refinement.json')
TARGETS=(49,53,67,71,73,79)


def select_any(rows,maximum=8):
    """One candidate per modulus first; no prime is starved by 49's pool."""
    queues={m:[]for m in TARGETS}
    for row in rows:
        if row.get('mandatory_result',{}).get('status')=='ANY_decoder_excluded_by_mandatory_zero_conflict':continue
        if row.get('previous_exact_ANY_exclusion'):continue
        if row['valid_native_words']>4096:continue
        queues[row['modulus']].append(row)
    for q in queues.values():
        q.sort(key=lambda r:(r['variables'],r['singleton_unit_groups']/r['unit_groups'],r['valid_native_words'],r['partition_key']))
    ordered=[]
    for i in range(max(map(len,queues.values()),default=0)):
        ordered.extend(q[i]for q in queues.values()if i<len(q))
    return ordered[:maximum]


def independent_groups(chart,groups):
    scalar=scalar_groups(chart)
    if scalar['groups']!=groups['groups']or scalar['exact_partition_key']!=groups['exact_partition_key']:
        raise ValueError('independent scalar/vector entire-native partitions disagree')
    return scalar


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh bounded arithmetic ANY screening required')
    base=ROOT/'research_results/compact_campaign_20261001';cache=load_modular_cache()
    best={m:disjoint_point(m,cache[m,1,False])for m in TARGETS}
    for p in json.loads(SHARED_CATALOG.read_bytes())['entries']:
        if p['modulus']in best:best[p['modulus']]=p
    previous=json.loads((base/'round2458/ANY.json').read_bytes())
    exclusions={r['result']['group_census']['exact_partition_key']for r in previous['mandatory_records']
                if r['result']['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict'}
    started=time.monotonic();deadline=started+250;inventory={};report=dict(
        status='arithmetic_ANY_frontier_running',source_catalog_sha256=EXPECTED,
        sources={name:sha(base/name)for name in SOURCES},raw_proposals=0,inventory=[],selected_ANY_partitions=[],
        ANY_records=[],verified_candidates=[],catalog_mutated=False,
        scope='Finitepreviouslyfixed-section-rejectedarithmeticcharts;complete-nativeANYselection. '
              'NoSidoncondition,nocoefficientcap. MandatoryexclusionsareALLtransversalsforTHISdecoderONLY.')
    proof_by_chart={}
    for name in SOURCES:
        d=json.loads((base/name).read_bytes());records=d.get('records',d.get('retirement_records',[]))
        proofs={r['chart_id']:r['result'].get('exact_farkas')for r in records}
        for index,item in enumerate(d['proposals']):
            p=item['proposal'];m=p['modulus']
            if m not in TARGETS or p['proposed_variables']>=best[m]['variables']:continue
            report['raw_proposals']+=1;chart=canonical_medium_chart(p);key=chart_key(chart)
            group=census(chart);partition=group['exact_partition_key']
            if partition in inventory:
                inventory[partition]['equivalent_source_count']+=1;continue
            row=dict(modulus=m,variables=chart['variables'],chart=chart,chart_id=key,partition_key=partition,
                source=name,source_index=index,source_item=item,unit_groups=group['unit_groups'],
                singleton_unit_groups=group['singleton_unit_groups'],valid_native_words=group['valid_native_words'],
                group_size_histogram=group['group_size_histogram'],equivalent_source_count=1,
                previous_exact_ANY_exclusion=partition in exclusions)
            inventory[partition]=row;proof_by_chart[partition]=proofs.get(item['chart_id'])
    rows=sorted(inventory.values(),key=lambda r:(r['variables'],-r['singleton_unit_groups']/r['unit_groups'],r['modulus'],r['partition_key']))
    report['inventory']=rows;atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for row in rows:
            if deadline-time.monotonic()<125:break
            if row['previous_exact_ANY_exclusion']:continue
            result=mandatory(row['chart'],env,seconds=1,seed_proof=proof_by_chart[row['partition_key']])
            row['mandatory_result']=result
            if result['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
                row['independent_scalar_ANY_exclusion']=audit_exclusion(row['chart'],result)
            atomic_json(output,report)
        selected=select_any(rows)
        report['selected_ANY_partitions']=[r['partition_key']for r in selected]
        print('ARITHMETIC_ANY_INVENTORY',report['raw_proposals'],len(rows),len(selected),flush=True)
        for row in selected:
            remaining=deadline-time.monotonic()
            if remaining<1:break
            chart=copy.deepcopy(row['chart']);item=row['source_item']
            chart.update(arithmetic_coordinate_lineage=item.get('lineage',[dict(proposal=item['proposal'])]),
                arithmetic_coordinate_seed_id=item['seed_id'],arithmetic_ANY_provenance=dict(
                    source=row['source'],index=row['source_index'],source_sha256=report['sources'][row['source']]))
            groups=census(chart);scalar=independent_groups(chart,groups)
            proofs=[proof_by_chart[row['partition_key']]]if proof_by_chart[row['partition_key']]is not None else []
            result=any_chart(chart,env,seconds=min(15,remaining),seed_proofs=proofs,exact_vertex=True,
                             active_row_limit=16384,max_iterations=256)
            record=dict(partition_key=row['partition_key'],modulus=row['modulus'],variables=row['variables'],result=result,
                independent_scalar_assignments=scalar['assignments'],scalar_conflict_audits=[
                    scalar_conflict(dict(chart=chart,care_words=cut['proof']['zero_rows'],exact_farkas=cut['proof']))
                    for cut in result['learned_conflicts']])
            report['ANY_records'].append(record)
            if result['status']=='THIS_fixed_decoder_chart_ANY_exactly_infeasible':
                variables,clauses=selection_cnf(scalar['groups'])
                cuts=[sorted(-variables[w]for w in cut['proof']['zero_rows'])for cut in result['learned_conflicts']]
                if cuts!=[cut['clause']for cut in result['learned_conflicts']]:raise ValueError('scalar master variable binding changed')
                record['independent_scalar_RUP']=verify_rup_proof([*clauses,*cuts],result['proof_lines'])
            point=result['candidate']
            if point is not None:
                point['verification'],point['independent_scalar_audit']=audit(point)
                if deadline-time.monotonic()>8:
                    polished=polish(point,env,seconds=7);record['post_feasibility_polish']=polished;point=polished['candidate']
                point['verification'],point['independent_scalar_audit']=audit(point)
                point.update(ancestral_zero_chart_NOT_required=True,source_polynomial_restriction_claimed=False)
                m=point['modulus']
                if shared_leaf_rank(point)<shared_leaf_rank(best[m]):
                    path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=m,
                        variables=point['variables'],metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),
                        independent_admission_STILL_required=True));best[m]=point
            atomic_json(output,report)
            print('ARITHMETIC_ANY_CHART',row['modulus'],row['variables'],result['status'],result['iterations_completed'],flush=True)
    report.update(status='arithmetic_ANY_private_gains_NEED_admission'if report['verified_candidates']else
        'arithmetic_ANY_finite_screen_complete',seconds=time.monotonic()-started,
        unique_native_partitions=len(rows),mandatory_tested=sum('mandatory_result'in r for r in rows),
        mandatory_ANY_exclusions=sum('independent_scalar_ANY_exclusion'in r for r in rows),
        tested_ANY_partitions=len(report['ANY_records']),all_selected_ANY_tested=len(report['ANY_records'])==len(selected))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
