"""Mandatory-witness LP filters and soft ANY coefficient-aware construction."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.inverse_witness_groups import census
from compiler.mandatory_witness_relaxation import solve_chart as mandatory
from compiler.soft_witness_coefficient_search import search
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable witness-aware experiment required')
    base=ROOT/'research_results/compact_campaign_20261001'
    source=base/'round2450/collective.json';collective=json.loads(source.read_bytes())
    count_path=base/'round2454/witnesses.json';counts=json.loads(count_path.read_bytes())
    if counts['source_collective_sha256']!=sha(source)or counts['source_catalog_sha256']!=EXPECTED:
        raise ValueError('source-bound full native witness census required')
    proposals=collective['proposals'];proofs={r['chart_id']:r['result']['exact_farkas']for r in collective['records']if r['result'].get('exact_farkas')}
    started=time.monotonic();deadline=started+255
    report=dict(status='witness_aware_inverse_search_running',source_catalog_sha256=EXPECTED,
        source_collective_sha256=sha(source),source_witness_census_sha256=sha(count_path),
        mandatory_records=[],soft_records=[],verified_candidates=[],catalog_mutated=False,
        scope='MandatorysingletonzerosONLYmayexcludeALLtransversalswithEXACTproof. '
              'SoftT+lambda*witnessenergydescentforcesNOoptionalzerosandNEVERexcludes. '
              'Allpositiveintegernative/scalarcubesrequired;nohardQcap.')
    unique=[r for r in counts['records']if r['kind']=='collective'and r['duplicate_ANY_partition_of']is None]
    candidates=sorted([r for r in unique if r['modulus']==1024 and r['census']['singleton_unit_groups']],
        key=lambda r:(-r['census']['singleton_unit_groups'],r['census']['log2_possible_sections'],r['chart_id']))
    excluded=set()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        # Small exact arithmetic control, with one optional and one singleton
        # witness group. The optimizer must recover a genuine whole-cube leaf.
        toy=dict(modulus=3,target=1,variables=2,auxiliary_bits=0,left_offset=0,right_offset=0,
            left_weights=[1,1],right_weights=[1,1],mapped_source_zero_words=[2,3])
        control=search(toy,env,seconds=5)
        if control['candidate']is None or metrics(control['candidate'])['maxQ']>1:
            raise ValueError('optional-witness scalar/native constructive control failed')
        audit(control['candidate']);report['optional_witness_control']=control
        mandatory_deadline=min(deadline,time.monotonic()+35)
        for row in candidates:
            remaining=mandatory_deadline-time.monotonic()
            if remaining<.25:break
            chart=canonical_medium_chart(proposals[row['source_index']])
            result=mandatory(chart,env,seconds=min(2,remaining),seed_proof=proofs.get(row['chart_id']))
            record=dict(chart_id=row['chart_id'],source_index=row['source_index'],result=result)
            report['mandatory_records'].append(record)
            if result['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':excluded.add(row['chart_id'])
            if len(report['mandatory_records'])%8==0:atomic_json(output,report)
            print('MANDATORY_ANY',chart['modulus'],len(result['care_words']),result['status'],flush=True)
        primary=compile_shared_inverse_leaf(59)
        source61=json.loads((base/'round2436/minimax.json').read_bytes())['best_private_by_modulus']['61']
        private61=json.loads((ROOT/source61['path']).read_bytes())
        if inverse_leaf_fingerprint(private61)!=source61['fingerprint']:raise ValueError('verified private61 incumbent changed')
        audit(private61)
        portfolio=[dict(name='published59_alternate_witness_coefficients',chart=primary,incumbent=primary,seconds=45),
                   dict(name='verified61_alternate_witness_coefficients',chart=private61,incumbent=private61,seconds=45)]
        dyadic=sorted([r for r in unique if r['modulus']==1024 and r['chart_id']not in excluded],
            key=lambda r:(r['census']['log2_possible_sections'],r['chart_id']))
        # Compare a high-mandatory unresolved chart with a genuinely flexible
        # one, not two complement/unit-name copies of the same partition.
        selected=[]
        if dyadic:selected.append(dyadic[0])
        free=[r for r in dyadic if not r['census']['singleton_unit_groups']]
        if free and free[0]not in selected:selected.append(free[0])
        for row in selected:
            portfolio.append(dict(name='collective1024_14port_ANY',chart=canonical_medium_chart(proposals[row['source_index']]),
                incumbent=None,seconds=30,source_index=row['source_index']))
        prime=sorted([r for r in unique if r['modulus']==59 and r['variables']==16],
            key=lambda r:(r['census']['log2_possible_sections'],r['chart_id']))
        if prime:
            row=prime[0];portfolio.append(dict(name='collective59_16port_ANY',chart=canonical_medium_chart(proposals[row['source_index']]),
                incumbent=None,seconds=30,source_index=row['source_index']))
        for item in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<5:break
            result=search(item['chart'],env,seconds=min(item['seconds'],remaining),incumbent=item['incumbent'],seed=2456+len(report['soft_records']))
            record=dict(name=item['name'],modulus=item['chart']['modulus'],variables=item['chart']['variables'],
                source_index=item.get('source_index'),result=result);report['soft_records'].append(record)
            if result['strict_improvement']:
                point=result['candidate'];point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
                path=output.parent/f'private{point["modulus"]}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=point['modulus'],
                    variables=point['variables'],fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('SOFT_ANY',item['name'],result['best_covered_unit_groups'],result['unit_groups'],result['strict_improvement'],flush=True)
    report.update(status='witness_aware_private_gains_NEED_admission'if report['verified_candidates']else
        'witness_aware_finite_probe_complete_no_verified_gain',seconds=time.monotonic()-started,
        unique_decoders_ANY_excluded=len(excluded),all_mandatory_cases_tested=len(report['mandatory_records'])==len(candidates))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
