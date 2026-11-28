"""Can a newly solved real-wire chart itself admit another port reduction?

Use complete Boolean affine readout censuses on five independently audited
17-port sources. This is a bounded, explicitly measured recursive test, not
a recurrence claim. Unbounded LP feasibility precedes integer recovery and
coefficient polish; every positive is audited over its entire native cube.
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.rational_boolean_coordinates import enumerate_forms,project
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.admit_real_coordinate_gains import audit
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable recursive-census destination required')
    source=ROOT/'research_results/compact_campaign_20261001/round2436/minimax.json'
    saved=json.loads(source.read_bytes())
    paths=[ROOT/r['path']for r in saved['verified_candidates']]
    paths.append(ROOT/'research_results/compact_campaign_20261001/round2434/private59_0.json')
    started=time.monotonic();deadline=started+220
    report=dict(status='recursive_real_wire_census_running',source_catalog_sha256=EXPECTED,
        source_candidate_report_sha256=sha(source),source_parents=[],censuses=[],proposals=[],records=[],
        verified_candidates=[],catalog_mutated=False,uniform_recurrence_proved=False,
        scope='Five17-portarithmeticandintegerQUBOparents;completeREAL-affineBooleanwirecensuses, '
              'thenfixedmappedsectionLP/integerseparators. NegativeONLYthesectionsactuallytested. '
              'Noquadraticenergyrestrictionassumed;allzeroauxpositivesnativeANDscalarcubeaudited.')
    proposals={};seen=set()
    for path in paths:
        point=json.loads(path.read_bytes());fp=inverse_leaf_fingerprint(point)
        if fp in seen:continue
        seen.add(fp)
        if point['variables']!=17 or point['modulus']not in(59,61)or point['auxiliary_bits']:
            raise ValueError('explicit five-parent17-port profile required')
        vector,scalar=audit(point);words=vector['all_zero_words']
        B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(17,dtype=np.uint64))&1).astype(np.int64)
        census=enumerate_forms(B)
        report['source_parents'].append(dict(path=path.relative_to(ROOT).as_posix(),sha256=sha(path),
            fingerprint=fp,modulus=point['modulus'],metrics=metrics(point),scalar_assignments=scalar['assignments']))
        record=dict(source_fingerprint=fp,modulus=point['modulus'],census=census,proposals_before_dedup=0)
        for form in census['forms']:
            for p in project(point,words,form):
                chart=canonical_medium_chart(p);identity=chart_key(chart)
                record['proposals_before_dedup']+=1
                if identity not in proposals:proposals[identity]=p
        report['censuses'].append(record)
        report['proposals']=list(proposals.values());atomic_json(output,report)
        print('RECURSIVE_WIRE_CENSUS',point['modulus'],len(census['forms']),record['proposals_before_dedup'],len(proposals),flush=True)
    portfolio=sorted(proposals.items(),key=lambda kv:(kv[1]['proposed_variables'],kv[1]['modulus'],kv[0]))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for identity,p in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(p)
            result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=identity,modulus=chart['modulus'],variables=chart['variables'],result=result)
            report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];remaining=deadline-time.monotonic()
                if remaining>=5:
                    refinement=polish(point,env,seconds=min(20,remaining));row['polish']=refinement;point=refinement['candidate']
                vector,scalar=audit(point);point.update(verification=vector,independent_scalar_audit=scalar,metrics=metrics(point))
                path=output.parent/f'private{point["modulus"]}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=point['modulus'],
                    variables=point['variables'],fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('RECURSIVE_WIRE_LP',chart['modulus'],chart['variables'],result['status'],flush=True)
    report.update(status='recursive_real_wire_private_gains_NEED_admission'if report['verified_candidates']else
        'recursive_real_wire_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_unique_charts=len(portfolio),tested_charts=len(report['records']),
        all_declared_charts_tested=len(report['records'])==len(portfolio))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    run(parser.parse_args().output.resolve())
