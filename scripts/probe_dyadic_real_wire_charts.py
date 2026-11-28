"""Finite complete-affine-wire/numerator probes on verified small dyadic leaves."""
from pathlib import Path
import argparse
import json
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.rational_boolean_coordinates import enumerate_forms,project_numerator
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.admit_real_coordinate_gains import audit
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh bounded dyadic probe destination required')
    started=time.monotonic();deadline=started+160
    report=dict(status='dyadic_numerator_wire_censuses_running',source_catalog_sha256=EXPECTED,
        parents=[],proposals=[],records=[],verified_candidates=[],catalog_mutated=False,
        denominator_inversion_required=False,uniform_recurrence_proved=False,
        scope='ALLreal-affineBooleanwirecensusonFOURverified7/9/12/15portdyadicparents. '
              'Unitnumeratorpivots,nonunitdenominatorsallowed;fixedmappedzeroLPfeasibilityfirst. '
              'NegativeONLYthesectionsactuallytested;allpositiveintegercubesindependentlyaudited.')
    proposals={}
    for modulus in(128,256,512,1024):
        parent=compile_shared_inverse_leaf(modulus);vector,scalar=audit(parent);words=vector['all_zero_words'];n=parent['variables']
        B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        census=enumerate_forms(B);row=dict(modulus=modulus,fingerprint=inverse_leaf_fingerprint(parent),
            native_assignments=1<<n,scalar_assignments=scalar['assignments'],census=census,nonunit_denominator_forms=0,
            proposals_before_dedup=0,proposals_using_nonunit_denominator=0)
        for form in census['forms']:
            nonunit=math.gcd(form['denominator'],modulus)!=1
            row['nonunit_denominator_forms']+=nonunit
            for p in project_numerator(parent,words,form):
                chart=canonical_medium_chart(p);identity=chart_key(chart)
                row['proposals_before_dedup']+=1;row['proposals_using_nonunit_denominator']+=nonunit
                if identity not in proposals:proposals[identity]=p
        report['parents'].append(row);report['proposals']=list(proposals.values());atomic_json(output,report)
        print('DYADIC_NUMERATOR_CENSUS',modulus,len(census['forms']),row['nonunit_denominator_forms'],row['proposals_before_dedup'],flush=True)
    portfolio=sorted(proposals.items(),key=lambda kv:(kv[1]['modulus'],kv[1]['proposed_variables'],kv[0]))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for identity,p in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(p);result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=identity,modulus=chart['modulus'],variables=chart['variables'],
                nonunit_denominator=not p['denominator_is_unit'],result=result);report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];remaining=deadline-time.monotonic()
                if remaining>=5:
                    refined=polish(point,env,seconds=min(20,remaining));row['polish']=refined;point=refined['candidate']
                vector,scalar=audit(point);point.update(verification=vector,independent_scalar_audit=scalar,metrics=metrics(point))
                path=output.parent/f'private{point["modulus"]}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=point['modulus'],
                    variables=point['variables'],fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('DYADIC_NUMERATOR_LP',chart['modulus'],chart['variables'],result['status'],flush=True)
    report.update(status='dyadic_numerator_private_gains_NEED_admission'if report['verified_candidates']else
        'dyadic_numerator_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_unique_charts=len(portfolio),tested_charts=len(report['records']),
        all_declared_charts_tested=len(report['records'])==len(portfolio))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
