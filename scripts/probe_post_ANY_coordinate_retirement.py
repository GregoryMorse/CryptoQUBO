"""Recompute Boolean coordinate opportunities after a successful ANY-section move."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.rational_boolean_coordinates import enumerate_forms,project_numerator
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.witness_orbit_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.admit_witness_orbit_gains import require_current_zero_section
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh post-ANY coordinate census required')
    started=time.monotonic();deadline=started+160;proposals={}
    report=dict(status='post_ANY_complete_Boolean_coordinate_censuses_running',source_catalog_sha256=EXPECTED,
        parents=[],proposals=[],records=[],verified_candidates=[],catalog_mutated=False,
        scope='Newpublished59/61zerocharts. CompareFULLzero graph withCURRENTone-per-unitsection; '
              'unneededextra zeros neednotconstrainarithmeticcoordinateproposals. '
              'Eachselectedcareisexactsourcezeroandcompleteunitcoverage. Newquadraticseparatorsstillrequired.')
    for m in(59,61):
        parent=compile_shared_inverse_leaf(m);vector,scalar=audit(parent);require_current_zero_section(parent)
        seen=set()
        for kind,words in(('all_current_native_zeros',vector['all_zero_words']),
                          ('selected_current_complete_unit_section',parent['separator_required_zero_words_before_final_complement'])):
            words=sorted(words)
            if tuple(words)in seen:continue
            seen.add(tuple(words))
            if not set(words)<=set(vector['all_zero_words']):raise ValueError('care selection contains a nonzero source point')
            test=dict(parent,separator_required_zero_words_before_final_complement=words);require_current_zero_section(test)
            B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(parent['variables'],dtype=np.uint64))&1).astype(np.int64)
            census=enumerate_forms(B);count=0
            for form in census['forms']:
                for proposal in project_numerator(parent,words,form):
                    proposal.update(source_care_kind=kind,source_care_words=words,
                        source_care_is_verified_zero_complete_unit_section=True)
                    chart=canonical_medium_chart(proposal);identity=chart_key(chart)
                    if identity not in proposals:proposals[identity]=proposal;count+=1
            report['parents'].append(dict(modulus=m,source_fingerprint=inverse_leaf_fingerprint(parent),care_kind=kind,
                care_rows=len(words),census=census,new_unique_proposals=count,full_native_assignments=1<<parent['variables'],
                independent_scalar_assignments=scalar['assignments']))
            report['proposals']=list(proposals.values());atomic_json(output,report)
            print('POST_ANY_CENSUS',m,kind,len(words),len(census['forms']),count,flush=True)
    portfolio=sorted(proposals.items(),key=lambda kv:(kv[1]['proposed_variables'],kv[1]['modulus'],kv[0]))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for identity,proposal in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(proposal);result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=identity,modulus=chart['modulus'],variables=chart['variables'],result=result);report['records'].append(row)
            if result['candidate']is not None:
                point=result['candidate'];remaining=deadline-time.monotonic()
                if remaining>=5:
                    refined=polish(point,env,seconds=min(12,remaining));row['polish']=refined;point=refined['candidate']
                point['verification'],point['independent_scalar_audit']=audit(point);point['metrics']=metrics(point)
                path=output.parent/f'private{point["modulus"]}_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=point['modulus'],
                    variables=point['variables'],fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
                    independent_admission_STILL_required=True))
            if len(report['records'])%8==0 or result['candidate']is not None:atomic_json(output,report)
            print('POST_ANY_COORDINATE',chart['modulus'],chart['variables'],result['status'],flush=True)
    report.update(status='post_ANY_coordinate_private_gains_NEED_admission'if report['verified_candidates']else
        'post_ANY_coordinate_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_unique_charts=len(portfolio),tested_charts=len(report['records']),
        all_declared_charts_tested=len(portfolio)==len(report['records']))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
