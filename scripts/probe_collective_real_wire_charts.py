"""Joint two-readout coordinate proposals beyond greedy one-wire retirement."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.rational_boolean_coordinates import enumerate_forms
from compiler.collective_boolean_coordinates import project_pair
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.lazy_coefficient_polish import polish
from scripts.admit_real_coordinate_gains import audit
from scripts.coordinate_refresh_source import EXPECTED,validate_current_catalog
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh immutable collective-readout experiment required')
    started=time.monotonic();deadline=started+200
    report=dict(status='collective_Boolean_numerator_census_running',source_catalog_sha256=EXPECTED,
        parents=[],proposals=[],records=[],verified_candidates=[],catalog_mutated=False,
        scope='TwoBooleanreadoutsjointlyreplace>=3olddecoderports,unit2x2numeratorpivots; '
              'noDinversion,noenergyrestrictionclaim. Completewirecensus,FINITEtimedpair/LPportfolio; '
              'negativeONLYtestedfixedsections,positivesindependentlyintegercubeaudited.')
    old={}
    for name in('round2444/recursive.json','round2446/dyadic.json'):
        data=json.loads((ROOT/'research_results/compact_campaign_20261001'/name).read_bytes())
        old.update({chart_key(canonical_medium_chart(p)):True for p in data['proposals']})
    proposals={}
    # Source59 has the exact fixed-face coefficient floor;1024 has no single-wire
    # reduction among its complete affine Boolean forms. Both need a joint move.
    for modulus in(1024,59):
        parent=compile_shared_inverse_leaf(modulus);vector,scalar=audit(parent);words=vector['all_zero_words'];n=parent['variables']
        B=((np.asarray(words,dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        census=enumerate_forms(B);forms=census['forms'];pairs=list(combinations(range(len(forms)),2))
        record=dict(modulus=modulus,source_fingerprint=inverse_leaf_fingerprint(parent),census=census,
            declared_pairs=len(pairs),tested_pairs=0,old_one_wire_charts_skipped=0,new_unique_charts=0)
        for i,j in pairs:
            if time.monotonic()>min(deadline-40,started+65):break
            record['tested_pairs']+=1
            for p in project_pair(parent,words,forms[i],forms[j]):
                chart=canonical_medium_chart(p);identity=chart_key(chart)
                if identity in old:record['old_one_wire_charts_skipped']+=1;continue
                if identity not in proposals:proposals[identity]=p;record['new_unique_charts']+=1
        record['all_declared_pairs_tested']=record['tested_pairs']==len(pairs)
        report['parents'].append(record);report['proposals']=list(proposals.values());atomic_json(output,report)
        print('COLLECTIVE_WIRE_CENSUS',modulus,record['tested_pairs'],len(pairs),record['new_unique_charts'],flush=True)
    portfolio=sorted(proposals.items(),key=lambda kv:(kv[1]['modulus']!=1024,kv[1]['proposed_variables'],kv[0]))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for identity,p in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<.3:break
            chart=canonical_medium_chart(p);result=solve_chart(chart,env,seconds=min(3,remaining),exact_vertex=True)
            row=dict(chart_id=identity,modulus=chart['modulus'],variables=chart['variables'],result=result)
            report['records'].append(row)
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
            print('COLLECTIVE_WIRE_LP',chart['modulus'],chart['variables'],result['status'],flush=True)
    report.update(status='collective_wire_private_gains_NEED_admission'if report['verified_candidates']else
        'collective_wire_finite_sections_checked_no_verified_gain',seconds=time.monotonic()-started,
        declared_unique_charts=len(portfolio),tested_charts=len(report['records']),
        all_declared_charts_tested=len(report['records'])==len(portfolio))
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
