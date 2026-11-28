"""Global two-enrichment screen with source-derived exact rank warm starts."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.probe_subspace_pair_count_master import materialize
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.odd_count_characteristic import prepare as characteristic,verify_class
from compiler.count_class_wing_geometry import prepare as classes
from compiler.count_wing_rank_factor import prepare as tensor,matrix_factors,greedy_point,solve as rank_solve
from compiler.count_enrichment_spaces import pairs,transport
from compiler.characteristic_majority_bank import finite_cover
from compiler.fixed_pair_count_geometry import solve as count_solve,solve_four_pairs
from compiler.one_new_count_geometry import _geometry
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.two_count_clique_linearization import clique,pair_rows
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<9
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact transport/eight-output controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    q=characteristic(g['q'],g['n'],g['old'],g['wanted'],directions);character=verify_class(q,1092)
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2384/enriched_rank.json'
    prior=json.loads(prior_path.read_bytes())
    if prior['source_fingerprint']!=CURRENT_FP or prior['source_catalog_sha256']!=EXPECTED:
        raise ValueError('one-enrichment source-bound parent tree changed')
    parents={r['direction']:r['relaxed_point'] for r in prior['enriched_spaces']}
    portfolio=pairs(q['U'],list(parents))
    if len(parents)!=35 or len(portfolio)!=591:raise ValueError('expected35parents/591canonicalpairs')
    report=dict(status='two_enrichment_rank_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],one_enrichment_sha256=sha(prior_path),
        canonical_two_spaces=len(portfolio),raw_two_parent_pairs=595,space_screens=[],
        complete_finite_screen=False,deep_rank_cases=[],integer_cases=[],useful_candidate=None,catalog_mutated=False,
        scope='All591distincttwo-dimensionalextensionsspannedby35previoussource-guidedquotientdirections. '
              'ScreenusesEXACTtransportedmatrixpoints;rankupperboundsarenotminimaandnotintegercountleaves. '
              'Top24descent;top3rank3/4templates+realcountbanksandfullcarry/proofifpositive.')
    def context(row):
        basis=[*q['U'],*row['directions']]
        p=classes(g['q'],g['n'],g['old'],g['wanted'],basis,character);t=tensor(p)
        words=[transport(t,prior['original_relaxed_point']['wing_factors'])]
        words.extend(transport(t,parents[u]['wing_factors']) for u in row['directions'])
        return p,t,sorted(set(words))
    screened_started=time.monotonic()
    for i,row in enumerate(portfolio):
        if time.monotonic()-screened_started>110:break
        p,t,words=context(row)
        best=min(words,key=lambda w:len(matrix_factors(w,t['rows'],t['cols'])))
        result=dict(row,class_envelope_rank=p['envelope_rank'],mixed_image_rank=t['image_rank'],
            target_in_class_envelope=p['target_in_single_characteristic_envelope'],
            transported_rank_upper_bound=len(matrix_factors(best,t['rows'],t['cols'])),
            transported_seed_count=len(words),all_transports_exactly_replayed=True)
        report['space_screens'].append(result)
        if i%64==0:
            atomic_json(output,report)
            print('TWO_ENRICHMENT_SCREEN',i+1,len(portfolio),flush=True)
    else:report['complete_finite_screen']=True
    atomic_json(output,report)
    ordered=sorted(report['space_screens'],key=lambda r:(r['transported_rank_upper_bound'],-r['class_envelope_rank'],r['directions']))
    for row in ordered[:24]:
        if time.monotonic()-screened_started>150:break
        p,t,words=context(row);point=greedy_point(t,seed_words=words)
        if point['rank_upper_bound']>row['transported_rank_upper_bound']:
            raise ValueError('transported upper bound was lost during rank descent')
        report['deep_rank_cases'].append(dict(row,relaxed_point=point));atomic_json(output,report)
        print('TWO_ENRICHMENT_DESCENT',row['directions'],point['rank_upper_bound'],flush=True)
    selected=sorted(report['deep_rank_cases'],key=lambda r:(r['relaxed_point']['rank_upper_bound'],-r['class_envelope_rank'],r['directions']))[:3]
    package=ROOT/'tool_envs/cryptominisat_20261026';actual_started=time.monotonic()
    def save(point):
        child=materialize(state,c,point);path=output.parent/'private65536.json';atomic_json(path,child)
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
            fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
            fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for row in selected:
            if time.monotonic()-actual_started>130:break
            p,t,words=context(row);frame=BinarySpan(tuple(p['basis']));local=[]
            for axes in combinations(range(g['n']),3):
                mask=sum(1 << i for i in axes)
                if not frame.reduce(mask^character)[0]:
                    local.append(dict(mask=mask,form=[0]+[int(i in axes) for i in range(g['n'])],axes=list(axes)))
            bank=finite_cover(g['q'],g['n'],g['old'],g['wanted'],local)
            row['actual_characteristic_MAJs']=len(local);row['actual_bank_cover']=bank
            if bank.get('selected') is not None:
                fs=[*g['forms'],*[r['form'] for r in local]]
                save(dict(count_forms=[fs[i] for i in bank['selected']]))
                break
            unique={};rows=pair_rows(g['q'],g['n'])
            for f in [*g['forms'],*[r['form'] for r in local]]:
                mask=sum((v%2) << i for i,v in enumerate(f[1:]));label=clique(rows,mask)
                if label:unique.setdefault(label,f)
            if len(unique)>128:
                row['integer_bank_guard_NOT_exclusion']=len(unique);continue
            actual=None
            row['rank_searches']=[]
            for rank in (3,4):
                if time.monotonic()-actual_started>130:break
                if row['relaxed_point']['rank_upper_bound']<=rank:
                    result=dict(status='exact_transported_descent_rank_point',wing_factors=row['relaxed_point']['wing_factors'])
                else:result=rank_solve(t,rank,package=package,seconds=10)
                row['rank_searches'].append(dict(rank=rank,result=result));atomic_json(output,report)
                print('TWO_ENRICHMENT_RANK',row['directions'],rank,result['status'],flush=True)
                if result['wing_factors'] is None:continue
                diffs=[v['difference'] for v in result['wing_factors']]
                if not diffs or len(diffs)>4:continue
                if actual is None:
                    actual=_geometry(c['B'],c['carry'],list(unique.values()),0,new_outputs=8,
                        native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
                if len(diffs)==4:
                    fitted=solve_four_pairs(actual,c['problem'],diffs,package,seconds=12,range_oracle=oracle)
                else:
                    fitted=count_solve(actual,c['problem'],diffs,package,retained=8-2*len(diffs),seconds=12,range_oracle=oracle)
                report['integer_cases'].append(dict(directions=row['directions'],rank=rank,result=fitted))
                atomic_json(output,report)
                print('TWO_ENRICHMENT_REAL_COUNTS',row['directions'],rank,fitted['status'],len(fitted['attempts']),flush=True)
                if fitted['point'] is not None:save(fitted['point']);break
            if report['useful_candidate']:break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'two_enrichment_rank_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private two-enrichment probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
