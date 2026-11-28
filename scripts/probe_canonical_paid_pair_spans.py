"""Canonical paired geometry with actual old-state costs, followed by ranges."""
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
from compiler.count_pair_span_lifting import prepare as lift_prepare,scout as lift_scout
from compiler.canonical_count_pair_geometry import solve as canonical
from compiler.fixed_pair_count_geometry import solve as count_solve,solve_four_pairs
from compiler.one_new_count_geometry import _geometry
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.two_count_clique_linearization import clique,pair_rows
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<7
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact basis-sum/canonical geometry controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    q=characteristic(g['q'],g['n'],g['old'],g['wanted'],directions);character=verify_class(q,1092)
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2386/two_enrichment.json'
    prior=json.loads(prior_path.read_bytes())
    if prior['source_catalog_sha256']!=EXPECTED or prior['source_fingerprint']!=CURRENT_FP:
        raise ValueError('source-bound previous paired-span points required')
    report=dict(status='canonical_paid_spans_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],previous_rank_points_sha256=sha(prior_path),
        exact_basis_sum_censuses=[],cases=[],useful_candidate=None,catalog_mutated=False,
        scope='ThreefiniteU13state-spaces. CanonicalRREFspans+aggregatevectorreplacearbitrarypair-basisgauge; '
              'NOunconstructedcharacteristicH. ALLactualoldcountoutputsarecharged;0..3rangeandtypedleafproofrequired.')
    spaces=[]
    for row in prior['deep_rank_cases']:
        if row.get('rank_searches'):
            spaces.append(row['directions'])
        for trial in row.get('rank_searches',[]):
            factors=trial['result'].get('wing_factors')
            if factors:
                census=lift_scout(lift_prepare(g['q'],g['n'],g['wanted'],[f['difference'] for f in factors]))
                report['exact_basis_sum_censuses'].append(dict(enrichments=row['directions'],rank=trial['rank'],result=census))
    if len(spaces)!=3:raise ValueError('three source-selected two-enrichment spaces required')
    atomic_json(output,report)
    print('ACTUAL_BASIS_SUMS',[(r['enrichments'],r['result']['feasible_sums']) for r in report['exact_basis_sum_censuses']],flush=True)
    package=ROOT/'tool_envs/cryptominisat_20261026';rows=pair_rows(g['q'],g['n'])
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for pair in spaces:
            basis=[*q['U'],*pair];frame=BinarySpan(tuple(basis));forms={}
            for f in g['forms']:
                mask=sum((v%2) << i for i,v in enumerate(f[1:]));forms.setdefault(clique(rows,mask),f)
            for axes in combinations(range(g['n']),3):
                mask=sum(1 << i for i in axes)
                if not frame.reduce(mask^character)[0]:
                    label=clique(rows,mask)
                    if label:forms.setdefault(label,[0]+[int(i in axes) for i in range(g['n'])])
            forms.pop(0,None)
            if len(forms)>128:raise ValueError('explicit known-count selector bank limit exceeded')
            actual=_geometry(c['B'],c['carry'],list(forms.values()),0,new_outputs=8,
                native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
            for rank,retained,zero in ((3,2,False),(4,0,False),(3,0,True)):
                result=canonical(actual,basis,rank=rank,retained=retained,zero_sum=zero,package=package,seconds=15)
                case=dict(enrichments=pair,actual_count_bank=len(forms),rank=rank,retained=retained,
                    zero_sum=zero,geometry=result,integer_result=None)
                report['cases'].append(case);atomic_json(output,report)
                print('CANONICAL_PAID_GEOMETRY',pair,rank,retained,zero,result['status'],flush=True)
                point=result['point']
                if point is None:continue
                diffs=point['differences']
                if not diffs:
                    fitted=dict(point=dict(count_forms=[actual['forms'][i] for i in point['selected_old_indices']]),
                        status='verified_existing_count_bank_cover',attempts=[])
                elif len(diffs)==4:
                    fitted=solve_four_pairs(actual,c['problem'],diffs,package,seconds=15,range_oracle=oracle)
                else:
                    fitted=count_solve(actual,c['problem'],diffs,package,
                        retained=8-2*len(diffs),seconds=15,range_oracle=oracle)
                case['integer_result']=fitted;atomic_json(output,report)
                print('CANONICAL_PAID_RANGE',pair,rank,zero,fitted['status'],len(fitted['attempts']),flush=True)
                if fitted['point'] is not None:
                    child=materialize(state,c,fitted['point']);path=output.parent/'private65536.json';atomic_json(path,child)
                    report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                        fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                        fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
                    break
            if report['useful_candidate']:break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'canonical_paid_pair_geometry_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private canonical geometry probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
