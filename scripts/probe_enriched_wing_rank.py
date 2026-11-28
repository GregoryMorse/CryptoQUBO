"""Prove original rank exclusions; score source-distinct enriched state spaces."""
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
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP,ORIGIN_EPOCH
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.odd_count_characteristic import prepare as characteristic,verify_class
from compiler.count_class_wing_geometry import prepare as classes
from compiler.count_wing_rank_factor import prepare as tensor,certify_exclusion,greedy_point,solve as rank_solve
from compiler.binary_rank_symmetrizer import discover as symmetrizer
from compiler.fixed_pair_count_geometry import solve as count_solve
from compiler.one_new_count_geometry import _geometry
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.two_count_clique_linearization import clique,pair_rows
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<14
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact factor/symmetrizer/RUP controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    q=characteristic(g['q'],g['n'],g['old'],g['wanted'],directions);character=verify_class(q,1092)
    p=classes(g['q'],g['n'],g['old'],g['wanted'],q['U'],character);t=tensor(p)
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2380/rank_factor.json'
    prior=json.loads(prior_path.read_bytes())
    if (prior['source_catalog_sha256']!=EXPECTED or prior['source_fingerprint']!=CURRENT_FP
            or prior['rank_problem']!={k:t[k] for k in prior['rank_problem']}):
        raise ValueError('fresh rank matrix differs from completed native experiment')
    report=dict(status='enriched_rank_evidence_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],prior_rank_sha256=sha(prior_path),
        independent_proofs=[],symmetrizer_probe=None,original_relaxed_point=None,
        enriched_spaces=[],integer_cases=[],useful_candidate=None,catalog_mutated=False,
        scope='OriginalnativeUNSATgetsindependentCNF/RUPcheck;rankdescentisONLYarelaxedalgebraicupperbound. '
              'ScoreALL35source-distinctone-directionenrichments;integercountpositiveandtypedproofrequiredbeforepromotion.')
    for rank in (2,3,4):
        result=certify_exclusion(t,rank,seconds=8)
        report['independent_proofs'].append(dict(rank=rank,result=result));atomic_json(output,report)
        print('INDEPENDENT_WING_RANK',rank,result['status'],flush=True)
    report['symmetrizer_probe']=symmetrizer(t['columns'],t['target'],t['rows'],t['cols'])
    report['original_relaxed_point']=greedy_point(t)
    print('ORIGINAL_RELAXED_POINT',report['original_relaxed_point']['rank_upper_bound'],flush=True)
    archived_path=ROOT/'research_results/compact_campaign_20261001/round2356/directions.json'
    archived=json.loads(archived_path.read_bytes())
    if archived['source_fingerprint']!=CURRENT_FP or archived['source_catalog_sha256']!=ORIGIN_EPOCH:
        raise ValueError('archived enrichment source binding changed')
    representatives={}
    U=BinarySpan(tuple(q['U']))
    for r in archived['direction_enrichment']['inside_extensions']:
        u=r['direction'];key=U.reduce(u)[0]
        representatives[key]=min(u,representatives.get(key,u))
    if len(representatives)!=35:raise ValueError('expected35distinctone-directionspaces')
    contexts={}
    for u in sorted(representatives.values()):
        basis=[*q['U'],u];enriched=classes(g['q'],g['n'],g['old'],g['wanted'],basis,character)
        tt=tensor(enriched);point=greedy_point(tt)
        row=dict(direction=u,class_envelope_rank=enriched['envelope_rank'],matrix_shape=[tt['rows'],tt['cols']],
            mixed_image_rank=tt['image_rank'],relaxed_point=point)
        report['enriched_spaces'].append(row);contexts[u]=(enriched,tt)
        atomic_json(output,report)
        print('ENRICHED_RELAXED_POINT',u,point.get('rank_upper_bound'),flush=True)
    # Attempt at most two promising different state spaces at rank3, with
    # actual globally valid three-physical-input characteristic counts.
    choices=sorted(report['enriched_spaces'],key=lambda r:(r['relaxed_point'].get('rank_upper_bound',99),r['direction']))[:2]
    package=ROOT/'tool_envs/cryptominisat_20261026'
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for row in choices:
            u=row['direction'];enriched,tt=contexts[u]
            result=rank_solve(tt,3,package=package,seconds=20)
            row['rank3_search']=result;atomic_json(output,report)
            if result['wing_factors'] is None:continue
            differences=[v['difference'] for v in result['wing_factors']]
            if not differences or len(differences)>3:continue
            frame=BinarySpan(enriched['basis']);forms=[]
            for axes in combinations(range(g['n']),3):
                mask=sum(1 << i for i in axes)
                if not frame.reduce(mask^character)[0]:forms.append([0]+[int(i in axes) for i in range(g['n'])])
            unique={}
            rows=pair_rows(g['q'],g['n'])
            for f in [*g['forms'],*forms]:
                mask=sum((v%2) << i for i,v in enumerate(f[1:]));label=clique(rows,mask)
                if label:unique.setdefault(label,f)
            if len(unique)>128:
                row['integer_bank_guard_NOT_exclusion']=len(unique);continue
            actual=_geometry(c['B'],c['carry'],list(unique.values()),8-2*len(differences),
                new_outputs=2*len(differences),native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
            fitted=count_solve(actual,c['problem'],differences,package,retained=8-2*len(differences),seconds=15,range_oracle=oracle)
            report['integer_cases'].append(dict(direction=u,bank_counts=len(unique),result=fitted));atomic_json(output,report)
            if fitted['point'] is not None:
                child=materialize(state,c,fitted['point']);path=output.parent/'private65536.json';atomic_json(path,child)
                report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                    fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                    fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
                break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'enriched_rank_evidence_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private enriched rank probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
