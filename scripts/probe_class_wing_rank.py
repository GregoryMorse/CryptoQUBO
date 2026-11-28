"""Fresh exact class envelopes, rank-factor directions, then real count fits."""
from pathlib import Path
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
from compiler.count_class_wing_geometry import prepare as classes,all_differences,one_wing_class
from compiler.count_wing_rank_factor import prepare as tensor,solve as factor
from compiler.characteristic_majority_bank import local_characteristic_majorities
from compiler.fixed_pair_count_geometry import solve as fixed_solve
from compiler.one_new_count_geometry import _geometry
from compiler.streamed_count_context import StreamedCountRangeOracle
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<10
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact class/rank/RREF controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2374/coset_counts.json'
    prior=json.loads(prior_path.read_bytes())
    if (prior['source_fingerprint']!=CURRENT_FP or prior['source_catalog_sha256']!=EXPECTED
            or prior['census_certificate']['status']!='independently_RUP_certified_characteristic_census_complete'):
        raise ValueError('exact characteristic census source binding changed')
    q=characteristic(g['q'],g['n'],g['old'],g['wanted'],directions)
    code=prior['characteristic_code'];representative=verify_class(q,code)
    p=classes(g['q'],g['n'],g['old'],g['wanted'],q['U'],representative)
    report=dict(status='class_wing_rank_synthesis_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],source_census_sha256=sha(prior_path),
        characteristic_mask=representative,difference_basis=list(q['U']),
        all_characteristic_class_envelope_columns=p['columns'],envelope_rank=p['envelope_rank'],
        characteristic_class_alone_spans_target=p['target_in_single_characteristic_envelope'],
        one_wing_exact_checks=[],rank_cases=[],integer_cases=[],useful_candidate=None,catalog_mutated=False,
        scope='ExactnecessarybinaryrankgeometryafterallowingANYnumberofstatesincharacteristiccoset. '
              'Rankfactorspredictdirections;theyareNOTintegercounts,notleafcertificates,andnotallQUBOcomplexitybounds.')
    for u in all_differences(p)[1:]:
        result=one_wing_class(p,u)
        report['one_wing_exact_checks'].append(dict(difference=u,**result))
    t=tensor(p)
    report['rank_problem']={k:t[k] for k in ('rows','cols','columns','target','image_rank','even_basis','target_outside_full_mixed_image')}
    atomic_json(output,report)
    print('WING_RANK_PROBLEM',t['rows'],t['cols'],t['image_rank'],
        sum(v['feasible'] for v in report['one_wing_exact_checks']),flush=True)
    package=ROOT/'tool_envs/cryptominisat_20261026'
    local=local_characteristic_majorities(q,code)
    # These seven added selector states are real, range-verified counts,
    # unlike the relaxed H used only in the direction-generating master.
    actual=_geometry(c['B'],c['carry'],[*g['forms'],*[r['form'] for r in local]],4,
        new_outputs=4,native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for rank in (2,3,4):
            result=factor(t,rank,package=package,seconds=25)
            report['rank_cases'].append(result);atomic_json(output,report)
            print('WING_BINARY_RANK',rank,result['status'],result['seconds'],flush=True)
            if result['wing_factors'] is None:continue
            values=[v['difference'] for v in result['wing_factors']]
            if not values or len(values)>3:continue
            fitted=fixed_solve(actual,c['problem'],values,package,retained=8-2*len(values),
                seconds=18,range_oracle=oracle)
            report['integer_cases'].append(dict(rank_limit=rank,result=fitted));atomic_json(output,report)
            print('WING_REAL_COUNTS',rank,fitted['status'],len(fitted['attempts']),flush=True)
            if fitted['point'] is not None:
                child=materialize(state,c,fitted['point'])
                path=output.parent/'private65536.json';atomic_json(path,child)
                report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                    fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                    fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
                break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'class_wing_rank_evidence_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private class/rank probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
