"""Fix the certified characteristic, scout linear three-pair completions first."""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.probe_subspace_pair_count_master import materialize
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.odd_count_characteristic import prepare as characteristic,verify_class,quotient_code
from compiler.characteristic_majority_bank import local_characteristic_majorities
from compiler.fixed_pair_count_geometry import prepare_bank,scout,solve
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.two_count_clique_linearization import clique,pair_rows
from compiler.current_care_technology import pack
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<4
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact fixed-pair/complement controls required')
    started=time.monotonic()
    state,c,g,directions,baseline=load_source()
    q=characteristic(g['q'],g['n'],g['old'],g['wanted'],directions)
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2374/coset_counts.json'
    prior=json.loads(prior_path.read_bytes())
    if (prior['source_catalog_sha256']!=EXPECTED or prior['source_fingerprint']!=CURRENT_FP
            or prior['census_certificate']['status']!='independently_RUP_certified_characteristic_census_complete'):
        raise ValueError('independently certified singleton census required')
    code=prior['characteristic_code'];verify_class(q,code)
    counts=local_characteristic_majorities(q,code)
    for count in counts:
        if quotient_code(q,count['mask'])!=code:raise ValueError('fixed majority left characteristic class')
    # Four new paired outputs plus <=3 old outputs was already native-UNSAT
    # in the FULL original U.  Do not repeat that smaller closed family.
    prefix=24
    bank=prepare_bank(g['q'],g['n'],g['old'],directions[:prefix])
    rows=pair_rows(g['q'],g['n'])
    report=dict(status='fixed_characteristic_three_pair_scout_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,preparation=baseline['preparation'],singleton_census_sha256=sha(prior_path),
        finite_direction_bank=list(directions[:prefix]),singletons=counts,scouts=[],range_cases=[],
        selected_cases=[],useful_candidate=None,catalog_mutated=False,
        scope='SevenverifiedphysicalMAJsingletons;ALLthreefixedpairdifferenceswithreplacementfromfirst24sourceUdirections, '
              'zero/oneoldcount. LinearfilterincludesEXACTcomplementnorm;labelabilityandglobaloptimalityNOTinferred.')
    selected=[];scout_started=time.monotonic()
    for j,count in enumerate(counts):
        residual=g['wanted']^clique(rows,count['mask'])
        census=dict(singleton_mask=count['mask'],tested=0,linear_feasible=0,complete=False)
        for indices in combinations_with_replacement(range(prefix),3):
            if time.monotonic()-scout_started>115:break
            hit=scout(bank,residual,indices,retained=1)
            census['tested']+=1
            if hit['linear_feasible']:
                census['linear_feasible']+=1
                def weight(solution):
                    word=solution['anchor_word'];n=g['n'];mask=(1 << n)-1
                    return sum(((word >> (i*n))&mask).bit_count()+
                        (((word >> (i*n))&mask)^directions[idx]).bit_count() for i,idx in enumerate(indices))
                best=min(hit['solutions'],key=lambda v:(v['old_index'] is not None,weight(v)))
                case=dict(singleton=j,indices=list(indices),old_index_witness=best['old_index'],
                    anchor_rank=hit['anchor_rank'],witness_mask_weight=weight(best),
                    anchor_word=best['anchor_word'])
                selected.append(case)
                selected.sort(key=lambda v:(v['old_index_witness'] is not None,v['witness_mask_weight'],v['indices']))
                selected=selected[:48]
        else:census['complete']=True
        report['scouts'].append(census);report['selected_cases']=selected
        atomic_json(output,report)
        print('FIXED_LINEAR_SCOUT',census,flush=True)
        if time.monotonic()-scout_started>115:break
    # Preserve diversity: one case per singleton and different difference
    # types before spending additional time within an identical template.
    portfolio=[];seen=set()
    for case in selected:
        if case['singleton'] not in seen:
            portfolio.append(case);seen.add(case['singleton'])
    for case in selected:
        if case not in portfolio:portfolio.append(case)
    package=ROOT/'tool_envs/cryptominisat_20261026'
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for case in portfolio[:9]:
            singleton=counts[case['singleton']];f=singleton['form']
            high=pack((c['A']@np.asarray(f,dtype=np.int64))//2)
            residual=dict(g,target=g['target']^high,wanted=g['wanted']^clique(rows,singleton['mask']))
            result=solve(residual,c['problem'],[directions[i] for i in case['indices']],package,
                retained=1,seconds=18,range_oracle=oracle)
            report['range_cases'].append(dict(case=case,result=result))
            atomic_json(output,report)
            print('FIXED_LINEAR_RANGE',case['singleton'],case['indices'],result['status'],len(result['attempts']),flush=True)
            if result['point'] is not None:
                child=materialize(state,c,dict(count_forms=[f,*result['point']['count_forms']]))
                path=output.parent/'private65536.json';atomic_json(path,child)
                report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                    fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                    fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
                break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'fixed_three_pair_family_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private fixed-pair probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
