"""Certify the singleton coset, fit all its parity adjustments, seed the lift."""
from pathlib import Path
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
from compiler.odd_count_characteristic import prepare as prepare_characteristic,verify_class,certify_initial_exclusion,quotient_code
from compiler.count_parity_coset_range import prepare as prepare_range,enumerate_forms,sparse_three_plus_even_helper,verify_form
from compiler.subspace_pair_count_master import solve as solve_pairs
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.count_cell_mixed_cover import count_distances
from compiler.two_count_clique_linearization import pair_rows,clique
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<9
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and all quotient/joint-coset/native controls required')
    started=time.monotonic()
    state,c,g,directions,baseline=load_source()
    q=prepare_characteristic(g['q'],g['n'],g['old'],g['wanted'],directions)
    prior_path=ROOT/'research_results/compact_campaign_20261001/round2372/quotient.json'
    prior=json.loads(prior_path.read_bytes())
    serial={k:q[k] for k in prior['quotient_problem']}
    if serial!=prior['quotient_problem'] or prior['source_fingerprint']!=CURRENT_FP or prior['source_catalog_sha256']!=EXPECTED:
        raise ValueError('fresh quotient geometry differs from native census')
    classes=prior['characteristic_census']['classes']
    if len(classes)!=1:
        raise ValueError('this source-bound pilot expects the one observed characteristic class')
    code=classes[0]['code'];representative=verify_class(q,code)
    report=dict(status='characteristic_coset_range_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,preparation=baseline['preparation'],quotient_census_sha256=sha(prior_path),
        characteristic_code=code,representative_mask=representative,range_result=None,
        paired_cases=[],direct_bank_checks=[],useful_candidate=None,catalog_mutated=False,
        scope='Exactlyfixedsourcecharacteristiccoset;all2048parityadjustmentsjointintegerfit. '
              'Integercountpositivesarenotnewmodulusleavesuntilchargedpairedstatesandportableproofclose.')
    report['census_certificate']=certify_initial_exclusion(q,seconds=3,excluded_codes=[code])
    prepared=prepare_range(c['problem'],q['U'],representative,center=3)
    sparse=sparse_three_plus_even_helper(c['problem'],representative)
    for f in sparse['forms']:verify_form(prepared,f)
    report['sparse_recurrence']=sparse
    atomic_json(output,report)
    print('CHARACTERISTIC_SPARSE',representative,len(sparse['forms']),report['census_certificate']['status'],flush=True)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        result=enumerate_forms(prepared,env,seconds=15,maximum=4,seed_forms=sparse['forms'][:1])
    report['range_result']=result
    candidates={}
    score=lambda f:(max(map(abs,f)),sum(map(abs,f)),tuple(f))
    for f in [*sparse['forms'],*result['forms']]:
        mask=verify_form(prepared,f)
        if quotient_code(q,mask)!=code:raise ValueError('actual integer count left its singleton class')
        if mask not in candidates or score(f)<score(candidates[mask]):candidates[mask]=f
    # One source parity per candidate. Coefficient variants of a fixed mask
    # have the SAME geometry and must not cause repeated geometry searches.
    candidates=sorted(candidates.items(),key=lambda v:(v[0]!=representative,score(v[1])))[:4]
    report['independently_verified_singleton_counts']=[dict(mask=m,form=f) for m,f in candidates]
    atomic_json(output,report)
    print('JOINT_COSET_COUNTS',result['status'],len(candidates),result['seconds'],flush=True)
    oldspace=BinarySpan(tuple(g['old']))
    oldbasis=tuple(v[0] for _,v in sorted(oldspace.basis.items()))
    coords=BinarySpan(oldbasis)
    generators=[coords.reduce(v)[1] for v in g['old']]
    distance,words=count_distances(generators,len(oldbasis))
    rows=pair_rows(g['q'],g['n'])
    package=ROOT/'tool_envs/cryptominisat_20261026'
    def save_child(point):
        child=materialize(state,c,point)
        path=output.parent/'private65536.json';atomic_json(path,child)
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
            fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
            fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for mask,f in candidates:
            high=pack((c['A']@np.asarray(f,dtype=np.int64))//2)
            newwanted=g['wanted']^clique(rows,mask)
            rem,coord=coords.reduce(newwanted)
            check=dict(mask=mask,target_in_old_bank=not rem)
            if not rem:
                check['exact_old_count_minimum']=int(distance[coord])
                if 1+int(distance[coord])<=8:
                    selection=int(words[coord])
                    save_child(dict(count_forms=[f,*[g['forms'][i] for i in range(len(g['forms'])) if selection >> i & 1]]))
            report['direct_bank_checks'].append(check);atomic_json(output,report)
            if report['useful_candidate']:break
            residual=dict(g,target=g['target']^high,wanted=newwanted)
            for pairs,retained,seconds in ((2,1,8),(2,2,8),(3,0,12),(2,3,8),(3,1,12)):
                result=solve_pairs(residual,c['problem'],q['U'],package,pairs=pairs,retained=retained,
                    seconds=seconds,range_oracle=oracle)
                report['paired_cases'].append(dict(singleton_mask=mask,pairs=pairs,retained_limit=retained,
                    total_count_output_limit=1+2*pairs+retained,synthesis=result))
                atomic_json(output,report)
                print('FIXED_SINGLETON',mask,pairs,retained,result['status'],len(result['attempts']),flush=True)
                if result['point'] is not None:
                    save_child(dict(count_forms=[f,*result['point']['count_forms']]))
                    break
            if report['useful_candidate']:break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'verified_integer_singleton_counts_but_paired_completion_unresolved',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private characteristic probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
