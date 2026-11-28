"""Finite verified multi-level readout-cell synthesis, no coefficient search."""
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
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP,ORIGIN_EPOCH
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.odd_count_characteristic import prepare,verify_class
from compiler.characteristic_majority_bank import local_characteristic_majorities,finite_cover
from compiler.count_cell_mixed_cover import best_cover_streamed
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,inverse_leaf_fingerprint


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<6
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact streamed-library/BFS controls required')
    started=time.monotonic()
    state,c,g,directions,baseline=load_source()
    q=prepare(g['q'],g['n'],g['old'],g['wanted'],directions)
    prior=json.loads((ROOT/'research_results/compact_campaign_20261001/round2372/quotient.json').read_bytes())
    if prior['source_catalog_sha256']!=EXPECTED or prior['source_fingerprint']!=CURRENT_FP:
        raise ValueError('characteristic census source changed')
    code=prior['characteristic_census']['classes'][0]['code'];verify_class(q,code)
    local=local_characteristic_majorities(q,code)
    simple=finite_cover(g['q'],g['n'],g['old'],g['wanted'],local)
    n,old=g['n'],state['n']
    counts=[[*f['form'],*([0]*(n-old))] for f in state['fields']]
    extra_path=ROOT/'research_results/compact_campaign_20261001/round2342/finite.json'
    extra=json.loads(extra_path.read_bytes())
    if extra['source_fingerprint']!=CURRENT_FP or extra['source_catalog_sha256']!=ORIGIN_EPOCH:
        raise ValueError('two companion count forms lost source binding')
    counts.extend([*r['result']['form'],*([0]*(n-old))] for r in extra['range_queries'] if r['result']['form'] is not None)
    counts.extend(r['form'] for r in local)
    wire_bank={}
    def add(raw):
        f=tuple(raw)
        key=min(f,(1-f[0],*[-v for v in f[1:]]))
        wire_bank.setdefault(key,list(key))
    for w in state['wires']:add([*w['form'],*([0]*(n-old))])
    for i in range(n):add([0]+[int(i==j) for j in range(n)])
    for j,f in enumerate(state['leaf']['affine_port_lift']['forms']):
        low=[*f,*([0]*(n-old))];low[1+old+j]-=2;add(low)
    wires=list(wire_bank.values())
    report=dict(status='streamed_verified_cell_library_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],characteristic_local_majorities=local,simple_characteristic_bank=simple,
        supplied_count_forms=len(counts),supplied_boolean_readouts=len(wires),
        new_root_low_readouts_physically_free_after_full_integer_validation=True,
        no_unknown_coefficients_or_integer_range_search=True,catalog_mutated=False,useful_candidate=None,
        scope='Exactfiniteold+7characteristic-countbankwithone/twoAND/MAJcellsfromverifiedaffineBooleanreadouts. '
              'Alloldandnewoutputsphysicallycharged;notallcircuitsorallQUBOs.')
    atomic_json(output,report)
    print('STREAMED_CELL_BANK',len(counts),len(wires),len(local),simple['status'],flush=True)
    result=best_cover_streamed(c,counts,wires,maximum_outputs=8,seconds=200)
    report['cell_cover']=result
    atomic_json(output,report)
    if result['best'] is not None:
        chosen=result['best'];all_forms=[result['count_forms'][i] for i in chosen['count_indices']]
        for cell in chosen['cells']:
            inputs=[result['wire_forms'][i] for i in cell['wire_indices']]
            all_forms.append(list(map(sum,zip(*inputs))))
        child=materialize(state,c,dict(count_forms=all_forms))
        path=output.parent/'private65536.json';atomic_json(path,child)
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
            fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
            fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'streamed_finite_cell_cover_NO_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private streamed cell cover changed catalog')
    atomic_json(output,report)
    print('STREAMED_CELL_RESULT',report['status'],result['best_output_cost'],result['complete_iterator'],
          result['minimum_output_cost_observed'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
