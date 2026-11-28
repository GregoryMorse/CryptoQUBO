"""Spend the eight-head budget on5..8 entirely NEW count functions."""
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
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.probe_subspace_pair_count_master import materialize
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from compiler.current_care_technology import pack
from compiler.one_new_count_geometry import _geometry,_solve_prepared
from compiler.streamed_count_context import StreamedCountRangeOracle
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<20
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh source and full eight-output profile controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    path=ROOT/'research_results/compact_campaign_20261001/round2376/cell_cover.json';prior=json.loads(path.read_bytes())
    if prior['source_catalog_sha256']!=EXPECTED or prior['source_fingerprint']!=CURRENT_FP:
        raise ValueError('characteristic-majority bank lost source binding')
    forms=list(g['forms']);seen={c['affine'].reduce(pack((c['A']@np.asarray(f,dtype=np.int64))//2))[0] for f in forms}
    for row in prior['characteristic_local_majorities']:
        f=row['form'];S=c['A']@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S>3)):raise ValueError('added physical-majority count lost integer range')
        label=c['affine'].reduce(pack(S//2))[0]
        if label and label not in seen:seen.add(label);forms.append(f)
    if len(forms)!=34:raise ValueError('the complete27+7knowncountbank required')
    report=dict(status='unrestricted_five_to_eight_NEW_counts_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,preparation=baseline['preparation'],known_count_forms=34,cases=[],
        useful_candidate=None,catalog_mutated=False,
        scope='5/6/7/8FREEglobalcoefficientparitymasksplus<=3/2/1/0knownoutputsrespectively. '
              'Everyphysicaloutputcharged,total<=8. Notfixedpairdifferences,notaknownprefix. '
              'NativeUNSATneedsindependentproof;rangeblockedexhaustionnotglobalexclusion. '
              'Everypositivecomplete0..3integercare/typedproofandseparateadmissionrequired.')
    atomic_json(output,report)
    with StreamedCountRangeOracle(c['problem']) as oracle:
        for new in (5,6,7,8):
            geom=_geometry(c['B'],c['carry'],forms,8-new,new_outputs=new,native_equations=True,at_most=True,
                maximum_rows=16384,maximum_inputs=48)
            result=_solve_prepared(c['problem'],geom,seconds=18,range_seconds=3,backend='native_xor',
                native_package=ROOT/'tool_envs/cryptominisat_20261026',flatten_native_equations=True,range_oracle=oracle)
            report['cases'].append(dict(new_count_outputs=new,retained_limit=8-new,geometry=result))
            atomic_json(output,report)
            print('UNRESTRICTED_EIGHT_BUDGET',new,8-new,result['status'],len(result['attempts']),flush=True)
            if result['point'] is None:continue
            child=materialize(state,c,result['point']);path=output.parent/'private65536.json';atomic_json(path,child)
            report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
            break
    report.update(status='VERIFIED_private65536_NEEDS_independent_admission' if report['useful_candidate'] else
        'unrestricted_eight_budget_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private unrestricted count probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
