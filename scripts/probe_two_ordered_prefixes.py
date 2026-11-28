"""Two charged count prefixes exposing genuine prefix-prefix interactions."""
from pathlib import Path
from itertools import combinations
from contextlib import ExitStack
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
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from compiler.streamed_prefix_context import prepare_pair,PairPrefixCountRangeOracle
from compiler.one_new_count_geometry import _geometry,_solve_prepared
from compiler.ordered_count_identity import normalize
from compiler.streamed_sequential_count_lift import construct,attach
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,verify_shared_leaf_certificate,metrics,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<20
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh source and exact two-prefix/ordered compiler controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    baseline_path=ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json'
    saved=json.loads(baseline_path.read_bytes())
    if (saved['source_catalog_sha256']!=EXPECTED or saved['source_fingerprint']!=CURRENT_FP
            or not saved['complete_one_new_prefix_scan'] or saved['ordered_count_identity'] is not None):
        raise ValueError('known34prefix discovery must be source-bound and complete')
    bank={r['prefix_index']:dict(form=r['prefix_form'],origin=r['origin']) for r in saved['cases']}
    if set(bank)!=set(range(34)):raise ValueError('complete34prefix provenance required')
    forms=[bank[i]['form'] for i in range(34)]
    values=c['A']@np.asarray(forms,dtype=np.int64).T
    if np.any((values<0)|(values>3)):raise ValueError('prefix bank failed independent complete integer replay')
    masks=[sum((v&1) << i for i,v in enumerate(f[1:])) for f in forms]
    ischar=lambda i:bank[i]['origin']=='physical_characteristic_MAJ'
    pairs=sorted(combinations(range(34),2),key=lambda ij:(2-sum(ischar(i) for i in ij),
        -(masks[ij[0]]&masks[ij[1]]).bit_count(),ij))
    charpairs=[ij for ij in pairs if all(ischar(i) for i in ij)]
    if len(pairs)!=561 or len(charpairs)!=21:raise ValueError('declared two-prefix finite iterator changed')
    report=dict(status='two_charged_prefix_discovery_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,baseline_sha256=sha(baseline_path),preparation=baseline['preparation'],
        prefix_functions=34,declared_distinct_pairs=561,physical_MAJ_pairs=21,cases=[],
        complete_one_new_physical_MAJ_pair_scan=False,complete_two_new_all_pair_scan=False,
        complete_three_new_shortlist=False,useful_candidate=None,catalog_mutated=False,
        maximum_cached_augmented_contexts=4,
        scope='TwoPARENTdefined0..3countprefixesareBOTHcharged. LaternewcountsmayreadBOTH. '
              '21physicalMAJpairs+1new/<=5old;561orderedpairportfolio+2new/<=4old(120s);'
              '16diversepairs+3new/<=3old(60s). Total<=8states. Prefixesnotarbitraryorfree.')
    atomic_json(output,report)
    cache={}
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        def examine(ij,new,seconds):
            if ij not in cache:
                # Each exact minor carries O(rows*width) integer arrays.
                # Never retain the whole561-context portfolio in RAM.
                if len(cache)>=4:cache.pop(next(iter(cache)))
                cache[ij]=prepare_pair(c,[forms[i] for i in ij])
            p=cache[ij];D=p['problem']['denominator'];retained=6-new
            actual=_geometry(p['B'],p['carry'],[[*f,0,0] for f in forms],retained,
                new_outputs=new,native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
            row=dict(prefix_indices=list(ij),prefix_forms=[forms[i] for i in ij],new_count_outputs=new,
                retained_limit=retained,exact_minor_denominator=D,geometry_rank=actual.get('quadratic_care_rank'),
                charged_prefix_outputs=2,result=None)
            report['cases'].append(row)
            with ExitStack() as stack:
                oracle=None
                if D in (1,2,4,8,16) and np.max(np.abs(p['problem']['C']),initial=0)<=100000:
                    oracle=stack.enter_context(PairPrefixCountRangeOracle(p['problem']))
                row['range_backend']='symbolic_exact_minor' if oracle is not None else 'general_integer_exact_minor'
                try:
                    result=_solve_prepared(p['problem'],actual,env,seconds=seconds,range_seconds=2,
                        backend='native_xor',native_package=ROOT/'tool_envs/cryptominisat_20261026',
                        flatten_native_equations=True,range_oracle=oracle)
                except ValueError as error:
                    if 'RAM guard' not in str(error):raise
                    result=dict(status='two_prefix_range_size_guard_NOT_exclusion',point=None,attempts=[],error=str(error))
            row['result']=result;atomic_json(output,report)
            print('TWO_PREFIX',ij,new,D,result['status'],len(result['attempts']),flush=True)
            if result['point'] is None:return False
            point=normalize(c,p,[forms[i] for i in ij],result['point'])
            atomic_json(output.parent/'ordered_identity.json',dict(source_fingerprint=CURRENT_FP,**point))
            child=attach(state['leaf'],construct(state['leaf'],point['blocks'],point['phase'],point['head_modes']))
            child['verification']=verify_shared_leaf_certificate(child)
            path=output.parent/'private65536.json';atomic_json(path,child)
            report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                charged_count_outputs=point['charged_count_outputs'],prefix_reused_by_suffix=point['prefix_reused_by_suffix'],
                fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
            atomic_json(output,report);return True
        first=time.monotonic()
        for ij in charpairs:
            if time.monotonic()-first>40:break
            if examine(ij,1,1):break
        else:report['complete_one_new_physical_MAJ_pair_scan']=True
        if report['useful_candidate'] is None:
            second=time.monotonic()
            for ij in pairs:
                if time.monotonic()-second>120:break
                if examine(ij,2,1.5):break
            else:report['complete_two_new_all_pair_scan']=True
        if report['useful_candidate'] is None:
            shortlist=[*charpairs[:4],*[ij for ij in pairs if sum(ischar(i) for i in ij)==1][:8],
                *[ij for ij in pairs if not any(ischar(i) for i in ij)][:4]]
            third=time.monotonic()
            for ij in shortlist:
                if time.monotonic()-third>60:break
                if examine(ij,3,3):break
            else:report['complete_three_new_shortlist']=True
    report.update(status='VERIFIED_private65536_NEEDS_independent_admission' if report['useful_candidate'] else
        'two_charged_prefix_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('two-prefix experiment changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
