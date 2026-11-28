"""Transfer verified small-prime coordinate compression to held-out larger cores."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import EXPECTED
from scripts.propose_signed_NAE_decoder_merges import proposals_for_medium_parent
from scripts.probe_small_NAE_merge_charts import canonical_chart,chart_key,solve_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import quotient_candidate,SHARED_CATALOG,metrics,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<5
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh source and exact medium/small compression controls required')
    started=time.monotonic();cache=load_modular_cache()
    report=dict(status='medium_prime_NAE_transfer_running',source_catalog_sha256=EXPECTED,
        legacy_source_sha256=sha(DEFAULT_MODULAR_CACHE),records=[],small_separator_cases=[],
        useful_candidates=[],catalog_mutated=False,
        scope='ExactarithmeticNAEcoordinateproposalsfromFULLcube-verifiedlegacy53/59/61/67/71cores. '
              'Onlynew<=15portchartsreceiveexistingdenseLP-firstseparator;largerchartsarenotclaimedinfeasible.')
    small={}
    for modulus in (53,59,61,67,71):
        source=quotient_candidate(modulus,cache[modulus,1,False])
        proposals=proposals_for_medium_parent(source,deadline=time.monotonic()+25)
        row=dict(modulus=modulus,source_fingerprint=inverse_leaf_fingerprint(source),source_metrics=metrics(source),
            source_variables=source['variables'],proposals=proposals,source_full_native_cube_replayed=True,
            best_proposed_variables=min((p['proposed_variables'] for p in proposals),default=None))
        report['records'].append(row);atomic_json(output,report)
        print('MEDIUM_NAE_PROPOSALS',modulus,source['variables'],len(proposals),row['best_proposed_variables'],flush=True)
        for p in proposals:
            if p['proposed_variables']<=15:
                chart=canonical_chart(p);small.setdefault(chart_key(chart),chart)
    deadline=time.monotonic()+80
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for key,chart in small.items():
            if time.monotonic()>deadline:break
            result=solve_chart(chart,env,deadline,feasibility_seconds=2,maxQ_seconds=1)
            result['chart_id']=key;report['small_separator_cases'].append(result)
            if result['candidate'] is not None:
                point=result['candidate'];path=output.parent/f'private{point["modulus"]}_{len(report["useful_candidates"])}.json'
                atomic_json(path,point)
                report['useful_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),
                    variables=point['variables'],modulus=point['modulus'],fingerprint=inverse_leaf_fingerprint(point),
                    metrics=metrics(point),independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('MEDIUM_NAE_SEPARATOR',chart['modulus'],chart['variables'],result['status'],flush=True)
    report.update(status='verified_private_medium_prime_gains_NEED_independent_admission' if report['useful_candidates'] else
        'medium_prime_coordinate_transfer_no_verified_gain_NOT_global_exclusion',
        small_charts_declared=len(small),small_charts_tested=len(report['small_separator_cases']),
        seconds=time.monotonic()-started,catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private medium transfer changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
