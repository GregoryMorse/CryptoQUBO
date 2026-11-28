"""Full17-port LP-first separators for the exact held-out prime proposals."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import EXPECTED
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key,solve_medium_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<7
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh medium-chart profile controls required')
    source=ROOT/'research_results/compact_campaign_20261001/round2390/medium_primes.json'
    prior=json.loads(source.read_bytes())
    if prior['source_catalog_sha256']!=EXPECTED or prior['legacy_source_sha256']!=sha(DEFAULT_MODULAR_CACHE):
        raise ValueError('held-out source catalog changed')
    charts={}
    for record in prior['records']:
        for p in record['proposals']:
            if p['proposed_variables']<=17:
                chart=canonical_medium_chart(p);charts.setdefault(chart_key(chart),chart)
    report=dict(status='medium_prime_separators_running',source_catalog_sha256=EXPECTED,
        source_proposal_sha256=sha(source),charts_declared=len(charts),records=[],useful_candidates=[],catalog_mutated=False,
        scope='Complete<=17portnativecubes,LPfeasibilityfirst8seach,beforeintegermaxQpolish. '
              'Allmappedzerosoroneperunitfixedsections;NOTunrestrictedANY/globalinfeasibility. '
              '32MiBint8featurecapand4GiBchildlimit;no18+portcube.')
    started=time.monotonic();deadline=started+160
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for key,chart in charts.items():
            if time.monotonic()>deadline:break
            result=solve_medium_chart(chart,env,deadline,feasibility_seconds=8,maxQ_seconds=1)
            result['chart_id']=key;report['records'].append(result)
            if result['candidate'] is not None:
                point=result['candidate'];path=output.parent/f'private{point["modulus"]}_{len(report["useful_candidates"])}.json'
                atomic_json(path,point)
                report['useful_candidates'].append(dict(modulus=point['modulus'],variables=point['variables'],
                    path=path.relative_to(ROOT).as_posix(),fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('MEDIUM_FULL_SEPARATOR',chart['modulus'],chart['variables'],result['status'],
                [(r['feasibility_status'],r['feasibility_runtime']) for r in result['records']],flush=True)
    report.update(status='verified_private_medium_prime_gains_NEED_independent_admission' if report['useful_candidates'] else
        'medium_prime_full_separator_no_verified_gain_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('medium separator probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
