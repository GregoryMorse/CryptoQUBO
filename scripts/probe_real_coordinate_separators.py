"""Apply fast unbounded LP separation to NEW complete-wire projections."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_fixed_chart_lp import solve_chart
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank,quotient_candidate)
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    source=ROOT/'research_results/compact_campaign_20261001/round2428/real_Boolean.json';data=json.loads(source.read_bytes())
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or data['source_catalog_sha256']!=EXPECTED
            or data['legacy_source_sha256']!=sha(DEFAULT_MODULAR_CACHE)
            or sum(int(s.get('tests',0)) for s in suites)<5
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh source-bound real-wire proposals and lazy profile controls required')
    cache=load_modular_cache();published=json.loads(SHARED_CATALOG.read_bytes());best={}
    for point in [*published['entries'],*published.get('coefficient_frontier_variants',[])]:
        m=point['modulus']
        if m not in best or shared_leaf_rank(point)<shared_leaf_rank(best[m]):best[m]=point
    for p in data['proposals']:
        m=p['modulus']
        if m not in best:best[m]=quotient_candidate(m,cache[m,1,False])
    portfolio=sorted(data['proposals'],key=lambda p:(p['proposed_variables']-best[p['modulus']]['variables'],
        p['proposed_variables'],p['modulus'],p['canonical_chart_id']))
    started=time.monotonic();deadline=started+235
    report=dict(status='new_real_wire_separators_running',source_catalog_sha256=EXPECTED,
        source_proposals_sha256=sha(source),new_charts_declared=len(portfolio),records=[],
        verified_candidates=[],useful_candidates=[],catalog_mutated=False,
        scope='NEWcomplete-affine-wiretwo-portcoordinateproposals;FIXEDmappedone-per-unitzeros. '
              'Unboundedcoefficients,lazyfullnativecubeseparationbeforeintegerrecovery. '
              'Everypositivevectorandscalarcubeaudited;negativeONLYfixedsection,notANY. '
              'Privatepositivesnotpublishedwithoutseparateadmission.')
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for p in portfolio:
            remaining=deadline-time.monotonic()
            if remaining<.2:break
            chart=canonical_medium_chart(p)
            result=solve_chart(chart,env,seconds=min(4,max(.2,remaining)))
            row=dict(modulus=chart['modulus'],variables=chart['variables'],chart_id=p['canonical_chart_id'],
                root_numerator=p['root_numerator'],root_denominator=p['root_denominator'],result=result)
            report['records'].append(row)
            if result['candidate'] is not None:
                candidate=result['candidate'];m=candidate['modulus'];fingerprint=inverse_leaf_fingerprint(candidate)
                path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json';atomic_json(path,candidate)
                item=dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=candidate['variables'],
                    fingerprint=fingerprint,metrics=metrics(candidate),baseline_metrics=metrics(best[m]),
                    strict_primary_improvement=shared_leaf_rank(candidate)<shared_leaf_rank(best[m]),
                    independent_admission_STILL_required=True)
                report['verified_candidates'].append(item)
                if item['strict_primary_improvement']:
                    report['useful_candidates'].append(item);best[m]=candidate
            atomic_json(output,report)
            print('REAL_WIRE_LP',chart['modulus'],chart['variables'],result['status'],
                len(result['iterations']),result['final_LP_rows'],flush=True)
    report.update(status='verified_real_wire_private_gains_NEED_admission' if report['useful_candidates'] else
        'new_real_wire_fixed_sections_no_verified_gain_NOT_ANY_exclusion',seconds=time.monotonic()-started,
        all_declared_charts_tested=len(report['records'])==len(portfolio),catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private coordinate feasibility probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
