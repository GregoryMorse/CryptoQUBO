"""Exact active-equation recovery of the numerically feasible new charts."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_fixed_chart_lp import solve_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    source=ROOT/'research_results/compact_campaign_20261001/round2430/real_wire_separators.json';data=json.loads(source.read_bytes())
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or data['source_catalog_sha256']!=EXPECTED
            or sum(int(s.get('tests',0)) for s in suites)<5
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh epoch and exact-vertex/native-cube controls required')
    selected=[r for r in data['records'] if r['result']['status']=='lazy_full_cube_numeric_feasible_integer_recovery_unresolved']
    if len(selected)!=32:raise ValueError('source-bound32numerically feasible projection charts required')
    started=time.monotonic();deadline=started+200;best={}
    report=dict(status='new_coordinate_exact_vertex_recovery_running',source_catalog_sha256=EXPECTED,
        source_real_chart_sha256=sha(source),feasible_charts_declared=32,records=[],verified_candidates=[],
        best_private_by_modulus={},catalog_mutated=False,
        scope='PreviouslyFULL-cubenumericfeasible17-port59/61charts. RebuildLPandactiveintegerequations; '
              'fraction-freeexactsolveinsteadsmallcommondenominatorguess. '
              'EverypositiveoriginalcubeintegerANDscalar/Graychecked. NOpromotionwithoutindependentadmission.')
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for previous in selected:
            if deadline-time.monotonic()<.2:break
            chart=previous['result']['chart']
            result=solve_chart(chart,env,seconds=min(6,deadline-time.monotonic()),exact_vertex=True)
            row=dict(modulus=chart['modulus'],variables=chart['variables'],chart_id=previous['chart_id'],result=result)
            report['records'].append(row)
            if result['candidate'] is not None:
                point=result['candidate'];m=point['modulus'];path=output.parent/f'private{m}_{len(report["verified_candidates"])}.json'
                atomic_json(path,point)
                item=dict(path=path.relative_to(ROOT).as_posix(),modulus=m,variables=point['variables'],
                    fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),
                    source_chart_id=previous['chart_id'],independent_admission_STILL_required=True)
                report['verified_candidates'].append(item)
                if m not in best or shared_leaf_rank(point)<shared_leaf_rank(best[m]):best[m]=point;report['best_private_by_modulus'][str(m)]=item
            atomic_json(output,report)
            print('EXACT_REAL_VERTEX',chart['modulus'],result['status'],
                None if result['candidate'] is None else metrics(result['candidate']),flush=True)
    report.update(status='integer_verified_new_coordinate_gains_NEED_independent_admission' if report['verified_candidates'] else
        'exact_real_vertex_no_verified_candidate_yet',seconds=time.monotonic()-started,
        all_selected_charts_replayed=len(report['records'])==len(selected),catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private exact recovery changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
