"""Streamed separation for the three unresolved17-port prime59 charts."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_fixed_chart_lp import solve_chart
from scripts.probe_small_NAE_merge_charts import canonical_medium_chart,chart_key
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def control(output):
    import gurobipy as gp
    from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
    if output.exists():raise ValueError('fresh licensed lazy LP controls required')
    leaf=free_signed_unit9_leaf();leaf['mapped_source_zero_words']=list(range(8))
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:result=solve_chart(leaf,env,seconds=5)
    if result['candidate'] is None or any(result['candidate']['coefficients']):
        raise ValueError('lazy LP free9 complete integer cube control failed')
    atomic_json(output,dict(status='lazy_LP_positive_integer_control_passed',result=result))


def run(output):
    import gurobipy as gp
    control_path=output.parent/'lazy_control.json';ctrl=json.loads(control_path.read_bytes())
    source=ROOT/'research_results/compact_campaign_20261001/round2390/medium_primes.json';saved=json.loads(source.read_bytes())
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or saved['source_catalog_sha256']!=EXPECTED
            or ctrl['status']!='lazy_LP_positive_integer_control_passed'):
        raise ValueError('fresh source and licensed full-cube lazy LP control required')
    charts={}
    for r in saved['records']:
        for proposal in r['proposals']:
            if proposal['modulus']==59:
                chart=canonical_medium_chart(proposal);charts.setdefault(chart_key(chart),chart)
    if len(charts)!=3:raise ValueError('three unresolved59decoderproposals required')
    started=time.monotonic();report=dict(status='lazy59_fixed_sections_running',source_catalog_sha256=EXPECTED,
        source_proposals_sha256=sha(source),control_sha256=sha(control_path),charts_declared=3,
        records=[],useful_candidates=[],catalog_mutated=False,
        scope='THREE17-port59charts,oneSOURCEwitnessperunitfixedsectioneach. '
            'UniversalenergiesSTREAMseparated,coefficientsunbounded. '
            'Anypositiveinteger/cube/Graychecked;exactnegativesONLYfixedsection,NOTANY.')
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for key,chart in charts.items():
            result=solve_chart(chart,env,seconds=25);report['records'].append(result)
            if result['candidate'] is not None:
                leaf=result['candidate'];path=output.parent/f'private59_{len(report["useful_candidates"])}.json';atomic_json(path,leaf)
                report['useful_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),
                    fingerprint=inverse_leaf_fingerprint(leaf),variables=leaf['variables'],metrics=metrics(leaf),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('LAZY_PRIME59',result['status'],len(result['iterations']),result['final_LP_rows'],flush=True)
    report.update(status='verified_private59_candidates_NEED_admission' if report['useful_candidates'] else
        'lazy59_fixed_sections_no_verified_gain_NOT_ANY_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private lazy LP changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--control',action='store_true');args=p.parse_args()
    (control if args.control else run)(args.output.resolve())
