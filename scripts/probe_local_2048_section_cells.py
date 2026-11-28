"""Test all eight unexcluded16-port charts using their four-bit ambiguity cell."""
from pathlib import Path
import argparse
import copy
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.local_pair_section_master import solve,prepare
from compiler.lazy_coefficient_polish import polish
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh local ambiguity-cell experiment required')
    source=ROOT/'research_results/compact_campaign_20261001/round2496/groups.json';saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or not saved['all_declared_charts_tested']:
        raise ValueError('completed same-epoch full group inventory required')
    rows=[r for r in saved['records']if r['modulus']==2048 and r['variables']==16
          and'independent_scalar_ANY_exclusion'not in r]
    if len(rows)!=8:raise ValueError('exactly eight reviewed16-port survivors required')
    best=compile_shared_inverse_leaf(2048);report=dict(status='local_2048_section_cells_running',
        source_catalog_sha256=EXPECTED,source_sha256=sha(source),records=[],verified_candidates=[],catalog_mutated=False,
        scope='Eight16-port2048charts;four-coordinateambiguitymatching;ALL256localrulesperchart. '
              'Local-ruleUNSATisNOTunrestrictedANYUNSAT.')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for row in rows:
            chart=copy.deepcopy(row['chart']);p=prepare(chart)
            result=solve(chart,env,seconds=28);record=dict(chart_id=row['chart_id'],result=result)
            report['records'].append(record)
            point=result['candidate']
            if point is not None:
                refined=polish(point,env,seconds=7);record['polish']=refined;point=refined['candidate']
                point['verification'],point['independent_scalar_audit']=audit(point)
                point.update(local_ambiguity_cell_rule=next(r['selected_local_patterns']for r in result['iterations']
                    if r['result']['candidate']is not None),ancestral_zero_chart_NOT_required=True,
                    source_polynomial_restriction_claimed=False)
                if shared_leaf_rank(point)<shared_leaf_rank(best):
                    path=output.parent/f'private2048_{len(report["verified_candidates"])}.json';atomic_json(path,point)
                    report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),variables=point['variables'],
                        metrics=metrics(point),fingerprint=inverse_leaf_fingerprint(point),independent_admission_STILL_required=True));best=point
            atomic_json(output,report)
            print('LOCAL2048_CELL',row['chart_id'][:12],len(p['axes']),p['possible_local_rules'],result['status'],result['iterations_completed'],flush=True)
    report.update(status='local2048_private_gain_NEEDS_admission'if report['verified_candidates']else
        'finite_local2048_cell_experiment_complete',tested_charts=len(report['records']),declared_charts=8)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
