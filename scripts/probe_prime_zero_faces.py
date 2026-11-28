"""Seek feasible zero faces instead of grinding arbitrary infeasible sections."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.any_zero_face_search import search_chart,search_rows
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.refreshed_count_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def control(output):
    import gurobipy as gp
    import numpy as np
    from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
    if output.exists():raise ValueError('fresh licensed zero-face controls required')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        positive=search_chart(free_signed_unit9_leaf(),env,seconds=6)
        if positive['candidate'] is None or any(positive['candidate']['coefficients']):
            raise ValueError('free9 zero-face positive control failed')
        _,F=features(range(16),4);groups=[[w] for w in range(16) if not w.bit_count()%2]
        negative=search_rows(F,np.asarray([w.bit_count()%2 for w in range(16)],dtype=np.int8),groups,env,seconds=1)
        if negative['candidate'] is not None or negative['best_covered_unit_groups']==8 or negative['learned_exclusion_clauses']:
            raise ValueError('zero-face heuristic falsely accepted parity4 or learned an unproved exclusion')
    atomic_json(output,dict(status='zero_face_positive_and_no_false_negative_claim_controls_passed',positive=positive,negative=negative))


def run(output):
    import gurobipy as gp
    control_path=output.parent/'zero_face_control.json';control=json.loads(control_path.read_bytes())
    source=ROOT/'research_results/compact_campaign_20261001/round2390/medium_primes.json'
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED
            or control['status']!='zero_face_positive_and_no_false_negative_claim_controls_passed'):
        raise ValueError('fresh epoch and licensed zero-face controls required')
    saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('prime proposal epoch changed')
    proposals=[p for r in saved['records'] for p in r['proposals'] if p['modulus']==53]
    if len(proposals)!=1:raise ValueError('one source-bound15-port53chart required')
    chart=canonical_chart(proposals[0]);started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:result=search_chart(chart,env,seconds=100)
    report=dict(status='prime53_feasible_zero_face_search_complete',source_catalog_sha256=EXPECTED,
        source_proposals_sha256=sha(source),controls_sha256=sha(control_path),chart=chart,result=result,
        useful_candidate=None,catalog_mutated=False,seconds=time.monotonic()-started,
        scope='HeuristicfeasibleconefacesofTHIS15-port53decoderchart. Noarbitrarycoefficientcap, '
              'NOinfeasibilityclaimfromfailure,NOheuristiccuts. Allpositivesinteger/cube/Grayverified.')
    if result['candidate'] is not None:
        path=output.parent/'private53.json';atomic_json(path,result['candidate'])
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),fingerprint=inverse_leaf_fingerprint(result['candidate']),
            metrics=metrics(result['candidate']),independent_admission_STILL_required=True)
    if sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('private zero-face search changed catalog')
    atomic_json(output,report)
    print('ZERO_FACE_PRIME',result['status'],result['best_covered_unit_groups'],result['unit_groups'],len(result['iterations']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--control',action='store_true');args=p.parse_args()
    (control if args.control else run)(args.output.resolve())
