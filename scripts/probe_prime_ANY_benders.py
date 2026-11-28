"""Prime53ANY: replace monolithic indicator MIP by exact-cut SAT/LP."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.any_section_benders import solve_chart,solve_rows
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.refreshed_count_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def control(output):
    import gurobipy as gp
    import numpy as np
    from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
    if output.exists():raise ValueError('fresh licensed Benders controls required')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        positive=solve_chart(free_signed_unit9_leaf(),env,seconds=10)
        if positive['candidate'] is None or any(positive['candidate']['coefficients']):
            raise ValueError('free9ANY positive control did not reconstruct zero polynomial')
        _,F=features(range(16),4);even=[w for w in range(16) if not w.bit_count()%2]
        bounds=np.asarray([w.bit_count()%2 for w in range(16)],dtype=np.int8)
        negative=solve_rows(F,bounds,[[w] for w in even],env,seconds=10)
        if negative['status']!='THIS_fixed_chart_ANY_exactly_infeasible' or not negative['learned_conflicts']:
            raise ValueError('four-bit parity exact Farkas/master-RUP control failed')
    atomic_json(output,dict(status='ANY_Benders_positive_and_exact_negative_controls_passed',positive=positive,negative=negative))


def run(output):
    import gurobipy as gp
    source=ROOT/'research_results/compact_campaign_20261001/round2390/medium_primes.json'
    control_path=output.parent/'Benders_control.json';controls=json.loads(control_path.read_bytes())
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED
            or controls['status']!='ANY_Benders_positive_and_exact_negative_controls_passed'):
        raise ValueError('fresh epoch and licensed exact-cut controls required')
    saved=json.loads(source.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED:raise ValueError('prime proposal epoch changed')
    proposals=[p for r in saved['records'] for p in r['proposals'] if p['modulus']==53]
    if len(proposals)!=1:raise ValueError('one source-bound15-port53chart required')
    chart=canonical_chart(proposals[0]);started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:result=solve_chart(chart,env,seconds=100)
    report=dict(status='prime53_exact_conflict_ANY_Benders_complete',source_catalog_sha256=EXPECTED,
        source_proposals_sha256=sha(source),controls_sha256=sha(control_path),chart=chart,result=result,
        useful_candidate=None,catalog_mutated=False,seconds=time.monotonic()-started,
        scope='THIS15-port53decoderchart,ALLunitrepresentativechoicesinSATmaster. '
              'EachcutexactintegerFarkas;UNSATneedsindependentRUP. NoarbitrarymaxQorBigM. '
              'Integerpositivefullcube/GrayauditedandSTILLneedsindependentadmission.')
    if result['candidate'] is not None:
        candidate=output.parent/'private53.json';atomic_json(candidate,result['candidate'])
        report['useful_candidate']=dict(path=candidate.relative_to(ROOT).as_posix(),
            fingerprint=inverse_leaf_fingerprint(result['candidate']),metrics=metrics(result['candidate']),
            independent_admission_STILL_required=True)
    if sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('private Benders probe changed catalog')
    atomic_json(output,report)
    print('PRIME_ANY_BENDERS',result['status'],result['iterations_completed'],len(result['learned_conflicts']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--control',action='store_true');args=p.parse_args()
    (control if args.control else run)(args.output.resolve())
