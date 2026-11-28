"""Use the now-fast lazy LP as the ANY-representative Benders subproblem."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_any_chart import solve_chart
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.refreshed_count_source import EXPECTED
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics


def run(output):
    import gurobipy as gp
    source=ROOT/'research_results/compact_campaign_20261001/round2418/lazy59.json';saved=json.loads(source.read_bytes())
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or saved['source_catalog_sha256']!=EXPECTED
            or len(saved['records'])!=3 or any(r['exact_farkas'] is None for r in saved['records'])):
        raise ValueError('fresh epoch and three exactly verified lazy59 section seeds required')
    started=time.monotonic();report=dict(status='lazy59_ANY_running',source_catalog_sha256=EXPECTED,
        source_fixed_section_sha256=sha(source),records=[],useful_candidates=[],catalog_mutated=False,
        scope='THREE17-port59decodercharts,ANYunitwitnesses. SeedandnewcutsexactlyverifiedFarkas;'
              'UNSATneedsindependentRUP. Nogenericprimeorminimalityclaim. Noarbitrarycoefficientcap.')
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        for old in saved['records']:
            result=solve_chart(old['chart'],env,seconds=35,seed_proofs=[old['exact_farkas']]);report['records'].append(result)
            if result['candidate'] is not None:
                leaf=result['candidate'];path=output.parent/f'private59_{len(report["useful_candidates"])}.json';atomic_json(path,leaf)
                report['useful_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),variables=leaf['variables'],
                    fingerprint=inverse_leaf_fingerprint(leaf),metrics=metrics(leaf),independent_admission_STILL_required=True))
            atomic_json(output,report)
            print('LAZY_ANY59',result['status'],result['iterations_completed'],len(result['learned_conflicts']),flush=True)
    report.update(status='verified_private59_ANY_NEEDS_admission' if report['useful_candidates'] else
        'lazy59_ANY_no_verified_gain_NOT_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private lazy ANY changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
