"""Change the zero-section quantifier, not the coefficient cap, at p=53."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import EXPECTED
from scripts.probe_small_NAE_merge_charts import canonical_chart
from scripts.audit_small_chart_ANY_obstructions import audit_chart
from scripts.probe_small_chart_ANY_sections import solve_ANY
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    control_path=output.parent/'ANY_control.json';control=json.loads(control_path.read_bytes())
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED
            or control['status']!='free9_unbounded_ANY_control_passed'):
        raise ValueError('fresh catalog and independently replayed ANY positive control required')
    source=ROOT/'research_results/compact_campaign_20261001/round2390/medium_primes.json'
    prior=json.loads(source.read_bytes())
    if prior['source_catalog_sha256']!=EXPECTED:raise ValueError('source prime chart changed')
    proposals=[p for r in prior['records'] for p in r['proposals'] if p['modulus']==53]
    if len(proposals)!=1:raise ValueError('one source-bound15-port53chart required')
    chart=canonical_chart(proposals[0]);started=time.monotonic()
    report=dict(status='prime53_ANY_running',source_catalog_sha256=EXPECTED,source_proposals_sha256=sha(source),
        source_control_sha256=sha(control_path),mandatory_relaxation=None,ANY_result=None,useful_candidate=None,
        catalog_mutated=False,scope='THIS15port53decoderchart,ANYvalidunitwitnesses,nocoefficientcap. '
            'SearchselectorsareNOTphysicalauxiliaries. Everypositiveintegerfullcube/Grayverified;timeoutnotinfeasibility.')
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1,'MIPFocus':1}) as env:
        mandatory=audit_chart(chart,env);report['mandatory_relaxation']=mandatory;atomic_json(output,report)
        print('PRIME53_ANY_PREFLIGHT',mandatory['status'],mandatory['singleton_unit_groups'],flush=True)
        if mandatory['status']=='mandatory_zeros_relaxation_feasible_NOT_an_encoding':
            result=solve_ANY(chart,env,seconds=30);report['ANY_result']=result
            if result['candidate'] is not None:
                point=result['candidate'];path=output.parent/'private53.json';atomic_json(path,point)
                report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=point['variables'],
                    fingerprint=inverse_leaf_fingerprint(point),metrics=metrics(point),independent_admission_STILL_required=True)
            print('PRIME53_ANY',result['status'],result['numeric_status'],result['solutions'],flush=True)
    report.update(status='verified_private53_ANY_gain_NEEDS_independent_admission' if report['useful_candidate'] else
        'prime53_ANY_no_verified_gain_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private ANY probe changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
