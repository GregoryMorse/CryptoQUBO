"""Finish ONLY the35 untouched members of the archived retained-state grammar."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.lazy_fixed_chart_lp import solve_chart
from compiler.mandatory_witness_relaxation import solve_chart as mandatory
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.audit_mandatory_ANY_exclusions import audit_exclusion
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import metrics,inverse_leaf_fingerprint


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh retained-state residual completion required')
    source=ROOT/'research_results/compact_campaign_20261001/round2520/retained.json';successful(source.parent,1371)
    saved=json.loads(source.read_bytes());done={r['chart_id']for r in saved['records']}
    if saved['source_catalog_sha256']!=EXPECTED or saved['verified_candidates']or len(done)!=len(saved['records']):
        raise ValueError('same-epoch unique finite negative source required')
    todo=[p for p in saved['proposals']if p['chart_id']not in done];started=time.monotonic()
    report=dict(status='retained_state_residual_completion_running',source_catalog_sha256=EXPECTED,
        resume_source=source.relative_to(ROOT).as_posix(),resume_source_sha256=sha(source),
        previously_tested=len(done),declared_total=len(saved['proposals']),records=[],verified_candidates=[],
        catalog_mutated=False,scope=saved['scope'],coefficient_cap_before_feasibility=False)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for item in todo:
            chart=item['chart'];fixed=solve_chart(chart,env,seconds=1.2,exact_vertex=True,active_row_limit=16384)
            row=dict(chart_id=item['chart_id'],modulus=chart['modulus'],variables=chart['variables'],fixed_result=fixed)
            report['records'].append(row)
            if fixed['exact_farkas']is not None:row['independent_fixed_conflict']=scalar_conflict(fixed)
            relaxed=mandatory(chart,env,seconds=.5,seed_proof=fixed['exact_farkas']);row['mandatory_result']=relaxed
            if relaxed['status']=='ANY_decoder_excluded_by_mandatory_zero_conflict':
                row['independent_ANY_exclusion']=audit_exclusion(chart,relaxed)
            if fixed['candidate']is not None:
                p=fixed['candidate'];p['verification'],p['independent_scalar_audit']=audit(p)
                path=output.parent/f'private_residual_{p["modulus"]}_{len(report["verified_candidates"])}.json';atomic_json(path,p)
                report['verified_candidates'].append(dict(path=path.relative_to(ROOT).as_posix(),modulus=p['modulus'],
                    variables=p['variables'],metrics=metrics(p),fingerprint=inverse_leaf_fingerprint(p),
                    independent_admission_STILL_required=True))
            atomic_json(output,report)
    report.update(status='all_retained_state_grammar_members_tested',seconds=time.monotonic()-started,
                  total_tested=len(done)+len(report['records']),all_declared_geometries_tested=len(done)+len(report['records'])==len(saved['proposals']))
    validate_current_catalog();atomic_json(output,report)
    print('RETAINED_PORTFOLIO_COMPLETED',report['total_tested'],report['declared_total'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
