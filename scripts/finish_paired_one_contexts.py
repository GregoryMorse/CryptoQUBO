"""Continue only unresolved paired one-context rules from exact native cuts."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.context_cut_screen import screen
from compiler.local_pair_section_master import solve
from scripts.probe_paired_context_sections import unique_native_cuts
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh cut-preserving continuation required')
    source=ROOT/'research_results/compact_campaign_20261001/round2512/paired.json'
    successful(source.parent,1361);saved=json.loads(source.read_bytes())
    audit_source=source.parent/'independent_audit.json';checked=json.loads(audit_source.read_bytes())
    if (saved['source_catalog_sha256']!=EXPECTED or checked['source_sha256']!=sha(source)
            or checked['status']!='contextual_oracles_independently_replayed'):
        raise ValueError('source-bound independent native cut replay required')
    chart=saved['chart'];bank=saved['final_native_cut_bank'];started=time.monotonic()
    report=dict(status='paired_one_context_residual_continuation_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source),audit_source.relative_to(ROOT).as_posix():sha(audit_source)},
        chart=chart,chart_id=saved['chart_id'],records=[],candidate=None,catalog_mutated=False,
        coefficient_cap_before_feasibility=False,scope=saved['scope'])
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for contexts in([7],[8],[11]):
            before=screen(chart,contexts,[c['proof']for c in bank],paired=True,model_cap=1)
            result=solve(chart,env,seconds=25,context_axes=contexts,paired=True,seed_conflicts=bank)
            bank=unique_native_cuts([*bank,*result['learned_conflicts']])[-1024:]
            after=screen(chart,contexts,[c['proof']for c in result['learned_conflicts']],paired=True,model_cap=1)
            report['records'].append(dict(context_axes=contexts,paired=True,before=before,result=result,after=after))
            if result['candidate']is not None:
                point=result['candidate'];point['verification'],point['independent_scalar_audit']=audit(point)
                report['candidate']=point
            atomic_json(output,report)
            print('PAIRED_CONTEXT_RESIDUAL',contexts,before['surviving_rules_count_exact'],
                  result['status'],after['surviving_rules_count_exact'],flush=True)
            if report['candidate']is not None:break
    report.update(status='paired_one_context_continuation_finished',seconds=time.monotonic()-started,
                  final_native_cut_bank=bank)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
