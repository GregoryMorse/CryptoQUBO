"""Finish small residue-context residuals without losing archived native cuts."""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.active_context_cuts import compact
from compiler.local_pair_section_master import solve
from scripts.probe_paired_context_sections import unique_native_cuts
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def run(output):
    import gurobipy as gp
    validate_current_catalog()
    if output.exists():raise ValueError('fresh lossless continuation required')
    source=ROOT/'research_results/compact_campaign_20261001/round2516/paired.json';successful(source.parent,1367)
    saved=json.loads(source.read_bytes());chart=saved['chart']
    audit_source=source.parent/'independent_audit.json';checked=json.loads(audit_source.read_bytes())
    if checked['source_sha256']!=sha(source)or saved['source_catalog_sha256']!=EXPECTED:
        raise ValueError('independently audited arithmetic context source required')
    bank=unique_native_cuts([*saved['final_native_cut_bank'],
        *[c for r in saved['records']for c in r['result']['learned_conflicts']]])
    for c in bank:scalar_conflict(dict(chart=chart,care_words=c['proof']['zero_rows'],exact_farkas=c['proof']))
    report=dict(status='lossless_unit_context_continuation_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source),audit_source.relative_to(ROOT).as_posix():sha(audit_source)},
        chart=chart,chart_id=saved['chart_id'],records=[],candidate=None,catalog_mutated=False,
        coefficient_cap_before_feasibility=False,scope=saved['scope'],initial_archived_native_cuts=len(bank))
    started=time.monotonic()
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for semantic in([('left',8)],[('left',1)]):
            reduced=compact(chart,bank,paired=True,unit_context_bits=semantic)
            result=solve(chart,env,seconds=55,paired=True,unit_context_bits=semantic,
                         seed_conflicts=reduced['active_conflicts'])
            bank=unique_native_cuts([*bank,*result['learned_conflicts']])
            after=compact(chart,bank,paired=True,unit_context_bits=semantic)
            row=dict(context_axes=[],unit_context_bits=[list(v)for v in semantic],paired=True,
                     before_compaction={k:v for k,v in reduced.items()if k!='active_conflicts'},result=result,
                     after_compaction={k:v for k,v in after.items()if k!='active_conflicts'})
            report['records'].append(row)
            if result['candidate']is not None:
                p=result['candidate'];p['verification'],p['independent_scalar_audit']=audit(p);report['candidate']=p
            print('LOSSLESS_CONTEXT',semantic,reduced['archived_conflicts'],reduced['active_conflict_count'],
                  result['status'],after['exact_remaining_rules'],flush=True)
            atomic_json(output,report)
            if report['candidate']is not None:break
    report.update(status='lossless_unit_context_continuation_finished',seconds=time.monotonic()-started,
                  final_native_cut_bank=bank)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
