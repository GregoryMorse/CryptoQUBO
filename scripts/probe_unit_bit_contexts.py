"""Arithmetic-residue selector contexts, not additional physical QUBO bits.

The complete native validity set and both affine readouts remain unchanged.
Only the rule selecting one native zero per unit changes. Fresh full-cube
integer verification is still necessary; a selector model is not a leaf.
"""
from pathlib import Path
import argparse
from itertools import combinations
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.context_cut_screen import screen
from compiler.local_pair_section_master import solve
from compiler.lazy_coefficient_polish import polish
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
    if output.exists():raise ValueError('fresh arithmetic selector-context experiment required')
    base=ROOT/'research_results/compact_campaign_20261001';source=base/'round2514/paired.json'
    successful(source.parent,1365);saved=json.loads(source.read_bytes())
    audit_source=source.parent/'independent_audit.json';checked=json.loads(audit_source.read_bytes())
    if (saved['source_catalog_sha256']!=EXPECTED or checked['source_sha256']!=sha(source)
            or checked['status']!='contextual_oracles_independently_replayed'):
        raise ValueError('independently replayed closed physical contexts required')
    chart=saved['chart'];bank=saved['final_native_cut_bank'];started=time.monotonic();deadline=started+235
    for c in bank:scalar_conflict(dict(chart=chart,care_words=c['proof']['zero_rows'],exact_farkas=c['proof']))
    report=dict(status='arithmetic_unit_context_screen_running',source_catalog_sha256=EXPECTED,
        sources={source.relative_to(ROOT).as_posix():sha(source),audit_source.relative_to(ROOT).as_posix():sha(audit_source)},
        chart=chart,chart_id=saved['chart_id'],single_contexts=[],pair_contexts=[],records=[],candidate=None,
        physical_variables=chart['variables'],selector_contexts_are_NOT_new_physical_variables=True,
        coefficient_cap_before_feasibility=False,catalog_mutated=False,
        scope='ONLYone/two decoded odd-unit residue-bit selector predicates on THIS16-variable chart. '
              'Predicates choose care words; they are not nonlinear decoders, physical gates, or QUBO certificates.')
    features=[(side,j)for side in('left','right')for j in range(1,chart['modulus'].bit_length()-1)]
    seen={};queue=[]
    for feature in features:
        r=screen(chart,[],[c['proof']for c in bank],paired=True,unit_context_bits=[feature],model_cap=1)
        report['single_contexts'].append(r)
        if r['selector_partition_key']not in seen:
            seen[r['selector_partition_key']]=r
            if r['surviving_rules_count_exact']:queue.append(([feature],r))
    # A bounded two-predicate follow-up is considered only if every single
    # arithmetic predicate has already been excluded by the native cut bank.
    if not queue:
        for a,b in combinations(features,2):
            r=screen(chart,[],[c['proof']for c in bank],paired=True,unit_context_bits=[a,b],model_cap=1)
            report['pair_contexts'].append(r)
            if r['selector_partition_key']not in seen:
                seen[r['selector_partition_key']]=r
                if r['surviving_rules_count_exact']:queue.append(([a,b],r))
    queue.sort(key=lambda item:(item[1]['surviving_rules_count_exact'],item[1]['possible_local_rules'],item[0]))
    report['selected_unit_contexts']=[bits for bits,_r in queue[:6]]
    atomic_json(output,report)
    print('UNIT_CONTEXT_SCREEN',len(features),len(seen),len(queue),report['selected_unit_contexts'],flush=True)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for semantic,_old in queue[:6]:
            if deadline-time.monotonic()<4:break
            before=screen(chart,[],[c['proof']for c in bank],paired=True,unit_context_bits=semantic,model_cap=1)
            if not before['surviving_rules_count_exact']:continue
            result=solve(chart,env,seconds=min(30,deadline-time.monotonic()-1),paired=True,
                         unit_context_bits=semantic,seed_conflicts=bank)
            row=dict(context_axes=[],unit_context_bits=[list(v)for v in semantic],paired=True,before=before,result=result)
            report['records'].append(row);bank=unique_native_cuts([*bank,*result['learned_conflicts']])[-1024:]
            if result['candidate']is not None:
                point=result['candidate'];point['verification'],point['independent_scalar_audit']=audit(point)
                if deadline-time.monotonic()>8:
                    refined=polish(point,env,seconds=7);row['polish']=refined;point=refined['candidate']
                point['verification'],point['independent_scalar_audit']=audit(point);report['candidate']=point
            print('UNIT_CONTEXT_ORACLE',semantic,result['status'],result['iterations_completed'],flush=True)
            atomic_json(output,report)
            if report['candidate']is not None:break
    report.update(status='arithmetic_unit_context_search_finished',seconds=time.monotonic()-started,final_native_cut_bank=bank)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
