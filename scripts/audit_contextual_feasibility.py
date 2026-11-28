"""Independent scalar/native replay and exact residual contextual-rule counts.

This audit does not invoke a coefficient optimizer. A surviving matching
rule is unresolved, not a QUBO. A zero residual count excludes only that
particular paired local-context family on the source-bound decoder.
"""
from pathlib import Path
import argparse
from datetime import datetime,timezone
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.context_cut_screen import screen
from compiler.local_pair_section_master import prepare,chosen_words,local_clause
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.admit_witness_orbit_gains import successful
from scripts.admit_real_coordinate_gains import audit as audit_candidate
from scripts.audit_mandatory_ANY_exclusions import scalar_groups
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha


def run(source,output):
    validate_current_catalog();successful(source.parent,1361)
    if output.exists():raise ValueError('fresh independent contextual audit required')
    data=json.loads(source.read_bytes())
    if data['source_catalog_sha256']!=EXPECTED:raise ValueError('current source epoch required')
    for name,digest in data['sources'].items():
        if sha(ROOT/name)!=digest:raise ValueError('context experiment source file changed')
    chart=data['chart'];p0=prepare(chart);scalar=scalar_groups(chart)
    if scalar['groups']!=p0['groups']:raise ValueError('entire native scalar and vector unit groups disagree')
    checked={};record_audits=[]
    def check(proof):
        key=json.dumps(proof,sort_keys=True,separators=(',',':'))
        if key not in checked:
            checked[key]=scalar_conflict(dict(chart=chart,care_words=proof['zero_rows'],exact_farkas=proof))
        return key
    for row in data['records']:
        result=row['result'];contexts=row['context_axes'];semantic=row.get('unit_context_bits',[])
        p=prepare(chart,contexts,paired=True,unit_context_bits=semantic)
        if (not row['paired']or not result['paired_section']or result['context_axes']!=contexts
                or result.get('unit_context_bits',[])!=semantic
                or result['possible_local_rules']!=p['possible_local_rules']or result['axes']!=p['axes']):
            raise ValueError('source context scope or paired matching changed')
        for iteration in result['iterations']:
            positive={p['variables'][v]for v in iteration['selected_local_patterns']}
            words=chosen_words(p,positive);flip=(1<<chart['variables'])-1
            if set(words)!={w^flip for w in words}:raise ValueError('reported section is not complement paired')
            fixed=iteration['result']
            if fixed['care_words']!=words:raise ValueError('fixed oracle is not bound to its selected matching rule')
            if fixed['exact_farkas']is not None:
                if not set(fixed['exact_farkas']['zero_rows'])<=set(words):raise ValueError('fixed conflict uses an unselected zero')
                check(fixed['exact_farkas'])
            if fixed['candidate']is not None:audit_candidate(fixed['candidate'])
        for cut in result['learned_conflicts']:
            check(cut['proof'])
            if cut['clause']!=local_clause(p,cut['proof']['zero_rows'],cut['proof']):
                raise ValueError('native certificate was not reprojected into the actual context')
        residual=screen(chart,contexts,[c['proof']for c in result['learned_conflicts']],paired=True,model_cap=1,
                        unit_context_bits=semantic)
        if result['status']=='THIS_decoder_ALL_LOCAL_cell_rules_exactly_infeasible'and residual['surviving_rules_count_exact']:
            raise ValueError('claimed local closure has surviving exact matching rules')
        record_audits.append(dict(context_axes=contexts,unit_context_bits=semantic,status=result['status'],
            possible_rules=p['possible_local_rules'],fresh_oracle_calls=result['iterations_completed'],
            initial_native_cuts=result['initial_checked_cuts'],final_native_cuts=len(result['learned_conflicts']),
            exact_residual_rules=residual['surviving_rules_count_exact'],exact_rule_count_audit=residual))
    for cut in data['final_native_cut_bank']:check(cut['proof'])
    # Reuse the FINAL bank on every tested context to expose transfer of fresh
    # contextual information. Zero here is an exact restricted-family result.
    proofs=[c['proof']for c in data['final_native_cut_bank']]
    transferred=[dict(context_axes=row['context_axes'],unit_context_bits=row.get('unit_context_bits',[]),
                      screen=screen(chart,row['context_axes'],proofs,paired=True,model_cap=1,
                                    unit_context_bits=row.get('unit_context_bits',[])))
                 for row in data['records']]
    arithmetic_screens=[]
    for old in data.get('single_contexts',[]):
        semantic=old['unit_context_bits']
        arithmetic_screens.append(screen(chart,[],proofs,paired=True,model_cap=1,unit_context_bits=semantic))
    receipt=json.loads((source.parent/'campaign_summary.json').read_bytes())
    events=dict(line.split()for line in receipt['final_memory_events'].splitlines())
    if any(int(events.get(k,0))for k in('oom','oom_kill','oom_group_kill')):raise ValueError('campaign had an OOM event')
    if (int(receipt['limits']['memory.max'])>5*(1<<30)or receipt['limits']['memory.swap.max']!='0'
            or len(receipt['affinity'])>2):raise ValueError('declared conservative resource guard changed')
    candidate=data['candidate'];candidate_audit=audit_candidate(candidate)if candidate is not None else None
    report=dict(status='contextual_oracles_independently_replayed',timestamp_UTC=datetime.now(timezone.utc).isoformat(),
        source=source.relative_to(ROOT).as_posix(),source_sha256=sha(source),source_catalog_sha256=EXPECTED,
        chart_id=data['chart_id'],modulus=chart['modulus'],variables=chart['variables'],
        scalar_native_assignments=scalar['assignments'],unit_groups=len(scalar['groups']),
        unique_exact_native_Farkas_proofs_replayed=len(checked),records=record_audits,
        final_bank_transfer_screens=transferred,all_declared_single_unit_context_residuals=arithmetic_screens,
        candidate_audit=candidate_audit,
        new_catalog_entries=0,catalog_admission_performed=False,uniform_linear_compiler_proved=False,
        global16_variable_infeasibility_claimed=False,goal_remains_active=True,
        previous_goal_turn_classification='no_progress_conceptual_answer_only',
        this_goal_turn_classification='progress_fresh_exact_contextual_feasibility_evidence',
        resource_receipt=dict(source_sha256=sha(source.parent/'campaign_summary.json'),
            hard_memory_bytes=int(receipt['limits']['memory.max']),peak_cgroup_bytes=receipt['peak_cgroup_bytes'],
            child_address_space_bytes=receipt['child_address_space_bytes'],affinity=receipt['affinity'],
            swap_limit_bytes=0,OOM_events=events,CPU_quota_enforced=receipt['limits']['cpu.max']is not None),
        scope='Only the source decoder and declared paired context matching rules. Surviving rules are NOT QUBOs.')
    validate_current_catalog();atomic_json(output,report)
    lines=['Fresh coefficient-oracle evidence, not an asymptotic fit.',
           f'Modulus {chart["modulus"]}, physical variables {chart["variables"]}, source decoder {data["chart_id"]}.',
           f'Independent entire-cube scalar unit census: {scalar["assignments"]} assignments, {len(scalar["groups"])} unit groups.',
           f'Exact native Farkas identities replayed: {len(checked)}.',
           'Context axes | family rules | fresh fixed-section oracles | residual after final shared native bank']
    for row,transfer in zip(record_audits,transferred):
        lines.append(f'{row["context_axes"] or row["unit_context_bits"]} | {row["possible_rules"]} | {row["fresh_oracle_calls"]} | {transfer["screen"]["surviving_rules_count_exact"]}')
    lines.extend(['Survivors are unresolved, not certificates of feasibility.',
                  'Zero survivors excludes only the indicated paired local-context family, not all 16-variable encodings.',
                  'No automatic catalog promotion; no uniform linear construction proved. Goal remains active.'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('EXACT_CONTEXTUAL_AUDIT',len(checked),[(r['context_axes'],r['screen']['surviving_rules_count_exact'])for r in transferred],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output.resolve())
