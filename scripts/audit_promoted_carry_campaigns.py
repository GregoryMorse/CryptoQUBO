"""Replay terminal finite carry constructions and parent-lookahead results."""
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.audit_quarter_family_campaign import check_producer
from scripts.audit_promoted_orbit_carry_chain import audit_step,replay
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.synthesize_promoted_carry_relation_cell import audit_cell,verify_parity_family


def run(root,output):
    records=[];positive=[]
    for path in sorted((root/'round465').glob('*.json')):
        saved=json.loads(path.read_text())
        if saved.get('format')!='cryptoqubo.promoted-orbit-parent-band.v1':continue
        producer=check_producer(root,465,path);audit=None
        if saved['status']=='finite_carry_identity':
            base=audited_active_core(saved['source']);audit=audit_step(base,saved['tiles'],saved['compiled_core'])
            positive.append(audit)
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=producer,status=saved['status'],audit=audit))
    for path in sorted((root/'round467').glob('chain*.json')):
        producer=check_producer(root,467,path);audit=replay(json.loads(path.read_text()))
        positive.extend(audit['steps'])
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=producer,audit=audit))
    for path in sorted((root/'round469').glob('portfolio*.json')):
        saved=json.loads(path.read_text());producer=check_producer(root,469,path)
        base=audited_active_core(saved['source']);audits=[];seen=set()
        for row in saved['records']:
            if row['index'] in seen:raise ValueError('duplicate parent branch in one shard')
            seen.add(row['index'])
            parent=audit_step(base,row['parent_tiles'],row['parent_compiled_core'])
            next_audit=None
            if row['status']=='verified_finite_two_step_chain':
                next_audit=audit_step(row['parent_compiled_core'],row['next_tiles'],row['next_compiled_core'])
                positive.append(next_audit)
            audits.append(dict(index=row['index'],parent_disjoint_variables=parent['disjoint_variables'],
                               parent_verified=True,next_audit=next_audit))
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=producer,
                            bounded_portfolio_count=saved['enumeration']['portfolio_count'],
                            records=audits,global_or_complete_tree_UNSAT=False))
    literal_keys=set();literal_assigned=0
    for path in sorted((root/'round471').glob('literals*.json')):
        saved=json.loads(path.read_text());producer=check_producer(root,471,path)
        literal_assigned+=saved['assigned_phase_tasks'];base=audited_active_core(saved['source'])
        for row in saved['tested']:
            key=(row['family'],row['phase_index'])
            if key in literal_keys:raise ValueError('duplicate physical literal task across shards')
            literal_keys.add(key)
            if row['status']=='verified_two_step_chain':
                audit_step(base,row['parent_tiles'],row['parent_compiled_core'])
                positive.append(audit_step(row['parent_compiled_core'],row['next_tiles'],row['next_compiled_core']))
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=producer,
                            literal_tasks_tested=len(saved['tested']),assigned=saved['assigned_phase_tasks'],
                            complete_finite_shard=len(saved['tested'])==saved['assigned_phase_tasks']))
    for number in (473,475):
        path=root/f'round{number}/windows8192.json'
        if not path.exists():continue
        saved=json.loads(path.read_text());producer=check_producer(root,number,path)
        from math import comb
        for row in saved['census']:
            if row['complete_fixed_width_scan'] and row['tested_windows']!=comb(20,row['inputs']-1):
                raise ValueError('completed fixed-input-width enumeration count is inconsistent')
            if row['derivative_rejections']+row['exact_pattern_span_tests']!=row['tested_windows']:
                raise ValueError('pruning and exact-test counts do not partition the tested windows')
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=producer,census=saved['census'],
                            QUBO_or_global_leaf_UNSAT_NOT_claimed=True))
    for number in (477,479):
        local=root/f'round{number}/relation8192.json'
        if not local.exists():continue
        saved=json.loads(local.read_text());producer=check_producer(root,number,local);checked=None
        if saved['integer_cell']:
            verify_parity_family(saved['numeric_parity_table'],saved['parity_particular'],saved['parity_kernel'])
            checked=audit_cell(saved['inputs'],saved['outputs'],tuple(saved['integer_cell']['coefficients']),
                               saved['numeric_parity_table'],saved['live_pattern_mask'])
            if checked is None:raise ValueError('reported local integer relation failed independent full cube replay')
        records.append(dict(path=local.relative_to(ROOT).as_posix(),producer=producer,
                            status=saved['status'],integer_local_relation_replayed=bool(checked),
                            global_leaf_NOT_yet_compiled=True))
    for path in sorted((root/'round485').glob('recompress*.json')):
        saved=json.loads(path.read_text());producer=check_producer(root,485,path)
        from scripts.recompress_promoted_carry_parent import cases
        from scripts.search_counted_half_state_merges import parity_case,replay_farkas
        source_path=ROOT/Path(saved['source_report']);_,base,groups=cases(source_path)
        expected=set(groups[saved['shard']::2]);seen=set();proofs=0
        for row in saved['records']:
            group=tuple(row['group'])
            if group not in expected or group in seen:raise ValueError('duplicate or out-of-scope new-parent parity case')
            seen.add(group);case=parity_case(base,group)
            if tuple(row['selected_words'])!=case['selected']:raise ValueError('new parity zero chart differs')
            proof=row['trial'].get('exact_proof')
            if row['trial']['status']=='exact_fixed_teacher_infeasible' and not proof:
                raise ValueError('new-parent negative without exact integer proof')
            if proof:replay_farkas(case,proof);proofs+=1
        records.append(dict(path=path.relative_to(ROOT).as_posix(),producer=producer,
                            new_parent_parity_exact_proofs=proofs,complete_finite_shard=seen==expected,
                            global_or_all_representatives_UNSAT=False))
    exported=root/'round487/disjoint4096.json'
    if exported.exists():
        saved=json.loads(exported.read_text());producer=check_producer(root,487,exported)
        from scripts.export_promoted_carry_leaf import run as export_again
        rebuilt=export_again(ROOT/Path(saved['source_report']),output.parent/'copy4096_replayed.json')
        for key in ('left_basis','right_basis','coefficients','existing_variables','max_abs_coefficient'):
            if json.loads(json.dumps(rebuilt['disjoint_leaf'][key]))!=saved['disjoint_leaf'][key]:
                raise ValueError('independent counted COPY re-export changed '+key)
        records.append(dict(path=exported.relative_to(ROOT).as_posix(),producer=producer,
                            independently_replayed_copy_export=True,
                            disjoint_variables=rebuilt['disjoint_leaf']['existing_variables'],
                            disjoint_maxQ=rebuilt['disjoint_leaf']['max_abs_coefficient']))
    result=dict(format='cryptoqubo.promoted-carry-campaign-independent-replay.v1',records=records,
                independently_replayed_finite_lifts=len(positive),
                verified_8192_or_larger_lifts=sum(p['modulus']>=8192 for p in positive),
                literal_tasks_checked=len(literal_keys),literal_tasks_assigned=literal_assigned,
                uniform_linear_compiler_proved=False,public_catalog_mutated=False,
                scope='Finite successful constructions are integer/composition-audited. Negative branch statuses do not prove global leaf infeasibility or a uniform size bound.')
    atomic_json(output,result)
    print({k:result[k] for k in ('independently_replayed_finite_lifts','verified_8192_or_larger_lifts')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT/'research_results/compact_campaign_20261001')
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.root.resolve(),a.output)
