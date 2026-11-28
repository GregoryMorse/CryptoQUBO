"""Independently verify and publish only lexicographic contextual-leaf gains.

Keep shared and disjoint interfaces distinct. Archive replaced records, retain
offsets, and regenerate both text summaries. The strict disjoint maxQ2 catalog
is not changed by a maxQ2 SHARED core whose COPY bridge has coefficient3.
"""
from pathlib import Path
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,verify_shared_leaf,binary_unit_decoder_ports
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.generate_qubo_mod_cache import cache_entry,cache_entry_score
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def shared_rank(leaf):
    m=metrics(leaf)
    return (leaf['variables'],leaf['auxiliary_bits'],m['maxQ'],
            int(tuple(sorted(leaf['left_weights']))!=tuple(sorted(leaf['right_weights']))),
            m['nnz'],m['L1'])


def legacy_entry(record):
    # The compiler itself verifies the entire small source cube, contracts
    # every COPY port coefficientwise, checks all four offset-port faces,
    # enumerates both full residue interfaces and lifts EVERY actual zero.
    if not record['verification']['compositional_integer_proof']:
        raise ValueError('checked COPY composition required')
    problem=ExistentialModularMultiplicationProblem(record['modulus'],1,
        tuple(record['left_basis']),tuple(record['right_basis']))
    width=record['existing_variables'];witnesses=[]
    for word in record['verification']['all_zero_words']:
        bits=tuple((word>>i)&1 for i in range(width))
        witnesses.append((problem.residues(bits),bits,()))
    return cache_entry(problem,record['coefficients'],witnesses)


def main():
    directory=ROOT/'research_results/compact_campaign_20261001'
    campaigns={}
    for number in (260,261):
        data=json.loads((directory/f'round{number}/campaign_summary.json').read_text())
        if data['status']!='complete' or any(j['returncode'] for j in data['jobs']):
            raise ValueError('campaigns must be terminal, successful and retrieved')
        campaigns[str(number)]=data
    shared=json.loads(SHARED_CATALOG.read_text());main_cache=load_modular_cache()
    strict=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    strict_sha=hashlib.sha256(strict.read_bytes()).hexdigest()
    archive_path=directory/'round261/catalog_before_contextual_promotion.json'
    if not archive_path.exists():
        atomic_json(archive_path,dict(shared=[e for e in shared['entries'] if e['modulus'] in (512,1024)],
            main={str(p):main_cache[p,1,False] for p in (512,1024)},
            main_sha256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
            shared_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest()))
    archived=json.loads(archive_path.read_text())
    updates=[];shared_changed=False;main_changed=False
    for p in (512,1024):
        path=directory/f'round261/{p}_contextual.json';record=json.loads(path.read_text())
        if record['status']!='verified_finite_lift' or not record['all_matching_pairs_scored']:
            raise ValueError('complete finite comparison and positive certificate required')
        leaf=record['best_certificate'];leaf['verification']=verify_shared_leaf(leaf)
        leaf['metrics']=metrics(leaf)
        if leaf['auxiliary_bits'] or leaf['metrics']['maxQ']>2:
            raise ValueError('compact aux-free maxQ2 source required')
        binary_unit_decoder_ports(leaf,'right')
        copy=compile_copy_compositional_leaf(leaf)
        leaf.update(source_variables=copy['existing_variables'],
            equivalent_legacy_variables=copy['existing_variables'],
            source_campaign=str(path.relative_to(ROOT)).replace('\\','/'),
            source_campaign_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
            uniform_linear_recurrence_proved=False,global_minimality_proved=False)
        current=next(e for e in shared['entries'] if e['modulus']==p)
        baseline=next(e for e in archived['shared'] if e['modulus']==p)
        event=dict(modulus=p,old_shared_metrics=metrics(baseline),new_shared_metrics=metrics(leaf),
            old_shared_variables=baseline['variables'],new_shared_variables=leaf['variables'],
            shared_promoted=shared_rank(leaf)<shared_rank(baseline),main_promoted=False,
            full_shared_cube_assignments=1<<leaf['variables'],unit_pairs=leaf['verification']['unit_pairs'],
            copy_disjoint_variables=copy['existing_variables'],copy_disjoint_maxQ=copy['max_abs_coefficient'])
        if shared_rank(leaf)<shared_rank(current):
            shared['entries']=[leaf if e['modulus']==p else e for e in shared['entries']]
            shared_changed=True;event['shared_promoted']=True
        entry=legacy_entry(copy);key=(p,1,False)
        event.update(old_main_score=cache_entry_score(main_cache[key]),new_main_score=cache_entry_score(entry))
        if cache_entry_score(entry)<cache_entry_score(main_cache[key]):
            main_cache[key]=entry;main_changed=True;event['main_promoted']=True
        atomic_json(directory/f'round261/{p}_copy_disjoint.json',copy)
        updates.append(event)
    if shared_changed:atomic_json(SHARED_CATALOG,shared)
    write_shared_summary(shared)
    if main_changed:save_modular_cache(DEFAULT_MODULAR_CACHE,main_cache)
    if hashlib.sha256(strict.read_bytes()).hexdigest()!=strict_sha:
        raise AssertionError('strict disjoint maxQ2 catalog was unexpectedly changed')
    report=dict(format='cryptoqubo.compact-progress.v1',round=261,goal_status='active',
        useful_verified_catalog_changes=updates,
        current_main_JSON_SHA256=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest(),
        current_shared_JSON_SHA256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        current_maxQ2_JSON_SHA256=strict_sha,strict_disjoint_maxQ2_catalog_unchanged=True,
        shared_primary_entry_count=len(shared['entries']),main_entry_count=len(main_cache),
        shared_offsets_and_binary_controller_interfaces_independently_verified=True,
        archive_of_replaced_entries=str(archive_path.relative_to(ROOT)).replace('\\','/'),
        common_H5_ANF=dict(constant=1,pairs=((1,2),(0,3),(2,3),(0,4),(1,4)),
            interpretation='five_cycle_edge_parity_complement; exact32row identity'),
        contextual_two_gate_family=dict(physical_cell_pairs_scored_per_width=32,
            old_nonlinear_states_are_free_context=True,existing_quotient_synthesis_reused=True,
            not_a_new_general_synthesis_algorithm=True,not_an_allwidth_linear_recurrence=True),
        restricted_negative_results=dict(
            inherited512_one_state_affine_masks=512,inherited1024_one_state_affine_masks=4096,
            bare_five_input_two_state_any_model_numeric_infeasible=True,
            exact_UNSAT_certificate_exported=False,global_leaf_infeasibility_proved=False,
            no_timeout_is_treated_as_UNSAT=True),
        campaigns=campaigns,all_owned_batches_terminal=True,owned_running_campaigns=0,
        complete_results_and_logs_retrieved=True,
        maximum_sampled_aggregate_memory_bytes=max(d['peak_cgroup_bytes'] for d in campaigns.values()),
        minimum_system_available_bytes=min(d['minimum_system_available_bytes'] for d in campaigns.values()),
        enforced_aggregate_memory_bytes=16*2**30,enforced_high_memory_bytes=12*2**30,
        child_address_space_bytes=6*2**30,campaign_swap_max=0,workers=2,affinity_cores=6,
        execution_server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
        no_uniform_linear_compiler_yet=True,
        next_priority='First attack1024 at14 shared physical bits by releasing ONLY the two top correction-cell meanings of the new512 parent. Reconstruct its retained nonnegative256 parent polynomial from parent256 and apply the recorded512 complement gauge; verify full coefficient decomposition. This retained domain vanishes on ALL512 decoded-valid parent words (512 words versus256 old zeros), so all redundant top-pair representatives are available. On its1024 zero words times one new state, run phase-specific unbounded ANY zero-face LPs (select the old top-pair branch using the known next majority functions), then a bounded-duration native joint-affine ANY master if needed. Repair outside the retained low domain with an exact integer parent multiplier and independently audit the complete1024 cube. This is a2048-row local relational resynthesis, not another blind full-cube MILP. The complete one-state fixed-old-chart scans did NOT test these released representatives. Secondary: continue from freshly improved parents to the predicted three-cell2048 lift, scoring exact zero-chart gauges when the core exceeds14bits. Appending every historical majority remains quadratic; no O(r) claim without collective state retirement.')
    atomic_json(directory/'catalog_progress_round261.json',report)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',
        current_main_JSON_SHA256=report['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=report['current_shared_JSON_SHA256'],
        round260_to261_progress_artifact='catalog_progress_round261.json',
        round260_to261_closeout=report,next_priority_after261=report['next_priority'],
        latest_state_compression_campaign_manifest='round261_manifest.json')
    atomic_json(ledger_path,ledger)
    print(dict(goal='active',updates=updates,peak_bytes=report['maximum_sampled_aggregate_memory_bytes']))


if __name__=='__main__':main()
