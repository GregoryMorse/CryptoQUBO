"""Audit a finite campaign certificate, promote lexicographic gains, close out.

Shared physical decoder cores are not disjoint radix catalog entries. Their
COPY realization must independently pass the compositional integer checks.
Archive replaced records, retain affine offsets, regenerate text companions,
and never mutate the strict disjoint maxQ2 catalog merely because a shared
core has maxQ2. This publisher does not claim a linear all-width compiler.
"""
from __future__ import annotations
import argparse
import copy
import hashlib
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,verify_shared_leaf,binary_unit_decoder_ports
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from scripts.publish_contextual_dyadic_lifts import shared_rank,legacy_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.disjoint_shared_inverse_leaf import compile_copy_compositional_leaf
from scripts.promote_round244_1024 import write_shared_summary
from scripts.polish_streaming_fixed_leaf import atomic_json


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def publish(source,output):
    directory=ROOT/'research_results/compact_campaign_20261001';campaigns={}
    for number in (262,263):
        data=json.loads((directory/f'round{number}/campaign_summary.json').read_text())
        if data['status']!='complete' or any(j['returncode'] for j in data['jobs']):
            raise ValueError('all related campaigns must be terminal, successful, and retrieved')
        if any(int(data['limits'][key])!=value for key,value in
               (('memory.max',16*2**30),('memory.high',12*2**30),('memory.swap.max',0))):
            raise ValueError('campaign RAM protections not confirmed')
        campaigns[str(number)]=data
    record=json.loads(source.read_text())
    if record['status']!='verified_finite_lift':raise ValueError('positive independently auditable certificate required')
    leaf=copy.deepcopy(record['best_certificate']);p=int(leaf['modulus'])
    if p!=1024 or leaf['target']!=1 or leaf['auxiliary_bits']!=0:
        raise ValueError('this closeout promotes only the verified1024 inverse improvement')
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    binary_unit_decoder_ports(leaf,'right')
    copy_record=compile_copy_compositional_leaf(leaf);entry=legacy_entry(copy_record)
    leaf.update(source_variables=copy_record['existing_variables'],
        equivalent_legacy_variables=copy_record['existing_variables'],
        source_campaign=str(source.relative_to(ROOT)).replace('\\','/'),source_campaign_sha256=digest(source),
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        uniform_linear_recurrence_proved=False,global_minimality_proved=False)
    shared=json.loads(SHARED_CATALOG.read_text());cache=load_modular_cache();key=(p,1,False)
    current=next(e for e in shared['entries'] if e['modulus']==p)
    verify_shared_leaf(current)
    strict=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json';strict_sha=digest(strict)
    archive=directory/'round263/catalog_before_control_promotion.json'
    if not archive.exists():
        atomic_json(archive,dict(shared=current,main=cache[key],main_sha256=digest(DEFAULT_MODULAR_CACHE),
            shared_sha256=digest(SHARED_CATALOG)))
    baseline=json.loads(archive.read_text())
    shared_promoted=shared_rank(leaf)<shared_rank(current)
    main_promoted=cache_entry_score(entry)<cache_entry_score(cache[key])
    if shared_promoted:
        shared['entries']=[leaf if e['modulus']==p else e for e in shared['entries']]
        atomic_json(SHARED_CATALOG,shared)
    write_shared_summary(shared)
    if main_promoted:cache[key]=entry;save_modular_cache(DEFAULT_MODULAR_CACHE,cache)
    if digest(strict)!=strict_sha:raise AssertionError('strict disjoint maxQ2 catalog unexpectedly changed')
    atomic_json(directory/'round263/1024_control_copy_disjoint.json',copy_record)
    diagnostic=json.loads((directory/'zero_state1024_arithmetic_certificates.json').read_text())
    if not diagnostic['both_phase_difference_cases_exactly_contradict']:
        raise ValueError('exact fixed-family arithmetic diagnostic missing')
    fixed=json.loads((directory/'round263/new512_all_affine_chart14.json').read_text())
    targets={name:json.loads((directory/f'round263/{name}.json').read_text())
             for name in ('projected_14','projected_14_joint')}
    report=dict(format='cryptoqubo.compact-progress.v1',round=263,goal_status='active',modulus=p,
        old_shared_variables=baseline['shared']['variables'],new_shared_variables=leaf['variables'],
        old_shared_metrics=metrics(baseline['shared']),new_shared_metrics=metrics(leaf),
        shared_promoted=shared_promoted,main_promoted=main_promoted,
        old_main_score=cache_entry_score(baseline['main']),new_main_score=cache_entry_score(entry),
        disjoint_variables=copy_record['existing_variables'],disjoint_maxQ=copy_record['max_abs_coefficient'],
        source_certificate=str(source.relative_to(ROOT)).replace('\\','/'),
        full_shared_cube_assignments=1<<leaf['variables'],unit_pairs=leaf['verification']['unit_pairs'],
        copied_leaf_compositional_integer_proof=copy_record['verification']['compositional_integer_proof'],
        current_main_JSON_SHA256=digest(DEFAULT_MODULAR_CACHE),current_shared_JSON_SHA256=digest(SHARED_CATALOG),
        current_maxQ2_JSON_SHA256=strict_sha,strict_disjoint_maxQ2_catalog_unchanged=True,
        exact13_variable_arithmetic_obstruction_scope=diagnostic['scope'],
        exact13_variable_fixed_family_contradictions=True,global_minimality_proved=False,
        projected_semantic_rows=256,unprojected_semantic_rows=1024,projected_coefficient_variables=67,
        new512_complete_old_chart_phases_tested=fixed['phases_tested'],
        new512_complete_old_chart_scan_finished=fixed['completed_all_affine_phase_masks'],
        new512_fixed_chart_exact_UNSAT_exported=False,
        fourteen_variable_joint_decisions={name:dict(status=d['status'],stages=d['stages']) for name,d in targets.items()},
        no_timeout_is_treated_as_UNSAT=True,no_allwidth_linear_compiler_yet=True,
        campaigns=campaigns,all_owned_batches_terminal=True,owned_running_campaigns=0,
        complete_results_and_logs_retrieved=True,
        maximum_sampled_aggregate_memory_bytes=max(d['peak_cgroup_bytes'] for d in campaigns.values()),
        minimum_system_available_bytes=min(d['minimum_system_available_bytes'] for d in campaigns.values()),
        enforced_aggregate_memory_bytes=16*2**30,enforced_high_memory_bytes=12*2**30,
        child_address_space_bytes=6*2**30,campaign_swap_max=0,workers=2,affinity_cores=6,
        execution_server='157.181.172.78',forbidden_server_never_used='157.181.172.80',
        next_priority='Do not lengthen the unresolved14-bit MILPs. Preserve all32 equal-width physical512 two-cell charts, not only the coefficient-best parent, in a verified research portfolio. Test each distinct parent with the cheap complete affine one-state chart LP scan, with zero-state exact arithmetic pruning first. Literal-phase/shear variants preserve the parent residue relation but can change the next carry, so the coefficient-best parent need not minimize child variables. Also expand projected representative-face seeds to all two-input Boolean functions, not just coordinate/Maj3 branches. Secondary finite catalog target: the three-cell2048 lift from the new1024 parent, with gauge scoring beyond14core bits explicitly bounded; appending every historical state is still quadratic, not a linear proof.')
    atomic_json(output,report)
    ledger_path=directory/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-04',goal_status='active',
        current_main_JSON_SHA256=report['current_main_JSON_SHA256'],
        current_shared_decoder_JSON_SHA256=report['current_shared_JSON_SHA256'],
        round262_to263_progress_artifact=str(output.relative_to(directory)).replace('\\','/'),
        round262_to263_closeout=report,next_priority_after263=report['next_priority'],
        latest_state_compression_campaign_manifest='round263_manifest.json')
    atomic_json(ledger_path,ledger)
    print(json.dumps({k:report[k] for k in ('goal_status','shared_promoted','main_promoted','old_shared_metrics',
        'new_shared_metrics','old_main_score','new_main_score','maximum_sampled_aggregate_memory_bytes')}))
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=ROOT/'research_results/compact_campaign_20261001/round263/control_15_seed.json')
    parser.add_argument('--output',type=Path,default=ROOT/'research_results/compact_campaign_20261001/catalog_progress_round263.json')
    args=parser.parse_args();publish(args.source.resolve(),args.output.resolve())
