"""Record the tested compiler routes without promoting unresolved searches."""
from pathlib import Path
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    audit=json.loads((D/'round594/audit.json').read_text())
    terminal=json.loads((D/'round594/campaign_summary.json').read_text())
    if terminal['status']!='complete' or any(j['returncode'] for j in terminal['jobs']):raise ValueError('final audit not successful and terminal')
    expected={
        'qubo_mod_n_eq_k.json':'7a5f63df15d803e8ccfb941f445ed17a1681bde618af0e5ca8b180297402c7d7',
        'qubo_mod_n_eq_k_maxQ2.json':'b3590ed900026d28fecd5e5d1f6a6638ea25741d5e94254158bf6732b486efd9',
        'qubo_mod_n_eq_k_shared_decoders.json':'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f'}
    hashes={name:hashlib.sha256((ROOT/'sat_qubo/data'/name).read_bytes()).hexdigest() for name in expected}
    if hashes!=expected:raise ValueError('an authoritative catalog changed during this no-promotion campaign')
    cache=load_modular_cache();reject_inefficient_entries(cache)
    if cache_entry_score(cache[8192,1,False])[:3]!=(42,0,16):raise ValueError('current frontier mismatch')
    prime=[]
    for p in (53,59,61,71,73,79):
        data=json.loads((D/f'round587/prime{p}.json').read_text())
        if data['status']!='verified_source_only' or data['best_score']!=data['baseline_score']:
            raise ValueError('unexpected prime improvement needs independent promotion')
        prime.append(dict(prime=p,variables=data['variables'],maxQ=data['baseline_score'][0],
            numeric_fixed_selected_chart_continuous_optimum=data['numeric_continuous_bound'],
            seconds=data['seconds'],all_other_radices_or_representatives_NOT_bounded=True))
    next_priority=(
        'Do not extrapolate 6r-C from the current prefix, repeat all parent-port gauge searches, '
        'or blindly rerun the same large ANY112 models. The latter remain resumable from round593 exact cuts, '
        'but had no field-feasible survivor. First test an ANCHORED collective retirement: retain ONE '
        'of the seven quarter states as an existing physical context, replace the other SIX by three quarter '
        'outputs, targeting39 counted ports at8192. This is not the already-tested context in the other18 '
        'coordinates. There are only seven anchor choices and72 uniform tables per anchor; run exact cube, '
        'unbounded field, then full semantic LP, with independent source/domain/count controls. '
        'Allow ANY representatives only for surviving anchored geometries, seed every compatible exact cut, '
        'and persist positive points before complete integer audits. No coefficient bound before feasibility. '
        'A future all-width result needs a reusable bounded boundary invariant, not just another searched leaf. '
        'For primes, change the radix/representative chart before more integer polishing: existing fixed-chart '
        'continuous optima are already large. No .80; maintain enforced aggregate RAM and CPU safeguards.')
    report=dict(format='cryptoqubo.compact-retirement-progress.v1',date='2026-10-23',goal_status='active',
        classification='no new catalog entry; new exact carry-gauge and state-retirement diagnostics, bounded-memory four-sum, and regression-verified DAG coupling repair',
        catalog_improvements=0,new_moduli=0,main_catalog_entries=len(cache),catalog_sha256=hashes,
        authoritative_frontier={str(n):cache_entry_score(cache[n,1,False]) for n in (128,256,512,1024,2048,4096,8192)},
        current8192=dict(variables=42,auxiliaries=0,maxQ=16,NNZ=188,couplers=147,unit_pairs=4096,
            proof='round578/projected8192_proof.json',inherited_publication_audit='round579/audit.json'),
        coefficient_alternative=dict(variables=44,maxQ=6,proof='round561/normalized8192_proof.json'),
        high_orbit_gauge=dict(identity='next carry changes by D*ell modulo inherited affine columns',
            D='((X-Y)/8) mod2, verified affine in the tested source charts',
            all_joint_shared_axes_and_left_only_migration_regimes_tested=True,
            next16384_all8migration_regimes_no_at_most_four_parallel_AND_Maj=True,
            bucketed_four_sum_exact_pair_coverage=True,bucket_memory_guard_resolved=True,
            other_relations_deeper_DAGs_and_new_state_meanings_NOT_excluded=True),
        depth_two=dict(actual4096_selected_six_majority_helpers_complete_no_four_gate_match=True,
            next8192_seeded_AND_helper_scan='deadline; NOT infeasible',
            unsorted_input_pair_couplings_bug_fixed_and_permutation_regression_tested=True,
            AND_NAND_output_literal_phases_and_acyclic_compositional_nonnegativity_tested=True),
        prime_fixed_chart_polish=prime,
        collective_retirement=dict(source_core=25,quarter_axes=[16,17,18,21,22,23,24],
            quarter_weights=[3,3,3,2,2,2,2],kept_core_coordinates=18,
            target_disjoint_variables=[37,38,39],uniform_tables=788,one_context_tables=3240,
            no_field_feasible_table=True,numeric_field_rejections_are_NOT_exact_certificates=True,
            ANY111phase0_exactly_excluded_ONLY_for_this_retained_window=True,
            ANY112phase0_and_phase1_unresolved=True,ANY112_full_semantic_LP_survivors=0,
            all_reported_exact_cuts_independently_replayed=audit['exact_native_word_certificates_replayed'],
            audit='round594/audit.json'),
        theorem_ledger=dict(parameter='r=log2(modulus)',
            observed_active_core=[4,6,9,12,16,20,25],
            same_prefix_fits_quadratic='floor((r-3)^2/4)+r+4 total counted ports for r7..13',
            six_variable_step_is_NOT_uniform_linear_family=True,
            current4096and8192_are_NOT_maxQ2=True,
            no_global_variable_radix_or_coefficient_lower_bound_claimed=True,
            uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
            no_new_range_embedding_or_annealing_claim=True),
        verification=dict(independent_audit='round594/audit.json',native_final_regressions_passed=44,
            local_final_regressions_passed=25,local_skipped=1,all_catalogs_unchanged=True),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all15campaigns_terminal=True,
            all_outputs_and_logs_retrieved=True,latest_owned_running_campaigns=0,
            peak_sampled_RAM=max(audit['peak_sampled_RAM'],terminal['peak_cgroup_bytes']),
            maximum_hard_cap_bytes=12*2**30,maximum_CPU_affinity=6,no_campaign_swap=True,
            no_memory_events=True,minimum_host_available_RAM=min(audit['minimum_host_available_RAM'],terminal['minimum_system_available_bytes'])),
        next_priority=next_priority)
    atomic_json(D/'round580_594_progress.json',report)
    text=(
        'COMPACT COMPILER RESEARCH, 2026-10-23\n'
        'No new verified catalog entry this round. Current8192:42 variables,0aux,maxQ16,188NNZ/147couplers.\n'
        '44variables/Q6 retained separately. Catalogs unchanged byte-for-byte.\n'
        'Counted frontiers1024/2048/4096/8192:26/31/36/42,with maxQ2/3/6/16.\n'
        'This prefix ALSO fits a quadratic state-count law;6r-C remains an open compiler target.\n'
        'Carry-aware high-orbit radix freedoms verified and searched jointly; bounded-memory exact4-XOR removes the prior pair-table guard.\n'
        'No four-parallel-cell identity in tested joint gauges. Selected-helper depth-two4096 grammar also closes negative;next-width scan timed out.\n'
        'Collective7-to2/3/4 quarter-state retirement:788uniform +3240contextual tables,no field-feasible case.\n'
        'ANY local representatives:equal3-output case exact UNSAT in this window;two mixed-weight cases unresolved.\n'
        '7431 exact word-moment certificates independently replayed;scoped UNSAT additionally has independent RUP.\n'
        'Fixed-chart prime53/59/61/71/73/79 polish produced no exact improvement;numeric LPs already require large coefficients on those selected charts.\n'
        '44 final native tests passed;all15bounded campaigns terminal and retrieved;.78only,6CPUs maximum,peak sampledRAM<0.5GiB,no memory events.\n'
        'Next:retain one quarter-state anchor,replace remaining six collectively;test seven finite anchored geometries before another open-ended ANY continuation.\n')
    (D/'round580_594_progress.txt').write_text(text,encoding='utf-8')
    path=D/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(last_updated='2026-10-23',goal_status='active',latest_research_progress_artifact='round580_594_progress.json',
        latest_independent_proof_replay='round594/audit.json',latest_owned_running_campaigns=0,
        current_main_JSON_SHA256=hashes['qubo_mod_n_eq_k.json'],
        compact_retirement_closeout=dict(report='round580_594_progress.json',catalog_improvements=0,
            all_jobs_terminal_and_results_local=True,exact_cuts_replayed=7431,uniform_linear_compiler_proved=False),
        next_priority_after594=next_priority)
    atomic_json(path,ledger)
    print(dict(current8192=cache_entry_score(cache[8192,1,False]),new_entries=0,exact_cuts=7431,goal='active'),flush=True)
    return report


if __name__=='__main__':run()
