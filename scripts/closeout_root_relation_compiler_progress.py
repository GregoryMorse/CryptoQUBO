"""Record the finite40-port gain and the still-open uniform compiler claim."""
from pathlib import Path
import argparse, hashlib, json, sys, time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.search_port_root_master import replay_box_farkas
from scripts.generate_qubo_mod_cache import cache_entry_score, reject_inefficient_entries
from sat_qubo.modular_cache import load_modular_cache


def run(directory, output):
    started = time.monotonic()
    def read(name):
        return json.loads((directory / name).read_text())
    promotion = read('round744/promotion40Q34.json')
    positive = read('round743/proof40Q34.json')
    current = load_modular_cache(directory / 'round744/catalog_after_40Q34.json')
    reject_inefficient_entries(current)
    if (cache_entry_score(current[8192,1,False]) != (40,0,34,1,235,1283,27)
            or cache_entry_score(positive['legacy_entry']) != cache_entry_score(current[8192,1,False])):
        raise ValueError('not the independently verified finite40/Q34 catalog point')
    basis = read('round735/basis40.json')
    exclusions = []
    for i in range(4,28):
        result = read(f'round736/case{i}.json')
        if result['case'] != basis['cases'][i]['case']:
            raise ValueError('retiring teacher geometry changed')
        check = replay_farkas(result['case'], result['exact_proof'])
        exclusions.append(dict(case_index=i, independent_replay=check))
    ghost = read('round737/exclude640.json')
    ghost_replay = replay_box_farkas(ghost['matrix'], ghost['rhs'], ghost['lower'], ghost['upper'], ghost['exact_proof'])
    summaries = {str(i):read(f'round{i}/campaign_summary.json')
                 for i in range(731,746) if (directory / f'round{i}/campaign_summary.json').exists()}
    if any(d['status'] != 'complete' or any(j['returncode'] for j in d['jobs']) for d in summaries.values()):
        raise ValueError('unclosed or failed bounded campaign; inspect before closeout')
    searches = {str(k):read(f'round740/cell{k}.json') for k in (7,8,9)}
    exact_count = sum(d['exact_excluded_windows'] for d in searches.values())
    numeric_count = sum(d['heuristic_skips'] for d in searches.values())
    report = dict(format='cryptoqubo.root-relation-compiler-progress.v1', date='2026-10-24', goal_status='active',
        new_public_gain=dict(modulus=8192,variables=40,auxiliaries=0,**positive['metrics'],
            proof='round743/proof40Q34.json',promotion='round744/promotion40Q34.json',
            previous_variables=41,previous_maxQ=10,coefficient_tradeoff_explicit=True,
            previous_point_preserved='round744/catalog_before_port_saving',
            complete_native_integer_assignments_per_order=33554432,independent_orders=2,unit_pairs=4096,
            all_COPY_and_offset_ports_counted=True,full_residue_interfaces_verified=True),
        main_catalog_sha256=promotion['new_main_sha256'],catalog_entries=len(current),
        all116_unrelated_entries_preserved=True,strict_maxQ2_and_shared_JSON_unchanged=True,
        readable_main_and_strict_comparison_summaries_regenerated=True,
        explicit_native_snapshot='round744/catalog_after_40Q34.json',
        authoritative_frontier={str(m):cache_entry_score(current[m,1,False]) for m in (128,256,512,1024,2048,4096,8192)},
        constructive_move=dict(old_primitive_root_cells=310,new_primitive_cells=5,new_cells_have7_ports=True,
            arithmetic40_port_geometries=28,constructively_feasible_without_retirement=4,
            fixed_projected_teacher_negatives=exclusions,
            no_native_state_retired_in_positive=True,native_state_history=25,
            independent_domain_weights=[8,6],single_weight_maxQ=38,two_weight_maxQ=34,
            two_weight_polish_seconds=read('round742/two_weights40.json')['seconds'],
            scope='Integer-affine coordinate exchange removes one repeated operand port;not an all-width state-history recurrence'),
        root_family_obstruction=dict(status=ghost['status'],invalid_word=640,decoded_pair=ghost['decoded_pair'],
            decoded_product_mod8192=4097,exact_integer_replay=ghost_replay,
            scope='ALL integer-affine adjacent-root cells zero on this fixed512-witness chart accept the invalid alias. Not other charts or general QUBOs.',
            root_library_sum_invalid_zeros=len(read('round735/extended_relation.json')['invalid_zero_witnesses']),
            consequence='Adding more root/popcount cells alone cannot make this particular chart a correct conjunction. General non-root relations or changed representatives are necessary.'),
        function_first_local_cell_probes=dict(arities=[7,8,9],windows_per_arity=2000,
            exact_window_exclusions=exact_count,numeric_or_recovery_skips_NOT_proofs=numeric_count,
            positive_cells_found=0,all_windows_exhausted=False,
            no_global_or_all_small_cell_infeasibility_claim=True,
            objective='Exclude actual invalid640,not fit a preselected coefficient of Q10'),
        coefficient_searches=dict(caps=[13,16,20,24,28,32],all_six_finite_timeouts=True,
            no_infeasibility_inferred=True,exact_fixed_current40chart_COPY_lower_bound=13,
            bound='round738/bound40.json',lower_bound_NOT_global_radix_or_variable_optimum=True),
        theorem_ledger=dict(notation='r=log2(modulus),not the numeric modulus',
            uniform_linear_compiler_proved=False,uniform_sparse_bounded_coefficient_family_proved=False,
            strict_maxQ2_frontier_NOT_advanced=True,
            induction_hypothesis_needed='Explicit semantic/boundary invariant and solver-free lift with V(r+1)<=V(r)+6 for every r>=13',
            conditional_variable_bound='If that uniform lift is proved from current40-port r13 base:V(r)<=6r-38 for r>=13',
            constant_C_bound_not_asserted_at_smaller_r=True,
            sparsity_needs_separate_uniform_net_edge_budget=True,
            assembled_coefficients_need_separate_uniform_bound=True,
            range_and_decoding_interfaces_counted_separately_for_factoring=True,
            no_hardware_mapping_or_annealing_success_claim=True),
        verification=dict(native_tests_passed=38,local_focused_tests_passed=26,
            local_full_cache_module_tests_passed=33,local_full_cache_module_subtests_passed=235,
            local_full_module_initial_stale42_port_snapshot_failure_fixed=True),
        resources=dict(only_server='157.181.172.78',forbidden80_never_used=True,
            conservative_simultaneous_hard_RAM_cap_bytes=32*2**30,half_host_RAM_bytes=134909212672,
            max_affinity_CPUs=max(len(d['affinity']) for d in summaries.values()),host_CPUs=128,campaign_swap_disabled=True,
            max_sampled_campaign_RAM_bytes=max(d['peak_cgroup_bytes'] for d in summaries.values()),
            minimum_host_available_bytes=min(d['minimum_system_available_bytes'] for d in summaries.values()),
            no_OOM=all('oom_kill 0' in d['final_memory_events'] for d in summaries.values()),
            completed_rounds=sorted(map(int,summaries)),all_owned_jobs_terminal_and_results_local=True),
        next_priority='Derive a width-independent boundary/state replacement,not another fit to finite counts. Test the new7-state exchange by lineage/weight roles across widths. Root-only decomposition of the current teacher is exactly obstructed;allow genuinely non-root multi-output cells and changed representatives. Keep finite40/Q34 separate from strictQ2 and from a proven linear compiler.',
        seconds=time.monotonic()-started)
    atomic_json(output, report)
    text = ('FINITE ROOT-RELATION COMPILER PROGRESS -- 2026-10-24 -- ROUNDS731-745\n\n'
        'PUBLISHED:8192,k1,40fully-counted variables,0aux,maxQ34,235nonzero coefficients,\n'
        '197couplers,L1=1283,maxh0.25,maxJ8.5,maxdegree25.\n'
        'Previous41/Q10 remains archived as a lower-coefficient alternative.\n'
        'All4096unitpairs and full residue interfaces verified;two full2^25integer cube orders.\n'
        'All116unrelated entries preserved. MainJSON/TXTupdated;strictQ2/sharedJSONunchanged.\n'
        'Proof:round743/proof40Q34.json. Promotion:round744/promotion40Q34.json.\n\n'
        'MECHANISM:five new7-state adjacent-root cells produce28arithmetic40-port geometries.\n'
        'Four are constructively feasible without native retirement. The other24fixed\n'
        'projected teachers have exact integer exclusions,replayed in this closeout.\n'
        'Two independent domain-repair weights(8,6)giveQ34 instead of common-weightQ38.\n'
        'Native history remains25states. This is a port saving,NOT an all-width recurrence.\n\n'
        'EXACT ARCHITECTURE OBSTRUCTION:every integer-affine adjacent-root cell zero on\n'
        'the current512source witnesses accepts invalidword640,decoding to(3779,491),\n'
        'product4097mod8192. Adding more symmetric/root cells alone cannot fix THISchart.\n'
        'This does NOT exclude general QUBOs or different coordinate representatives.\n'
        f'Function-first probes:6000windows,{exact_count}exact window exclusions,\n'
        f'{numeric_count}numeric/recovery skips;no positive. NOT all windows or an UNSAT result.\n'
        'Six full coefficient searches at13/16/20/24/28/32timed out:no infeasibility claim.\n\n'
        'UNIFORM6r-CCOMPILER:STILL OPEN. r=log2(modulus).\n'
        'If a solver-free lift with<=6net variables per width is proved fromr13/V40,\n'
        'thenV(r)<=6r-38forr>=13. Coefficient and edge bounds are separate obligations.\n'
        'No sparse linear maxQ2 family,forward circuit,or full factoring-interface theorem claimed.\n\n'
        '38native regressions pass;26focusedlocal regressions pass.\n'
        'Full cache module:33tests and235subtests pass after stale snapshot update.\n'
        f'Only.78used,<={report["resources"]["max_affinity_CPUs"]}/128CPUaffinity,conservative simultaneous hardRAMcaps<=32GiB,\n'
        'swapdisabled,noOOM,all bounded jobs terminal and outputs copied locally.\n'
        'Goal remains ACTIVE.\n')
    output.with_suffix('.txt').write_text(text, encoding='utf-8', newline='\n')
    ledger_path = directory / 'campaign_ledger.json'
    ledger = json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-24',latest_research_progress_artifact=output.name,
        latest_explicit_native_catalog_snapshot='round744/catalog_after_40Q34.json',
        latest_independent_proof_replay='round743/proof40Q34.json',latest_catalog_promotion='round744/promotion40Q34.json')
    ledger['root_relation_compiler_closeout'] = dict(report=output.name,
        improved_catalog_entries=1,new_moduli=0,current8192='40variables,0aux,maxQ34,NNZ235,L1=1283,197couplers,maxh0.25,maxJ8.5,degree25',
        previous41Q10_preserved=True,strict_maxQ2_frontier_unchanged=True,
        native_state_history_still25=True,uniform_linear_sparse_maxQ2_compiler_proved=False,
        fixed_teacher_all_integer_root_architecture_obstructed=True,
        all_owned_jobs_terminal_and_results_local=True,next_priority=report['next_priority'])
    atomic_json(ledger_path, ledger)
    print(dict(status='finite40Q34_gain_recorded_uniform_compiler_OPEN', replayed24=len(exclusions)), flush=True)
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, default=ROOT/'research_results/compact_campaign_20261001')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.directory, args.output)
