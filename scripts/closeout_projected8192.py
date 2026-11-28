"""Record the compact42Q16 gain, precise boundaries and next constructor test."""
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
    promotion=json.loads((D/'round578/promotion.json').read_text());audit=json.loads((D/'round579/audit.json').read_text())
    terminal=json.loads((D/'round579/campaign_summary.json').read_text())
    if terminal['status']!='complete' or any(j['returncode'] for j in terminal['jobs']):raise ValueError('final native audit not terminal/successful')
    cache=load_modular_cache();reject_inefficient_entries(cache)
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (DEFAULT_MODULAR_CACHE,ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json',ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json')}
    if hashes[DEFAULT_MODULAR_CACHE.name]!=promotion['after_sha256'] or tuple(audit['published_score'])!=(42,0,16,1,188,938,29):
        raise ValueError('publication/audit mismatch')
    report=dict(format='cryptoqubo.projected8192-research-progress.v1',date='2026-10-23',goal_status='active',
        previous_goal_turn_classification='progress: first verified8192catalog entry44vars/Q6',
        this_goal_turn_classification='progress: published42vars/Q16;exact teacher-partition boundary;LPregularization plus binary coefficient rounding;repaired lost-incumbent audit sequencing',
        catalog_improvements=1,new_moduli_this_turn=0,main_catalog_entries=len(cache),catalog_sha256=hashes,
        authoritative_frontier={str(n):cache_entry_score(cache[n,1,False]) for n in (128,256,512,1024,2048,4096,8192)},
        published8192=dict(variables=42,auxiliaries=0,maxQ=16,NNZ=188,L1=938,couplers=147,maxh=.25,maxJ=4.,maxdegree=24,
            unit_pairs=4096,rawzeros=4096,core_variables=25,core_assignments_each_order=33554432,
            independent_coordinate_orders=2,binary_decoder_ports=12,
            promotion='round578/promotion.json',proof='round578/projected8192_proof.json',audit='round579/audit.json',
            parent4096_variables=36,measured_step_increment=6,global_minimality_proved=False),
        preserved_coefficient_alternative=dict(variables=44,maxQ=6,NNZ=174,L1=409,couplers=134,maxdegree=21,
            proof='round561/normalized8192_proof.json',archive='round578/catalog_before_projection',
            main_catalog_uses_variable_first_ordering=True),
        structural_result=dict(
            six_to_four_partition=[[0,2,4],[1],[3],[5]],
            source_teacher='round557/current8192.json; frozenparent and ordered gate descriptors required,not a prime-independent index rule',
            all65partitions_in_each_of_two_teacher_gauges_scanned=True,
            exactly_one_feasible_partition_in_each_teacher=True,
            all31two_output_and90three_output_partitions_exactly_rejected_per_teacher=True,
            exact_obstruction_certificates_replayed=370,
            minimum_four_outputs_ONLY_in_this_fixed_teacher_partition_grammar=True,
            arbitrary_linear_reencoding_affine_output_gauges_nested_circuits_and_other_radices_NOT_excluded=True,
            next16384_carry_in_affine_quadratic_span=True,
            no_at_most_four_parallel_common_selector_AND_Maj_solution_in_two_current_teacher_charts=True,
            nested_four_and_general_relation_cells_NOT_excluded=True),
        coefficient_recovery=dict(
            original42projection_maxQ=326,exact_parent_energy_ratio_repair_maxQ=158,
            continuous_COPY_LP_maxQ_approx=7.666666666666,
            raw_integer_maxQ16_incumbent_was_rejected_by_complete_audit=True,
            continuous_L1_regularization_then_exact_rescaling_maxQ=64,
            binary_floor_ceil_rounding=dict(divide2=dict(binary_variables=52,verified_maxQ=32),
                divide4=dict(binary_variables=84,verified_maxQ=16),divide8='no accepted improvement in this box'),
            no_global_maxQ8_or_16_optimality_proved=True,
            integer_checkpoint_saved_before_audit=True,global_audit_deadline_separate_from_solver_stage=True,
            pending_incumbents_and_semantic_cuts_preserved=True,
            lattice_attempt='rational/HNF/LLL sublattice hit an explicit size/height guard;NOT infeasibility'),
        theorem_ledger=dict(
            notation='r=log2(modulus)',
            one_verified_six_variable_step_is_NOT_uniform_6r_minus_C_proof=True,
            current128_to8192_core_counts=[4,6,9,12,16,20,25],
            these_counts_also_fit='floor((r-3)^2/4), r7..13; do not infer a linear family from the prefix',
            uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
            factor_range_adapter_embedding_chain_or_QPU_success_NOT_measured=True),
        verification=dict(native_final_regressions=14,local_catalog_regressions=12,local_semantic_subtests=122,
            deterministic_main_JSON_and_TXT_regeneration_passed=True,
            main_API_exact_target_and_unit_retarget_lookup_passed=True,
            all_unrelated_main_entries_preserved=True,strict_maxQ2_and_shared_runtime_catalogs_unchanged=True),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,native_batches=16,
            all_terminal=True,all_results_logs_local=True,
            peak_sampled_RAM=max(audit['peak_sampled_RAM'],terminal['peak_cgroup_bytes']),
            maximum_simultaneous_owned_caps=audit['maximum_simultaneous_owned_caps'],
            maximum_individual_CPU_affinity=4,no_campaign_swap=True,all_memory_events_zero=True,
            minimum_host_available_RAM=min(audit['minimum_observed_available_RAM'],terminal['minimum_system_available_bytes'])),
        next_priority=(
            'First test carry-aware HIGH-ORBIT RADIX LIFTS,not another blind MILP. '
            'search_free_orbit_fiber_rechart.py proves high lifts by H=M/8 of prefix decoder coefficients are free within a fixed-Q trace chart, '
            'but minimum_high_lift_decoder picks cheapest ties without optimizing the NEXT carry. '
            'For support-preserving shifts R_i+=H*t_i,L_i-=H*t_i on already-shared core ports, Q and count stay fixed and free high orbits preserve coverage. '
            'Verify on small cached parents first that next-carry change modulo old affine functions equals D*ell, '
            'where D=((Y-X)/8)mod2 and ell=sum(t_i*x_i)mod2; check D is actually affine coefficientwise, do not assume. '
            'If true, put all zero-cost D*x_i columns into a JOINT gauge/carry quotient span, recover a concrete allowed odd/even t_i for each mask, '
            'rebuild decoders and audit every unit orbit before trusting a lower-gate match. This is prefix-dependent free-orbit relabeling, '
            'not the already-exhausted constant fractional translations or same-label affine freedom. '
            'Watch child COPY activation costs and binary-interface transport; no all-width claim. '
            'Secondary: implement targeted depth-two FOUR-gate search with first helper among the known six teacher gates, '
            'using the newly tested acyclic gate-sum proof; direct four-star failure doesnot test this. '
            'Also generalize the successful continuous-L1+binary-rounding pipeline to cached53/59/61/71/73/79 coefficient outliers, '
            'with fixed zero charts and full semantic audits on .78/.111 under the same resource caps.'))
    atomic_json(D/'round563_579_progress.json',report)
    text=(
        'VERIFIED COMPACT FRONTIER, 2026-10-23\n'
        'Main8192,k1:42variables,0aux,maxQ16,NNZ188,L1938,147couplers,maxh.25,maxJ4,maxdegree24.\n'
        'Previous44vars/Q6 retained as lower-coefficient alternative in round561proof and round578archive.\n'
        'All4096unitpairs and full residue coverage verified;33,554,432activewords audited in TWO coordinate orders;COPY/offsets counted.\n'
        'Six-state teacher compresses to four via partition(0,2,4)|(1)|(3)|(5). All65partitions in each of2teacher gauges scanned.\n'
        '242two/three-output partitions exact-rejected;128four-output negatives replayed. This is NOT a global variable lower bound.\n'
        'LPcontinuousmaxQ~7.667;L1regularization recovered64;binary52/84variable rounding yielded32/16 with exact audits.\n'
        'Parent repair326->158 alone was insufficient. Integerincumbent checkpoint/deadline bug fixed;failed16proposal correctly rejected.\n'
        'Current six-variable lift36->42 is real, but NOT a uniform6r-C compiler;old prefix remains compatible with quadratic growth.\n'
        'Next:carry-aware minimum-cost high-orbit radix ties as a joint GF2 gauge/carry quotient;then targeted nested4cells.\n'
        'StrictmaxQ2 and sharedruntime catalogs unchanged;alljobs terminal/results local;.78only;peak measuredRAM<1GiB.\n')
    (D/'round563_579_progress.txt').write_text(text,encoding='utf-8')
    path=D/'campaign_ledger.json';ledger=json.loads(path.read_text())
    ledger.update(last_updated='2026-10-23',goal_status='active',latest_research_progress_artifact='round563_579_progress.json',
        latest_independent_proof_replay='round579/audit.json',latest_catalog_promotion='round578/promotion.json',
        latest_verified_research_alternative='round561/normalized8192_proof.json',latest_owned_running_campaigns=0,
        current_main_JSON_SHA256=hashes[DEFAULT_MODULAR_CACHE.name],
        projected8192_closeout=dict(report='round563_579_progress.json',variables=42,maxQ=16,NNZ=188,
            all_jobs_terminal_and_results_local=True,uniform_linear_compiler_proved=False),next_priority_after579=report['next_priority'])
    atomic_json(path,ledger)
    print(dict(score=cache_entry_score(cache[8192,1,False]),exact_cuts=370,goal='active'),flush=True)


if __name__=='__main__':run()
