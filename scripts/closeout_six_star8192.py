"""Record the verified frontier gain and the still-missing uniform invariant."""
from pathlib import Path
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
D=ROOT/'research_results/compact_campaign_20261001'


def run():
    audit=json.loads((D/'round562/audit.json').read_text())
    terminal=json.loads((D/'round562/campaign_summary.json').read_text())
    promotion=json.loads((D/'round561/promotion.json').read_text())
    if terminal['status']!='complete' or any(j['returncode'] for j in terminal['jobs']):
        raise ValueError('final native audit must be terminal and successful')
    if tuple(audit['exact_gauge_census']['exact_lex_optimum'])!=(6,174,409):
        raise ValueError('missing independent finite-gauge optimum')
    cache=load_modular_cache();reject_inefficient_entries(cache)
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
            (DEFAULT_MODULAR_CACHE,ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json',
             ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json')}
    if hashes[DEFAULT_MODULAR_CACHE.name]!=promotion['after_sha256']:
        raise ValueError('catalog changed after proof-backed promotion')
    resources=audit['resources']
    report=dict(format='cryptoqubo.six-star8192-frontier-progress.v1',date='2026-10-23',goal_status='active',
        result='New verified8192leaf,44fullycountedvariables,0aux,maxQ6,NNZ174,L1409;NOT a uniform6r-C or maxQ2 compiler',
        new_catalog_entries=1,primary_catalog_entries=len(cache),catalog_sha256=hashes,
        strict_maxQ2_and_shared_runtime_catalogs_unchanged=True,
        authoritative_frontier={str(n):dict(zip(('variables','auxiliaries','maxQ','asymmetry','NNZ','L1','maximum_operand_width'),cache_entry_score(cache[n,1,False])))
                                for n in (128,256,512,1024,2048,4096,8192)},
        new8192=dict(promotion='round561/promotion.json',proof='round561/normalized8192_proof.json',
            independent_audit='round562/audit.json',unit_pairs=4096,
            metrics=audit['metrics'],direct_signed_binary_decoder_ports=12,
            parent_variables=36,actual_increment=8,new_majority_outputs=6,
            independent_finite_gauge_programs=262144,finite_gauge_lex_optimum=[6,174,409],
            global_coefficient_or_variable_optimality_proved=False,
            finite_density_exception='8192,k1 only <=44ports/0aux/maxQ<=6; general3xguard unchanged'),
        engineering_breakthrough=dict(
            exact_common_selector_six_majority_identity='round557/current8192.json',
            identity_search_seconds_below_one=True,
            integer_gate_sum_proof_avoids_full_child_cube_enumeration=True,
            symmetric_top_bit_decoder_shift_preserves_product_and_physical_polynomial=True,
            no_expensive_general_separator_MILP_needed_for_this_construction=True),
        restricted_experiments=dict(
            four_state_and_field_master_timeouts='round546,548,550;no accepted full-quadratic incumbent;NOT UNSAT',
            same_label_affine_rank='Fullrank at cached128..4096;no same-label affine decoder freedom over2powers',
            even_fractional_translations='CompleteevenCscans on128..4096:16affinefits,C multipleM/16,2next-carry quotient classes',
            translation_scope='X+C,Y/(1+CY),not allPGL2/gauge/radixcharts',
            direct_four_gate_scans='Current4096parent and structured37Q4parent yieldno<=4directAND/Majlift;not globalQUBO infeasibility',
            star_five='CurrentC0 no<=5common-selectorMaj;C256outsideallcommon-selectorstarspans;not arbitrarycircuit infeasibility',
            useful_constructive_alternative='4096,37vars,Q4,121NNZ from four explicitMajs;not better than existing37Q4L1198 alternative'),
        theorem_ledger=dict(
            notation='r=log2(modulus),not modulus itself or automatically factoring bit width',
            verified_conditional_step='V(r+1)-V(r)=2+new_output_states+activated_old_left_ports',
            sufficient_linear_condition='sum_r(new_output_states+activated_old_left_ports)=O(r)',
            sufficient_six_step_condition='new_output_states+activated_old_left_ports<=4 uniformly (in this lift schema)',
            current8192_step='6states+0activated=>8ports;doesnotmeet six-step condition',
            old_prefix_warning='cached active cores4,6,9,12,16,20 at r7..12 also fit floor((r-3)^2/4);finite prefix is not linear evidence',
            bounded_maxQ_and_degree_NOT_automatic_from_linear_count=True,
            uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
            complete_factoring_range_adapter_or_DWave_embedding_result=False),
        verification=dict(native_final_regressions=17,local_catalog_and_gate_regressions=16,
            local_deterministic_regeneration_matches_JSON_and_TXT=True,
            all117semantic_relation_coverage_subtests_passed=True,
            all4096published_zero_words_energies_and_semantics_checked=True),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,
            completed_native_batches=17,all_terminal=True,all_results_retrieved_locally=True,
            peak_sampled_campaign_RAM=max(audit['peak_sampled_RAM'],terminal['peak_cgroup_bytes']),
            maximum_simultaneous_owned_caps=audit['maximum_simultaneous_owned_caps'],
            minimum_available_host_RAM=min(audit['minimum_available_RAM'],terminal['minimum_system_available_bytes']),
            all_caps_below_half_host_RAM=True,no_campaign_swap=True,maximum_affinity_cores=8),
        next_priority='Compress the six-output8192carry relation to <=4new outputs (including nested/multi-output relation cells),or retire old states collectively. Use the exact successful six-star relation as a semantic upper bound,not repeated blind MILPs or more even fractional translations. A new4-output cell must retain exact parent-zero coverage, have a nonnegative integer gate/relation certificate, and count all decoder/COPY/offset ports. A repeatable bounded boundary-state invariant is needed before claiming V(r)<=6r-C; the44-variable8192leaf alone doesnot supply one.')
    atomic_json(D/'round545_562_progress.json',report)
    text=(
        'VERIFIED FRONTIER GAIN, 2026-10-23\n'
        'New main-catalog leaf: modulus8192,k1,44countedvariables,0aux,maxQ6,NNZ174,L1409,134couplers,maxdegree21.\n'
        'All4096unitinversepairs verified;root/gate/COPY/offset composition proof;12signed-binary decoder ports.\n'
        'Six-majority identity found in<1second;262144literal gauges independently enumerated,finite optimum(6,174,409).\n'
        'StrictmaxQ2/shared-runtime catalogs unchanged. JSONandTXT regenerated;oldmain catalog archived at round561/catalog_before_8192.\n'
        'Current4096:36vars,Q6. Current8192:44vars,Q6,not the hoped-for40vars,Q2. Lift adds8ports,not6.\n'
        'Conditional recurrence:DeltaV=2+newstates+activatedoldleftports. Uniform <=4state/activation cost would give a6perbit bound. Not proved.\n'
        'Finite star/translation failures are NOT global infeasibility. Uniformlinear/sparse/bounded-coefficient compiler and complete factoring interface remain open.\n'
        'Next:resynthesize/retire several states jointly against the successful six-output relation.\n'
        'Allowned jobs terminal;results local;.78only;strictRAMcaps/no swap;peak sampledunder1GiB.\n')
    (D/'round545_562_progress.txt').write_text(text,encoding='utf-8')
    ledger_path=D/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(last_updated='2026-10-23',goal_status='active',
        latest_research_progress_artifact='round545_562_progress.json',
        latest_independent_proof_replay='round562/audit.json',
        latest_catalog_promotion='round561/promotion.json',
        latest_owned_running_campaigns=0,
        current_main_JSON_SHA256=hashes[DEFAULT_MODULAR_CACHE.name],
        six_star8192_closeout=dict(report='round545_562_progress.json',new_catalog_entries=1,
            variables=44,maxQ=6,NNZ=174,L1=409,uniform_linear_compiler_proved=False,
            all_jobs_terminal_and_results_local=True))
    atomic_json(ledger_path,ledger)
    print(dict(new_catalog_entries=1,entries=len(cache),frontier=report['authoritative_frontier']['8192']),flush=True)


if __name__=='__main__':run()
