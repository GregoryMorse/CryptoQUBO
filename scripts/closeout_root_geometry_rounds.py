"""Record constructive joint-root work, proved scope and actual catalog tradeoff."""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache


def run(catalog_snapshot,output):
    started=time.monotonic();D=ROOT/'research_results/compact_campaign_20261001'
    promotion=json.loads((D/'round700/promotion.json').read_text());positive=json.loads((D/'round700/joint_root_proof.json').read_text())
    negatives=json.loads((D/'round701/root_master_replay.json').read_text());ranking=json.loads((D/'round698/joint_root_rank.json').read_text())
    cache=load_modular_cache(catalog_snapshot)
    if cache_entry_score(cache[8192,1,False])!=(41,0,27,1,213,1184,28):raise ValueError('not the independently proved new snapshot')
    summaries={str(i):json.loads((D/f'round{i}/campaign_summary.json').read_text()) for i in range(696,702)}
    if any(d['status']!='complete' or any(j['returncode'] for j in d['jobs']) for d in summaries.values()):raise ValueError('all source batches must be terminal/successful')
    results=[json.loads(f.read_text()) for f in (D/'round699').glob('rank*.json')]
    face=json.loads((D/'round636/dyadic8192_face_proof.json').read_text());words=face['zero_face']['selected_zero_words']
    projected=set();majority_mismatches=0;nor_mismatches=[0,0]
    for w in words:
        z=[w>>i&1 for i in range(25)];A=1-z[0]+z[16]-z[19];B=A-z[6]+z[9]
        projected.add((z[0],z[6],z[19],z[9],z[16]))
        majority_mismatches+=z[16]!=int(z[0]+z[6]+z[19]>=2)
        nor_mismatches[0]+=A!=int(not(z[0] or z[19]));nor_mismatches[1]+=B!=int(not(z[0] or z[6] or z[19]))
    if majority_mismatches or len(projected)!=12:raise ValueError('measured local signature differs from the stated identity')
    report=dict(format='cryptoqubo.root-geometry-progress.v1',date='2026-10-24',goal_status='active',
        previous_goal_turn_classification='progress: published41-variable/Q27leaf with175couplers',
        this_goal_turn_classification='progress: complete root coefficient bound/LP masters; uniform joint coordinate pullback; published173coupler variant',
        public_main_sha256=promotion['new_main_sha256'],public_companion_hashes=promotion['companion_catalog_hashes'],
        main_entries=len(cache),primary8192_score=cache_entry_score(cache[8192,1,False]),metrics=positive['metrics'],
        main_JSON_and_TXT_updated=True,strict_maxQ2_and_shared_JSON_unchanged=True,
        new_moduli=0,new_variable_or_coefficient_bound=False,
        hardware_tradeoff=dict(old_maxJ=6,new_maxJ=6.75,old_couplers=175,new_couplers=173,
            old_L1=1242,new_L1=1184,old_profile_preserved_in='round700/catalog_before_port_saving',
            not_an_unambiguous_annealer_improvement=True,no_embedding_or_QPU_claim=True),
        root_masters=dict(sources=2,pivots_per_source=25,arbitrary_support_or_coefficient_alphabet_assumed=False,
            source_aliases={'original':'round578/projected8192_proof.json','current':'round694/independent41Q27_proof.json; historical alias, NOT the later round700 chart'},
            exact_inverse_minor_bounds_derive_all_integer_root_domains=True,original_onehot_choices=153,current_onehot_choices=221,
            independent_exact_LP_exclusions=len(negatives['exact_LP_exclusions']),
            original_all25_exactly_excluded=negatives['original_all25_pivots_exactly_excluded'],
            remaining_independent_proof_obligations=negatives['unresolved_at_independent_proof_layer'],
            scope='one-coordinate integer unit-pivot maps on these FIXED teachers only; not all radices or zero representatives'),
        joint_constructor=dict(old_root_pairs=43660,all_coordinate_pivot_pairs=300,
            distinct_no_retirement41_variable_charts=509,no40_variable_chart_in_this_known_pair_library=True,
            algebraic_four_gauge_ranking_seconds=ranking['seconds'],coefficient_solver_used=False,
            joint_integer_substitution_avoids_invalid_intermediate_square_folding=True,
            exact_domain_ratios_checked=len(results),best_independent_proof='round700/joint_root_proof.json',
            proposed_norm16_was_only_an_optimistic_line_bound_NOT_feasibility=True),
        local_signature=dict(input_axes=[0,6,19],old_state_axes=[9,16],projected_relation_rows=sorted(projected),
            majority_identity_mismatches=majority_mismatches,identity='old_z16=MAJ(z0,z6,z19) on every source witness',
            transformed_roots=['A=1-z0+z16-z19','B=A-z6+z9'],
            exact_conservation='B+z6=A+z9',NOR2_and_NOR3_hypothesis_mismatches=nor_mismatches,
            old_z9_is_not_a_function_of_only_these_three_inputs=True,
            not_a_width_independent_formula_or_a_state_retirement=True),
        tests=dict(native_final_controls=19,local_final_controls=21,local_solver_skip=1),
        resources=dict(server='157.181.172.78',forbidden_server80_used=False,max_hard_simultaneous_cap_bytes=24*2**30,
            max_affinity_CPUs=8,host_CPUs=128,swap_max=0,
            peak_observed_campaign_bytes=max(s['peak_cgroup_bytes'] for s in summaries.values()),
            minimum_host_available_bytes=min(s['minimum_system_available_bytes'] for s in summaries.values()),
            all696_through701_terminal_successful=True),
        theorem_ledger=dict(uniform_linear_sparse_maxQ2_compiler_proved=False,
            native_source_state_count_still25=True,no_inference_from_finite_counts=True,
            coordinate_rewriting_operator_is_NOT_a_modulus_lift=True),
        next_priority='Close the three current-chart integer-master negatives with independently replayable branch/LP certificates, not another floating MIP status. The 509 known two-root charts and original single-root <=40 route are now exhausted for the stated purposes. For the compiler, return to collective native-state replacement with changed representatives/nonlinear coordinates; invertible recharting cannot by itself remove the growing state history. Use the explicit five-state/three-input boundary signature as a controlled local test, not a guessed NOR family. Secondary catalog track: apply the complete root master to the newly rebased chart or enrich paired roots using the proved finite coefficient domains, with strict short budgets.',
        seconds=time.monotonic()-started)
    atomic_json(output,report)
    text=('ROOT GEOMETRY PROGRESS -- 2026-10-24\n\n'
        'Published8192:41variables,0aux,maxQ27,NNZ213,L1=1184,173quadraticterms.\n'
        'Previous41/Q27 point hadNNZ215,L1=1242,175quadraticterms.\n'
        'Tradeoff:max|J| rises6->6.75,max|h| stays0.25,maxdegree24.\n'
        'Previous lower-J profile archived;this is lexicographic catalog progress,NOT a hardware win claim.\n'
        'Main JSON/TXT updated;strict maxQ2 and shared JSON unchanged.\n\n'
        'Exact inverse-spin minors bound EVERY integer affine Boolean root on each fixed teacher.\n'
        'No arbitrary small support or coefficient alphabet:153/221finite coefficient choices.\n'
        'All25pivots of the original source have independently replayed exact LP exclusions for<=40ports.\n'
        'Current source has22such exclusions;3MILPnegatives(pivots6,18,21)still lack external certificates.\n'
        'These are NOT general modular encoding lower bounds.\n\n'
        'All43660known-root pairs and300coordinate pivots yield509no-retirement41-port charts;no40.\n'
        'All509ranked under4output gauges in4.13seconds.16finite exact domain repairs checked.\n'
        'OptimisticQ16did NOT survive exact domain requirements. Best point improves NNZ/L1only.\n'
        'Joint integer-affine pullback is now implemented without invalid intermediate square folding.\n\n'
        'Measured local signature:old_z16=MAJ(z0,z6,z19);old_z9depends on additional context.\n'
        'The pair rechart satisfiesB+z6=A+z9. The guessedNOR2/NOR3 descriptions are FALSE.\n'
        'This is a twelve-row five-state local relation,not an all-width compiler.\n\n'
        'The uniform O(r),sparse,maxQ2 construction remains OPEN. Native state count is still25.\n'
        'Goal ACTIVE. Only.78used,max8/128CPUs,hardcaps<=24GiB,swap0;allsource batches terminal.\n')
    output.with_suffix('.txt').write_text(text,encoding='utf-8',newline='\n')
    print(dict(primary=report['primary8192_score'],exact_LP_exclusions=len(negatives['exact_LP_exclusions']),signature_rows=len(projected)),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--catalog-snapshot',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.catalog_snapshot,a.output)
