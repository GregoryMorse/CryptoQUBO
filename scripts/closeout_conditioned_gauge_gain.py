"""Close the verified decoder-gauge/lattice catalog gain,with full scope."""
from pathlib import Path
import hashlib,json,sys,xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json,features
from scripts.certify_counted_core_coefficient_bound import replay
from scripts.synthesize_projected_rank_carry_cells import replay_negative
from scripts.recover_dyadic_zero_lattice import verify_cached_basis
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache

D=ROOT/'research_results/compact_campaign_20261001'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def run():
    proof_path=D/'round810/proof39Q18_optimal.json';proof=read(proof_path);promotion=read(D/'round809/promotion39Q18.json')
    main_path=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json';after_path=D/'round809/catalog_after_port_saving.json'
    if sha(main_path)!=sha(after_path)or sha(proof_path)!=promotion['proof_sha256']:raise ValueError('publication binding changed')
    before=load_modular_cache(D/'round809/catalog_before_port_saving/qubo_mod_n_eq_k.json');after=load_modular_cache(after_path);key=(8192,1,False)
    if ({k:v for k,v in before.items()if k!=key}!={k:v for k,v in after.items()if k!=key}
            or cache_entry_score(after[key])[:3]!=(39,0,18)):raise ValueError('unrelated catalog edit or wrong point')
    for name,digest in promotion['companion_catalog_hashes'].items():
        if sha(ROOT/'sat_qubo/data'/name)!=digest:raise ValueError('companion catalog changed')
    bound=read(D/'round807/bound_gauged39.json');lower=replay(bound)
    if lower['integer_maxQ_lower_bound']!=proof['metrics']['maxQ']or proof['fixed_chart_COPY_maxQ_optimality']['lower_bound']!=18:
        raise ValueError('fixed-chart upper/lower mismatch')
    recovery=read(D/'round806/cap18.json');_,Z=features(recovery['case']['selected'],25)
    B,volume=verify_cached_basis(recovery['full_reduced_integer_basis'],Z,recovery['integer_kernel_proof']['native_free_columns'],8)
    if B.shape!=(177,326)or volume!=8:raise ValueError('integer lattice saturation changed')
    proposals_path=D/'round792/collective_proposals.json';proposals=read(proposals_path);exact=[];numeric=[]
    for p in sorted((D/'round793').glob('case*.json')):
        r=read(p)
        if r['status']=='exact_fixed_collective_teacher_infeasible':
            replay_negative(r,proposals,sha(proposals_path));exact.append(p.relative_to(D).as_posix())
        elif r['status']=='positive_numeric_phase_I_NOT_exact':numeric.append(p.relative_to(D).as_posix())
        else:raise ValueError('unexpected collective search outcome')
    if (len(exact),len(numeric))!=(43,2):raise ValueError('collective proof census incomplete')
    resources=[];failed=[]
    rounds=(792,793,794,795,796,797,798,799,800,802,803,804,805,806,807,808,810,811,812)
    for n in rounds:
        r=read(D/f'round{n}/campaign_summary.json');limits=r['limits'];caps=r['concurrent_owned_memory_caps'];aggregate=sum(map(int,caps.values()))
        if r['status']not in ('complete','complete_with_failed_jobs')or r['unstarted_jobs']:raise ValueError('nonterminal native batch')
        if (aggregate>134909212672 or str(limits['memory.swap.max'])!='0'or len(r['affinity'])>64
                or 'oom_kill 0'not in r['final_memory_events']):raise ValueError('server resource rule violated')
        resources.append(dict(round=n,hard_RAM_bytes=int(limits['memory.max']),aggregate_owned_hard_RAM_bytes=aggregate,
            sampled_peak_cgroup_bytes=r['peak_cgroup_bytes'],CPU_affinity_count=len(r['affinity']),
            minimum_system_available_bytes=r['minimum_system_available_bytes'],swap_limit_bytes=0,OOM_kills=0))
        failed.extend(dict(round=n,**j)for j in r['jobs']if j['returncode'])
    if {r['round']for r in failed}!={802}:raise ValueError('unexpected failed native jobs')
    xml=ET.parse(D/'round801/final_catalog_regression.xml').getroot();suites=list(xml.iter('testsuite'))
    tests={k:sum(int(s.attrib.get(k,0))for s in suites)for k in ('tests','failures','errors','skipped')}
    if tests['failures']or tests['errors']:raise ValueError('local regression failed')
    native=(D/'round812/licensed_conditioned_catalog_gain_regression.log').read_text()
    if '38 passed, 1 deselected'not in native:raise ValueError('licensed native regression failed')
    point=dict(modulus=8192,k=1,variables=39,auxiliaries=0,**proof['metrics'],
        proof='round810/proof39Q18_optimal.json',proof_sha256=sha(proof_path),promotion='round809/promotion39Q18.json',
        previous_maxQ=26,previous_nnz=274,previous_L1=2437,previous_couplers=236,
        previous_point_archived='round809/catalog_before_port_saving',
        coefficient_priority_does_increase_couplers_to264=True,
        all_COPY_offset_ports_and4096unit_pairs_independently_verified=True,
        full_native_assignments_per_order=1<<25,independent_coordinate_orders=2)
    report=dict(format='cryptoqubo.conditioned-decoder-gauge-catalog-gain.v1',date='2026-10-24',goal_status='active',
        previous_goal_turn_classification='progress:1948exact stored-layout decisions',
        this_goal_turn_classification='progress:new verified catalog improvement,exact matching coefficient bound,and practical integer-conditioning algorithm',
        catalog_gain=point,new_moduli=0,catalog_entries=len(after),all116_unrelated_keys_preserved=True,
        main_catalog_sha256=sha(main_path),explicit_native_catalog_snapshot='round809/catalog_after_port_saving.json',
        strict_maxQ2_and_shared_catalog_hashes_unchanged=promotion['companion_catalog_hashes'],
        fixed_chart_optimality=dict(lower=18,upper=18,exact_lower_replay=lower,bound='round807/bound_gauged39.json',
            scope='This required native zero chart and canonical COPY/offset coefficient distribution only',
            global_variable_radix_or_other_QUBO_optimum_NOT_claimed=True),
        integer_conditioning=dict(implementation='scripts/recover_dyadic_zero_lattice.py',
            exact_zero_equations=512,raw_coefficients=326,exact_zero_rank=149,integer_dimension=177,
            successful_chart_rref_denominator=2,parity_constraints=3,free_coordinate_lattice_index=8,
            full_integer_lattice_independently_replayed=True,
            LLL_transform_exact_unimodularity_verified=True,cached_basis_saturation_checked_by_integral_containment_and_equal_index=True,
            basis_construction_uses_exact_linear_algebra_NOT_a_leaf_compiler=True,
            final_coefficient_recovery_still_uses_Gurobi=True,
            ordinary_coordinate_box_attempts='round799:all6finite90second searches timed out without a verified incumbent',
            recovered_caps={str(cap):dict(actual=read(D/f'round806/cap{cap}.json')['actual_maxQ'],
                seconds=read(D/f'round806/cap{cap}.json')['seconds'],MIP_iterations=len(read(D/f'round806/cap{cap}.json')['trace']))for cap in (18,20,22,24)},
            denominator4_control=dict(file='round811/original39cap18.json',
                status=read(D/'round811/original39cap18.json')['status'],
                full_integer_lattice_index=16,timeout_NOT_infeasibility=True),
            generic_dyadic_RREF_denominators1_to256_supported_with_exact_parity_lifting=True,
            arbitrary_denominators_or_fast_recovery_for_every_chart_NOT_claimed=True),
        decoder_gauge=dict(implementation='sat_qubo/dyadic_decoder_gauge.py',
            identity='For odd x,y and M divisible by4,(x+M/2*t)(y+M/2*t)=xy modM',
            high_orbit_coverage_preserved_not_only_product_validity=True,
            double_half_native_states_NOT_erased=True,default_old_screening_behavior_unchanged=True,
            new4096_count35_geometries=116,new8192_count39_geometries=4,
            source_censuses=['round794/gauged4096.json','round796/gauged8192.json'],
            earlier1948_affine_only_boundary_remains_correct_in_its_explicit_scope=True),
        balanced_lift_accounting=dict(implementation='balance_promoted_top_phase',
            proved_conditional_increment='V_child-V_parent=2+number_of_new_output_states,after symmetric top-phase balancing',
            all_actual_outputs_and_semantic_ports_counted=True,
            audit='round800/balanced_interfaces.json',candidate_interfaces=45,candidate_unit_pairs=8192,
            prospective_total45_is_NOT_a_16384_QUBO=True,
            four_output_cell_existence_or_uniform_coefficient_edge_bound_NOT_proved=True),
        nonlinear_collective_probe=dict(parent_is_latest39_variable_geometry=True,rank10_factorization_seeds=3,
            five_product_to_four_bit_even_kernel_projections=45,exact_fixed_teacher_exclusions=exact,
            unresolved_numeric_negative_cases=numeric,no_general_four_output_infeasibility_inferred=True,
            no_precomputed_parity_inputs_silently_counted_free=True,new16384_leaf=False),
        research_only_huge_coefficient_layouts='round798proofcase0..3:verified references,NOT production catalog entries',
        tests=dict(local=tests,local_artifact='round801/final_catalog_regression.xml',
            native='38 passed,1 intentionally deselected live-local companion assertion',
            native_artifact='round812/licensed_conditioned_catalog_gain_regression.log'),
        failed_jobs_preserved=failed,failure_correction='round802 lacked optional python-flint;exact SymPy determinant fallback tested;round804thenfoundcap25',
        resources=resources,maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resources),
        maximum_sampled_cgroup_bytes=max(r['sampled_peak_cgroup_bytes']for r in resources),
        all_owned_jobs_terminal_and_all_results_local=True,forbidden80_never_used=True,
        no_native_state_history_replacement_in_published_gain=True,
        uniform_sparse_linear_bounded_coefficient_compiler_proved=False,
        next_priority='Reuse exact congruence/LLL conditioning for positive catalog polishes,especially high-coefficient prime leaves after checking their RREF denominators. For the real compiler,screen nonlinear output teachers by relative quadratic-span closure before LP,and try collective coordinates seeded by two known Maj cells plus the remaining rank6rather than arbitrary five-product bases. Do not re-polish this fixed18-optimal chart for a smaller cap.')
    output=D/'round792_812_progress.json';atomic_json(output,report)
    output.with_suffix('.txt').write_text('\n'.join([
        'CONDITIONED DECODER-GAUGE GAIN -- 2026-10-24','',
        'Published8192 k=1:39variables,0aux,maxQ18 (was26),NNZ301 (was274),L1=1733 (was2437).',
        'Couplers264 (was236),maxh0.25,maxJ4.5,maxdegree25. Older sparser point archived.',
        'Exact fixed-chart/COPY lower bound18matches the independently verified upper bound18.',
        'NOT a global radix/variable optimum. Strict maxQ2/shared JSON unchanged;116other keys unchanged.',
        '',
        'New exact integer conditioning:326coefficients,149zero rank,177integer coordinates;',
        'denominator2requires only3parity congruences,index8;LLL/Babai+Gurobi closes caps18/20/22/24in11-16s.',
        'Ordinary boxes had timed out at90s. Denominator4transfer is implemented but its old-chart cap18timed out.',
        'This still uses a solver for coefficients;it is NOT a solver-free modular-inverse compiler.',
        '',
        'Product-preserving common-half decoder gauges expose116new35-port4096charts and4new39-port8192charts.',
        'Balanced top phases prove conditional increment2+new_outputs,without a spurious activation COPY.',
        'Thus four-output lifts would add6variables,but no uniform four-output carry cell is proved.',
        '45collective teacher tests:43exact exclusions,2numeric negatives without exact certificates.',
        'No16384QUBO and no uniform6r-C sparse bounded-coefficient theorem.',
        '',
        'All bounded server jobs finished and results retrieved;swap0,no OOM kills,never used.80.',
        'Native38tests passed;local final regression totals are in the JSON/XML.',
    ])+'\n')
    ledger_path=D/'campaign_ledger.json';ledger=read(ledger_path)
    ledger.update(last_updated='2026-10-24',latest_research_progress_artifact=output.name,
        latest_catalog_promotion='round809/promotion39Q18.json',latest_independent_proof_replay='round810/proof39Q18_optimal.json',
        latest_explicit_native_catalog_snapshot='round809/catalog_after_port_saving.json')
    ledger['conditioned_decoder_gauge_closeout']=dict(report=output.name,catalog_improvements=1,new_moduli=0,
        current8192='39variables,0aux,maxQ18,NNZ301,L1=1733,264couplers,maxJ4.5,degree25',
        fixed_required_chart_COPY_coefficient_optimum_proved=18,
        full177dimensional_integer_kernel_conditioning_verified=True,
        uniform_linear_sparse_maxQ2_compiler_proved=False,
        all_owned_jobs_terminal_and_results_local=True,next_priority=report['next_priority'])
    atomic_json(ledger_path,ledger)
    print(dict(report=output.as_posix(),catalog_gain=point,main_sha256=sha(main_path),
        local_tests=tests,native_tests=38,maximum_owned_RAM_cap_bytes=report['maximum_aggregate_owned_hard_RAM_bytes']),flush=True);return report


if __name__=='__main__':run()
