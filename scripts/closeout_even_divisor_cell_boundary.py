"""Record exact finite cell boundaries without claiming a modular catalog gain."""
from pathlib import Path
import hashlib,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score
from sat_qubo.modular_cache import load_modular_cache
D=ROOT/'research_results/compact_campaign_20261001'


def read(name):return json.loads((D/name).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    expected='c681da66d166257d6adffa733872b6ff5210b81d1d7d35ae585e634f6b3aa842'
    if sha(main)!=expected or sha(D/'round952/catalog_after_carry_improvement.json')!=expected:
        raise ValueError('unreviewed catalog change')
    companions={name:sha(ROOT/'sat_qubo/data'/name)for name in(
        'qubo_mod_n_eq_k_maxQ2.json','qubo_mod_n_eq_k_shared_decoders.json')}
    expected_companions={
        'qubo_mod_n_eq_k_maxQ2.json':'1b2dd637174143bea68fa736da8696f2d9a4fbc656bef25232c9b4bd92e2a792',
        'qubo_mod_n_eq_k_shared_decoders.json':'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f'}
    if companions!=expected_companions:raise ValueError('companion catalog changed')
    boundary=read('round1000/boundary.json');local=read('round1003/local_boundary.json')
    odd=read('round1004/novelty3.json');odd_local=read('round1003/local_divisor3.json')
    if (boundary['status']!='complete_even_divisor_alphabet_reduction_independently_verified_ON_THIS_CARE'
            or local['status']!=boundary['status']or local['proof_sha256']!=boundary['proof_sha256']
            or boundary['proof_sha256']!=sha(D/'round1000/boundary.drup')
            or boundary['total_exact_zero_masks']!=897 or boundary['distinct_higher_cosets']!=21
            or odd_local['status']!='fresh_actual_parent_divisor3_output_quadraticity_exclusion_RUP_verified'
            or odd_local['proof_sha256']!=odd['proof_sha256']or odd['proof_sha256']!=sha(D/'round1004/novelty3.drup')
            or odd['new_patterns']):raise ValueError('exact cell boundary proof binding failed')
    four=read('round981/four.json')
    if (four['source_sha256']!=boundary['source_sha256']or four['outputs']!=4
            or not four['fixed_all_old_outputs']or not four['independent_replay']['empty_clause_verified']):
        raise ValueError('previous four-clique bound does not apply to this actual carry')
    control=read('round983/toy.json');fixed=read('round983/fixed_eight.json')
    resource=[];failed=[]
    for number in range(983,1005):
        path=D/f'round{number}/campaign_summary.json'
        if not path.exists():continue
        row=json.loads(path.read_text());cap=sum(map(int,row['concurrent_owned_memory_caps'].values()))
        if (row['status']not in('complete','complete_with_failed_jobs')or row['unstarted_jobs']
                or str(row['limits']['memory.swap.max'])!='0'or cap>134909212672
                or len(row['affinity'])>64 or 'oom_kill 0'not in row['final_memory_events']):
            raise ValueError('nonterminal or unsafe campaign summary')
        resource.append(dict(round=number,status=row['status'],hard_RAM_bytes=int(row['limits']['memory.max']),
            aggregate_owned_hard_RAM_bytes=cap,affinity_CPU_count=len(row['affinity']),
            sampled_peak_bytes=row['peak_cgroup_bytes'],minimum_host_available_bytes=row['minimum_system_available_bytes'],
            swap_limit_bytes=0,OOM_kills=0))
        failed.extend(dict(round=number,**job)for job in row['jobs']if job['returncode'])
    tests=ET.parse(D/'round1003/regression.xml').getroot();suites=list(tests.iter('testsuite'))
    regression={key:sum(int(s.attrib.get(key,0))for s in suites)for key in('tests','failures','errors','skipped')}
    if regression['failures']or regression['errors']or regression['tests']!=57:raise ValueError('regression failed')
    catalog=load_modular_cache(main);sample=read('round1002/remainders.json');fixed_divisors=read('round998/divisors.json')
    if any(abs(v['max_continuous_divisor']-2)>1e-6 for v in fixed_divisors['reports']):
        raise ValueError('fixed-teacher LP diagnostic differs')
    report=dict(format='cryptoqubo.canonical-cell-alphabet-progress.v1',date='2026-10-25',goal_status='active',
        status='exact_fixed_parent_cell_boundaries_and_faster_screening_without_new_modular_leaf',
        catalog_improvements=0,new_moduli=0,main_catalog_entries=len(catalog),main_catalog_sha256=expected,
        authoritative_snapshot='round952/catalog_after_carry_improvement.json',companion_catalogs_unchanged=companions,
        authoritative_frontier={str(n):cache_entry_score(catalog[n,1,False])for n in(1024,2048,4096,8192,16384,32768)},
        score_fields=['variables','auxiliaries','maxQ','unequal_radices','NNZ','L1','max_radix_length'],
        scope='Actual33input/2048care-row parentA for16384->32768;negative results are not universal multiplication or radix lower bounds.',
        joint_range_labelled_synthesis=dict(problem='round982/frontier_problem.npz',controls='round983',
            fixed_teacher_reproduced=True,toy_three_AND_to_one_majority_verified=True,
            cold_presolve_attempts='round984:two100sUNKNOWN,no incumbent',
            repaired_hint_pipeline='round985:no-presolve+hint-first+oneworker+linearization0 accepted8cell hint at0.4s;several knobs changed,not an isolated presolve causal result',
            frontier='round987:100smin7/min6 searches keep verified8cell incumbent;no strict improvement',
            reproduction_native_proof='round986/independent8.json',
            reproduction_score=[57,22,401,1993],published_better_score=[57,22,401,1983],
            no_reproduction_promoted=True),
        alternate_parent_and_transfer=dict(parentB='round988/care.json',fresh_parent_proof='round988/preflight.parent-replay.json',
            source_parentA_affine_mismatch_rank=3,common_real_Boolean_roots=534,
            cross_B='round989/cross_B.json',cross_B_cosets=63604,cross_B_score=[58,21,399,2006],
            same_A='round989/same_A.json',same_A_cosets=94749,same_A_score=[57,22,401,1987],
            selected_block_scans_NOT_complete_cell_library=True,no_carry_gain=True),
        higher_cell_false_novelty_controls=dict(reports=['round991/lift_control.json','round992','round993'],
            first_divisor4_function='Complement of an existing majority;not a new catalog result',
            both_audited_functions_already_in_existing_AND_MAJ_bank=True,
            actual_novelty_forced_CP='round995divisor4and1001divisor3:known synthetic controls pass,actual55/45sUNKNOWN,not infeasible'),
        canonical_prediction=dict(report='round997/canonical.json',
            identity='For Boolean remainder r and unimodular minor N,R=A*N*r_minor;outputs of any valid S-D*y in{0,1}have affine coset (R-r)/D mod2.',
            removes_height_search_before_functional_screening=True,unknown_height_has_only_affine_output_effect=True,
            exact_source_care_only=True),
        even_divisor_boundary=dict(report='round1000/boundary.json',local_fresh_replay='round1003/local_boundary.json',
            proof_sha256=boundary['proof_sha256'],zero_clique_masks=897,real_root_masks=849,additional_masks=48,
            distinct_divisor4_function_cosets=21,all21_have_directly_verified_existing_divisor2_cell_witnesses=True,
            nonroot_divisor8_compatible_masks=0,
            independent_RUP=boundary['independent_replay'],
            cases=boundary['even_divisor_reduction'],
            consequence='Together with fresh981four-clique proof,four or fewer INDEPENDENT even-divisor adjacent-root cells cannot encode this whole carry. Conditional lower bound5;8known feasible.',
            does_NOT_exclude=['odd_divisors','coupled_outputs','state_retirement','other_parent_charts','general_QUBOs','an_amortized_uniform_6r_minus_C_family']),
        odd_divisor_screen=dict(report='round1002/remainders.json',patterns=len(sample['new_patterns']),seconds=sample['seconds'],
            distinct_function_cosets_in_sample=12,direct_lifts_in_sample=4,all12_sample_cosets_in_old_bank=True,
            sample_is_NOT_complete=True,
            novelty_report='round1004/novelty3.json',fresh_full_arithmetic_dual_CNF_RUP_replay='round1003/local_divisor3.json',
            novelty_proof_sha256=odd['proof_sha256'],CNF_variables=odd['CNF_variables'],CNF_clauses=odd['CNF_clauses'],
            independent_RUP=odd_local['independent_replay'],
            consequence='Every feasible independent divisor3 adjacent-root cell on this care has output inside the full GF2 affine-quadratic truth space.',
            does_NOT_mean='Not every such function has a one-clique representation. This does NOT exclude divisor3carry improvements or coupled-output constructions.'),
        teacher_preserving_divisor_probe=dict(report='round998/divisors.json',outputs=8,
            all_numerical_LP_max_divisors=2,seconds=fixed_divisors['seconds'],
            no_integer_attempts_needed_by_LP_filter=True,no_exact_infeasibility_claim_from_float_LP=True),
        verified_recurrence_target=dict(identity='V(r+1)=V(r)+2+g(r)',
            sufficient_invariant='g(r)+Phi(r+1)-Phi(r)<=4,with Phi>=0 and fixed base;then V(r)<=6r-C.',
            no_such_all_width_invariant_proved=True,maxQ2_and_NNZ_linear_and_bounded_degree_require_separate_uniform_accounting=True,
            inverse_leaf_alone_NOT_range_safe_factoring_or_forward_multiplication_algorithm=True),
        regressions=regression,resources=resource,failed_jobs=failed,
        failures_are_NOT_scientific_infeasibility=dict(round991='Control complement gauge fixed;then exact control passes992.',
            round996='Gurobi scalar Var/NumPy MLinExpr API error;repaired MVar model completes998.',
            round999='Synthetic input destination directory missing at upload;confirmed failed job,input repaired,successful bounded rerun1001.'),
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resource),
        maximum_sampled_campaign_peak_bytes=max(r['sampled_peak_bytes']for r in resource),
        minimum_host_available_bytes=min(r['minimum_host_available_bytes']for r in resource),
        all_owned_jobs_terminal=True,all_essential_evidence_local=True,server80_not_used=True,
        uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='Stop increasing even scalar cell divisors on parentA:the complete alphabet reduction closes that route. Divisor3novel ANF is also excluded here,but non-clique quadratic outputs remain possible. Prefer a coupled-output/state-retirement or alternate-chart transition,with genuine full-care QUBO feasibility and complete COPY/offset accounting. A finite6r-Cfit is not a constructor;require a width-independent bounded-potential transition. Never.80;only.78/.111with aggregate hard RAM and CPU<=half,swap0.')
    output=D/'round982_1004_progress.json';atomic_json(output,report)
    print(dict(report=str(output),catalog_gains=0,tests=regression['tests'],
               maximum_aggregate_hard_GiB=report['maximum_aggregate_owned_hard_RAM_bytes']/2**30),flush=True)
    return report


if __name__=='__main__':run()
