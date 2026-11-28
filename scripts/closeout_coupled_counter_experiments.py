"""Record finite coupled-output experiments without a false catalog gain."""
from pathlib import Path
import hashlib,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'
def read(name):return json.loads((D/name).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    previous=read('round982_1004_progress.json');main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(main)!=previous['main_catalog_sha256']:raise ValueError('main catalog changed')
    for name,digest in previous['companion_catalogs_unchanged'].items():
        if sha(ROOT/'sat_qubo/data'/name)!=digest:raise ValueError('companion catalog changed')
    pair=read('round1015/counterA.json');small=read('round1008/counterA.json');four=read('round1012/counterA.json')
    if (not pair['complete_generated_grammar']or pair['status']!='bounded_constructive_scan_no_coupled_carry_gain'
            or pair['tested_range_valid_counts']!=small['tested_range_valid_counts']+four['tested_range_valid_counts']
            or pair['distinct_generated_counter_function_cosets']!=776635
            or pair['paired_exact_complement_checks']!=93*776635):
        raise ValueError('paired constructed-family coverage incomplete')
    old=read('round1007/counterA.json');continued=read('round1010/counterA.json');projected=read('round1011/counterA.json')
    if (continued['resume_checkpoint_sha256']!=sha(D/'round1007/counterA.json')
            or projected['resume_checkpoint_sha256']!=sha(D/'round1010/counterA.json')
            or not projected['resume_exact_affine_phase_reparameterization']
            or continued['active_care_rows']!=217 or projected['active_care_rows']!=217
            or any(r['status']!='coupled_counter_search_unresolved_NOT_infeasibility'for r in(old,continued,projected))):
        raise ValueError('persistent coupled-counter checkpoint binding failed')
    for name in('round1006/fixed_control.json','round1006/free_control.json','round1007/lazy_control.json','round1011/projected_control.json'):
        if read(name)['status']!='verified_coupled_counter_exchange_REQUIRES_native_compilation':raise ValueError('known synthetic counter control failed')
    fresh=read('round1009/replayed_after_cache_namespace_fix.json')
    if fresh['status']!='fresh_actual_parent_divisor3_output_quadraticity_exclusion_RUP_verified':raise ValueError('prior proof did not survive cache repair')
    resource=[];failed=[]
    for number in(1005,1006,1007,1008,1010,1011,1012,1014,1015):
        r=read(f'round{number}/campaign_summary.json');limits=r['limits'];cap=sum(map(int,r['concurrent_owned_memory_caps'].values()))
        if(r['status']not in('complete','complete_with_failed_jobs')or r['unstarted_jobs']
                or str(limits['memory.swap.max'])!='0'or cap>134909212672 or len(r['affinity'])>64
                or 'oom_kill 0'not in r['final_memory_events']):raise ValueError('unsafe/nonterminal campaign')
        resource.append(dict(round=number,status=r['status'],hard_RAM_bytes=int(limits['memory.max']),
            aggregate_owned_hard_RAM_bytes=cap,sampled_peak_bytes=r['peak_cgroup_bytes'],
            CPU_affinity_count=len(r['affinity']),minimum_host_available_bytes=r['minimum_system_available_bytes'],swap_limit_bytes=0,OOM_kills=0))
        failed.extend(dict(round=number,**job)for job in r['jobs']if job['returncode'])
    xml=ET.parse(D/'round1013/regression.xml').getroot();suites=list(xml.iter('testsuite'))
    tests={k:sum(int(s.attrib.get(k,0))for s in suites)for k in('tests','failures','errors','skipped')}
    if tests['failures']or tests['errors']or tests['tests']!=65:raise ValueError('focused regression not green')
    archive=D/'round1013/coupled_counter_sources.zip'
    if not archive.exists():raise ValueError('reproducible source snapshot not archived')
    report=dict(format='cryptoqubo.coupled-counter-research-progress.v1',date='2026-10-25',goal_status='active',
        previous_goal_turn_classification='progress:complete even-divisor alphabet reduction and independently replayed divisor3quadraticity boundary',
        this_goal_turn_classification='progress:complete finite two-output construction and paired exchange scans;validated persistent general counter query,still unresolved',
        catalog_improvements=0,new_moduli=0,main_catalog_sha256=sha(main),authoritative_snapshot=previous['authoritative_snapshot'],
        companion_catalogs_unchanged=previous['companion_catalogs_unchanged'],
        alternate_parentB=dict(reports=['round1005/fourB.json','round1005/eightB.json'],
            four_cell_geometry='50.08sUNKNOWN,NOT infeasible',joint_count_search='100.04s,verified9cell incumbent,no8cell result;NOT optimality',
            no_parentA_lower_bound_transferred=True),
        genuine_coupled_primitive=dict(formula='(S-2u-4v)*(S-2u-4v-1)/2',integer_affine_count_range=[0,7],
            outputs=2,unique_output_on_care=True,global_nonnegativity_by_integer_adjacent_root_identity=True,
            output_parity='u XOR v = 1 exactly for S mod8 in{2,3,4,5}',
            source='scripts/search_coupled_counter_carry_exchange.py',
            exact_target='Replace ANY3+oldcarryfunctions by2newstates,up to ANYphysical affine phase,on the complete fixed33input/2048row parentA care.',
            synthetic_controls='Known full7input count accepts fixed and unfixed hints,lazy rows,and projected phase. Synthetic3equal truth functions are NOT a modular catalog improvement.',
            frontend='Integer-invertible34row minor;102Boolean minor-count bits;shared signed-range and residue BDDs.',
            eager_frontier='420000BDDnode safety guard at18.12s,NOT infeasibility',
            lazy_frontier='49->193->217enforcedcare rows;actual fullcare violations drive source constraints;all candidates so far rejected',
            persistent_checkpoint='round1011/counterA.json',
            general_family_still_unresolved=True),
        exact_phase_elimination=dict(identity='For h=bit1(S) XOR bit2(S),h+C*h_minor equals old_selected+C*old_selected_minor mod2. C=A*N and N*A_minor=I.',
            eliminates=34,remaining_search_parameters=110,
            preserves_full_candidate_family=True,minor_constraints_retained=True,
            original_checkpoint_CNF=[continued['CNF_variables'],continued['CNF_clauses']],
            projected_checkpoint_CNF=[projected['CNF_variables'],projected['CNF_clauses']],
            native_rebuild_checkpoint_hashes_checked=True,
            no_measured_speedup_claim='Projected90s run produced no new candidate;fewer independent parameters did NOT reduce CNF size or prove a faster solve.'),
        constructive_count_grammar=dict(reports=['round1008/counterA.json','round1012/counterA.json'],
            family='S=constant+sum of1..4DISTINCT signed existing count forms+beta*one complete real-affine Boolean root,beta=-4..4;full actual care0..7required.',
            known_roots=849,nonzero_signed_base_rows=848,counts_1_to_3=714318,counts_exactly4=185297,
            total_range_valid_candidate_checks=899615,counts_are_NOT_claimed_unique=True,
            all219oldsubsets_of_size3plus_have_nonzero_affine_coset=True,
            zero_base_rows_cannot_help_because_their_counter_function_is_affine=True,
            complete_for_this_generated_grammar=True,no_single_counter_exchange=True,
            not_all_affine_counts_radices_or_QUBOs=True),
        paired_counter_exchange=dict(report='round1015/counterA.json',
            reason='A single counter matching a quadratic old subset forces its higher-order part to vanish;two counters may cancel higher-order parts jointly.',
            new_output_cost=4,old_target_subsets='All93subsets of8oldstates with size>=5;matching classes retain the largest saving.',
            distinct_counter_function_cosets=776635,full_truth_affine_coset_bits=2048,
            exact_pair_complement_checks=72227055,generated_candidate_checks=899615,
            complete_generated_grammar=True,no_pair_exchange=True,seconds=pair['seconds'],
            initial_dictionary_guard='round1014stopped at150000classes with249962496sampled bytes;NOT infeasibility. Memory cap stayed6GiB;larger finite dictionary in1015completed at770949120sampled bytes.',
            negatives_are_deterministic_scan_results_NOT_independent_global_infeasibility_certificates=True,
            no_general_multioutput_or_linear_compiler_impossibility=True),
        implementation_safety=dict(shared_BDD_cache_namespace_fixed=True,
            regression='A range predicate and residue predicate with colliding old tuple keys must not share a cached node.',
            prior_exact_divisor3proof_freshly_rebuilt_and_RUP_replayed_after_fix='round1009/replayed_after_cache_namespace_fix.json',
            code_archive='round1013/coupled_counter_sources.zip',code_archive_sha256=sha(archive)),
        regressions=tests,resources=resource,failed_jobs=failed,
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resource),
        maximum_sampled_peak_bytes=max(r['sampled_peak_bytes']for r in resource),
        minimum_host_available_bytes=min(r['minimum_host_available_bytes']for r in resource),
        all_jobs_terminal=True,all_essential_evidence_local=True,server80_not_used=True,
        uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='Do not repeat short-count one-counter or paired-counter scans:the full1..4oldcount+one-root grammar is finished. A different weighted collective exchange remains:ONE two-output counter plus ONE scalar one-output cell costs3and may replace4+oldstates. The four-output paired scan does NOT test this. Filter counter functions by valid quadratic-moment checks before matching them against the existing131094scalar-cell bank;an exact full-truth complement lookup decides each retained candidate. Preserve general217row projected counter checkpoint,but do not cold-run the same90squery without a structural change. Truly general multioutput relation cells/state retirement remain needed for a uniform compiler. Never.80;only.78/.111with aggregate enforced RAM/CPU<=half,swap0.')
    target=D/'round1005_1015_progress.json';atomic_json(target,report)
    print(dict(report=str(target),catalog_gains=0,tests=tests['tests'],paired_checks=pair['paired_exact_complement_checks']),flush=True);return report


if __name__=='__main__':run()
