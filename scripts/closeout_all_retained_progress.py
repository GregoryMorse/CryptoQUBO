"""Close exact retained-count experiments and the consequential teacher correction."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import hashlib,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'


def read(name):return json.loads((D/name).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    previous=read('round1032_1044_progress.json');main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(main)!=previous['main_catalog_sha256']:raise ValueError('main catalog changed')
    for name,digest in previous['companion_catalogs_unchanged'].items():
        if sha(main.parent/name)!=digest:raise ValueError('companion catalog changed')
    teacher=read('round1055/teacher_audit.json');models=read('round1058/models.json');cuts=read('round1059/interval_cuts.json')
    if(teacher['states_not_related_by_integer_affine_difference']!=[2,3,7]or len(teacher['all28legacy_retained_real_spans_differ_witnesses'])!=28
            or teacher['unique_pair_chart_templates']!=146 or teacher['unchecked_pair_chart_templates']!=90
            or models['audited_models']!=147 or models['requested_models']!=147
            or models['status']!='all_submitted_finite_retained_count_models_independently_rebuilt'
            or sum(v['exact_phase_rejections_replayed']for v in cuts['phase_portfolios'])!=988
            or sum(v['universal_interval_cuts_replayed']for v in cuts['phase_master_checkpoints'])!=1440):raise ValueError('teacher/model/cut audits incomplete')
    endpoints={};allcases=[]
    for name,paths in(
        ('technology',[D/'round1049/mask96.json',D/'round1049/mask9.json',*sorted((D/'round1051').glob('*/*mask*.json'))]),
        ('published',sorted((D/'round1053').glob('*/*mask*.json')))):
        paths=[p for p in paths if p.stem.startswith('mask')and p.stem[4:].isdigit()];rows=[]
        for path in paths:
            saved=json.loads(path.read_text());meta=saved['source_metadata'];mask=meta['removed_mask']
            if saved['solver_status']not in('INFEASIBLE','UNKNOWN'):raise ValueError('actual candidate requires native verification,not a negative closeout')
            rows.append(dict(mask=mask,solver_status=saved['solver_status'],seconds=saved['seconds'],path=path.relative_to(ROOT).as_posix()))
            chart=0 if name=='published'else sum(1<<j for j in(2,3,7)if not(mask>>j&1));allcases.append((mask,chart,saved['solver_status']))
        if len(rows)!=28 or len({r['mask']for r in rows})!=28:raise ValueError('pair endpoint coverage incomplete')
        counts=dict(Counter(r['solver_status']for r in rows))
        if counts!={'INFEASIBLE':25,'UNKNOWN':3}:raise ValueError('endpoint decisions changed')
        endpoints[name]=dict(counts=counts,unresolved_masks=sorted(r['mask']for r in rows if r['solver_status']=='UNKNOWN'),results=rows)
    hybrid=[]
    for path in sorted((D/'round1055').glob('*/portfolio.json')):
        saved=json.loads(path.read_text());hybrid.extend(saved['results'])
    if len(hybrid)!=90 or dict(Counter(r['solver_status']for r in hybrid))!={'UNKNOWN':10,'INFEASIBLE':80}:raise ValueError('hybrid coverage/decisions changed')
    allcases.extend((r['removed_mask'],r['teacher_chart'],r['solver_status'])for r in hybrid)
    if len({(mask,chart)for mask,chart,_ in allcases})!=146 or{mask for mask,_,status in allcases if status=='UNKNOWN'}!={24,72,80}:raise ValueError('deduplication or hard triangle localization failed')
    phase=read('round1048/control.json');simple=read('round1049/control.json');two=read('round1050/control/mask7.json');counter=read('round1052/control.json')
    if(phase['iterations']!=2 or phase['status']!='verified_all_phase_retained_count_REQUIRES_native_composition'
            or not phase['control']or simple['solver_status']!='OPTIMAL'or two['solver_status']!='OPTIMAL'
            or counter['solver_status']!='OPTIMAL'or not counter['fixed_control']):raise ValueError('end-to-end controls failed')
    grammar=read('round1056/counter.json')
    if not grammar['complete_generated_grammar']or grammar['count_candidates_range_tested']!=84375 or grammar['offset_candidates_checked']!=1346:raise ValueError('signed count grammar incomplete')
    triangle={}
    for name in('one_count','two_counts','coupled_counter'):
        saved=read('round1057/'+name+'.json')
        if saved['solver_status']!='UNKNOWN':raise ValueError('focused frontier changed;inspect its actual decision')
        triangle[name]=dict(status=saved['solver_status'],seconds=saved['seconds'])
    resources=[];failed=[]
    for number in range(1046,1059):
        path=D/f'round{number}/campaign_summary.json'
        if not path.exists():raise ValueError('essential campaign evidence missing '+str(path))
        r=json.loads(path.read_text());cap=sum(map(int,r['concurrent_owned_memory_caps'].values()))
        if(r['status']!='complete'or r['unstarted_jobs']or str(r['limits']['memory.swap.max'])!='0'
                or cap>134909212672 or len(r['affinity'])>64 or 'oom_kill 0'not in r['final_memory_events']):raise ValueError('unsafe or incomplete campaign')
        resources.append(dict(round=number,hard_RAM_bytes=int(r['limits']['memory.max']),aggregate_owned_hard_RAM_bytes=cap,
            sampled_peak_bytes=r['peak_cgroup_bytes'],CPU_affinity_count=len(r['affinity']),minimum_host_available_bytes=r['minimum_system_available_bytes'],swap_limit_bytes=0,OOM_kills=0))
        failed.extend(dict(round=number,**j)for j in r['jobs']if j['returncode'])
    suites=list(ET.parse(D/'round1059/regression.xml').getroot().iter('testsuite'));tests={k:sum(int(s.attrib.get(k,0))for s in suites)for k in('tests','failures','errors','skipped')}
    if tests!=dict(tests=102,failures=0,errors=0,skipped=0)or failed:raise ValueError('regression or campaign failed')
    archive=D/'round1059/all_retained_sources.zip'
    if not archive.exists():raise ValueError('reproducible code archive missing')
    report=dict(format='cryptoqubo.all-retained-count-research-progress.v1',date='2026-10-26',goal_status='active',
        previous_goal_turn_classification='progress:full3millioncell conditional-fanout family completed;no catalog gain;later teacher-scope correction below is essential',
        this_goal_turn_classification='progress:exact all-phase finite count model,independently rebuilt147models and2428integercuts;identified and repaired non-invariant retained-teacher substitution;localized unresolved cases,still no smaller leaf',
        catalog_improvements=0,new_moduli=0,variable_count_improvements=0,main_catalog_sha256=sha(main),authoritative_snapshot=previous['authoritative_snapshot'],
        companion_catalogs_unchanged=previous['companion_catalogs_unchanged'],
        scope_correction=dict(report='round1055/teacher_audit.json',
            issue='A Boolean output may be replaced by a GF2-parent-affine phase when only its parity class is used. Retaining that representative as a real-valued input to another count is NOT invariant in general.',
            changed_output_truths=7,changed_non_integer_affine_states=[2,3,7],all28legacy_retained_real_spans_differ=True,
            previous_technology_teacher_negatives_NOT_published_teacher_negatives=True,
            earlier_catalog_certificates_NOT_invalidated=True,
            repair='Default to literal published carry count forms. Every new model/portfolio stores exact teacher choice and form SHA. Phase-cut imports/resumes reject a different teacher digest.',
            pruning='Of two known representatives perstate,5integer-affine differences preserve unbounded count feasibility at fixed variable count. Only3nonlinearchoices matter;removed-state choices disappear modulo free phase. This reduces256teacher combinations times28pairs to146distinct templates. Does NOT preserve coefficient/NNZ objectives or cover all possible teachers.'),
        exact_model=dict(exporter='scripts/export_joint_retained_count.py',worker='scripts/solve_joint_retained_count_cp.py',
            formula='For S in0..3,h=floor(S/2)=binom(S,2)mod2. With even c0,its nonlinear part is clique(odd coefficients),plus bit1(ci)times each retained coordinate. Original-parent-affine terms are eliminated,not fixed.',
            constant_even_complete_by_S_to_3_minus_S_output_complement=True,
            all_integer_coefficient_bounds_derived_from_range_on_exact_rational_minor=True,no_guessed_coefficient_height=True,
            independent_source_model_array_rebuild='round1058/models.json',independent_models=147,
            single_count_template_scope_NOT_general_quadratization=True,
            calibrated_same_technology_target_timings=dict(mask96_CP_seconds=read('round1049/mask96.json')['seconds'],mask9_CP_seconds=read('round1049/mask9.json')['seconds'],
                phase_master_previous='Both same-target phase-master searches remained unresolved around60s. Not a general benchmark.')),
        all_retained_LP_portfolios=dict(reports=['round1046/portfolio.json','round1054/portfolio.json'],queries=988,
            phases='Raw/canonical only,not all phases',all988interval_obstructions_exactly_integer_replayed=True),
        unrestricted_phase_master=dict(checkpoints=['round1047/mask96.json','round1047/mask160.json','round1047/mask9.json','round1047/mask3.json'],
            teacher='LEGACYtechnology outputs ONLY',all_affine_phases_allowed=True,all_four_unresolved_NOT_infeasible=True,
            exact_weighted_theory_cuts=1440,binary_weighted_CNF_not_pseudopolynomial=True,
            positive_XOR_phase_control='round1048/control.json',resume_requires_matching_teacher_digest=True,
            not_recommended_to_cold_repeat_now_that_direct_residue_height_model_is_faster=True),
        pair_teacher_frontier=dict(endpoint_results=endpoints,hybrid_results=hybrid,distinct_pair_chart_templates=146,
            solver_reported_UNSAT=130,UNKNOWN=16,new_valid_points=0,
            every_UNKNOWN_pair_is_one_of=[24,72,80],hard_state_triangle=[3,4,6],
            hard_pairs=[[3,4],[3,6],[4,6]],UNSAT_NOT_independently_certified=True,
            no_global_auxiliary_or_linear_family_lower_bound=True),
        independent_and_coupled_counter_probes=dict(legacy_teacher='Technologyteacher,NOTpublishedteacher.',
            independent_two_cell_reports=['round1050/joint/mask224.json','round1050/joint/mask7.json','round1050/joint/mask42.json'],
            genuine_coupled_two_output_reports=['round1052/mask7.json','round1052/mask224.json','round1052/mask42.json'],
            each_family_mask7_solver_reported_UNSAT_other_two_UNKNOWN=True,
            full_range_fixed_counter_control='round1052/control.json',both_outputs_and_all8count_values_exercised=True),
        published_hard_triangle=dict(mask=88,teacher='Published exact outputs',three_new_count_primitive_models=triangle,
            all_timeouts_are_UNKNOWN_NOT_infeasible=True),
        solver_free_constructive_probe=dict(report='round1056/counter.json',teacher='Published exact outputs',removed_states=[3,4,6],
            family='Signed0/+-1combination of removed count forms plus even shifts-4/-2/0/2/4of retained bits and every valid constant offset.',
            raw_count_form_candidates=84375,range_valid_offset_candidates=1346,seconds=grammar['seconds'],no_gain_in_THIS_grammar=True),
        independent_interval_cut_audit='round1059/interval_cuts.json',regressions=tests,
        source_archive='round1059/all_retained_sources.zip',source_archive_sha256=sha(archive),resources=resources,
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resources),
        maximum_sampled_peak_bytes=max(r['sampled_peak_bytes']for r in resources),maximum_CPU_affinity_count=max(r['CPU_affinity_count']for r in resources),
        minimum_host_available_bytes=min(r['minimum_host_available_bytes']for r in resources),all_essential_evidence_local=True,all_owned_jobs_terminal=True,
        server80_not_used=True,uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='Do not re-run resolved one-count charts or cold phase-label masters. Preserve published teacher truth or explicit teacher SHA. The residual is consistently the3/4/6triangle. Separate odd-coefficient/retained-high-bit quadratic geometry from bounded count-height labelability on its remaining unresolved pair/triple cases;use exact LP height cuts or verified fixed-geometry points. Alternatively retire the implicated parent-history coordinates jointly in a multioutput window. Any positive requires full native/COPY/offset/unitcoverage proof before catalog promotion. No uniform6r-C,maxQ2,sparsecompiler or global minimum established. Never.80;only.78/.111,aggregate enforcedRAMandCPU<=half,swap0.')
    target=D/'round1046_1058_progress.json';atomic_json(target,report);print(dict(report=str(target),catalog_gains=0,teacher_templates=146,independent_models=147,tests=102),flush=True);return report


if __name__=='__main__':run()
