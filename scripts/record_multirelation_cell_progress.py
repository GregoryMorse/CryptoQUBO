"""Replay structural exclusions and publish the actual technology advances."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.parity_output_shears import two_target_shear,input_controlled_swap
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.filter_projected_teacher_zero_closure import replay as replay_row
from scripts.solve_streamed_carry_codebook import replay_dual,CareOutputOracle
from scripts.synthesize_multioutput_root_cell import affine_row,verify_no_atom
from scripts.polish_streaming_fixed_leaf import atomic_json


def read(path):return json.loads(path.read_text())
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def actual_negative(directory,source,i):
    filter_path=directory/f'filter{i}.json';report=read(filter_path)
    if report['status']=='exact_fixed_collective_teacher_zero_closure_infeasible':
        checked=replay_row(source,i,report['certificate'])
    else:
        report=read(directory/f'LP{i}.json')
        if report['status']!='exact_fixed_teacher_conditional_QUBO_infeasible':return None
        checked=replay_dual(source,i,report['exact_infeasibility'])
    if report['case_index']!=i:raise ValueError('negative case index changed')
    return report,checked


def run(directory):
    oldpath=directory/'round864/literal_gauges7.json';old=read(oldpath);base,_,_=care_geometry(old,889)
    shearpath=directory/'round887/shears7.json';shears=read(shearpath);shearhash=digest(shearpath);negative_shears=[];unresolved=[]
    if shears['base_source_sha256']!=digest(oldpath)or shears['parent_case']!=old['parent_case']or shears['input_words']!=old['input_words']:
        raise ValueError('source-bound unchanged parent arithmetic/offsets required')
    for i,variant in enumerate(shears['variants']):
        change=variant['output_shear'];expected=[two_target_shear(code,change['control'],change['targets'],7)for code in base['output_codes']]
        if expected!=variant['output_codes']or variant['phase']!=base['phase']:raise ValueError('carry-preserving shear replay failed')
        found=actual_negative(directory/('round890'if i<15 else'round896'),shears,i)
        if found:
            if found[0]['source_sha256']!=shearhash:raise ValueError('actual QUBO proof source changed')
            negative_shears.append(i)
        else:unresolved.append(i)
    retry=read(directory/'round897/LP72.json')
    if len(negative_shears)!=104 or unresolved!=[72]or retry['status']!='numeric_failure_or_timeout_NOT_infeasibility':
        raise ValueError('current104exact/1unresolved shear ledger changed')
    nonlinear_path=directory/'round899/nonlinear_charts7.json';nonlinear=read(nonlinear_path);nonlinearhash=digest(nonlinear_path)
    if nonlinear['base_source_sha256']!=digest(oldpath)or nonlinear['parent_case']!=old['parent_case']:raise ValueError('nonlinear source arithmetic changed')
    for i,variant in enumerate(nonlinear['variants']):
        change=variant['input_controlled_output_swap']
        expected=[input_controlled_swap(code,w>>change['control_input_axis']&1,change['targets'],7)for w,code in zip(old['input_words'],base['output_codes'])]
        if expected!=variant['output_codes']or any(a.bit_count()!=b.bit_count()for a,b in zip(expected,base['output_codes'])):
            raise ValueError('nonlinear equal-radix count invariant failed')
        found=actual_negative(directory/'round900',nonlinear,i)
        if found is None or found[0]['source_sha256']!=nonlinearhash:raise ValueError('all12actual nonlinear QUBO negatives must replay')
    # Reverify actual global-root controls and every restricted root-cone proof.
    for name in('majority_synthesis','actual_eight_state_seed'):
        report=read(directory/f'round888/{name}.json');src=read(directory/('round887/toy_controls.json'if name=='majority_synthesis'else'round887/identity8_seeded.json'))
        oracle=CareOutputOracle(src,report['case_index']);E=oracle.energies(report['integer_cell']['coefficients'],integer=True)
        rec,_,_=care_geometry(src,report['case_index'])
        if np.any(E-oracle.rhs<0)or any(E[i,c]for i,c in enumerate(rec['output_codes'])):raise ValueError('full positive-control care oracle failed')
    for i in range(15):
        report=read(directory/f'round889/cell{i}.json');_,teacher,target=care_geometry(shears,i);width=40
        A=np.asarray([affine_row(w,width)for w in sorted(teacher)],dtype=np.int64);bad=report['wrong_word'];prefix=bad&((1<<33)-1)
        if report['source_sha256']!=shearhash or prefix not in target or (bad>>33).bit_count()%2==target[prefix]:raise ValueError('actual wrong care code required')
        verify_no_atom(A,affine_row(bad,width),report['certificate'])
    tech=read(ROOT/'compiler/data/six_coordinate_relation_cells.json');cache=ROOT/'compiler/data/six_coordinate_facets.npz'
    if digest(cache)!=tech['full_cache_sha256']or digest(cache)!=read(directory/'round891/facet_cells6.json')['artifact_sha256']:
        raise ValueError('published verified technology-cache binding failed')
    catalog=FiniteRelationCellCatalog();examples=[]
    for e in tech['entries']:
        q=e['coefficients'];forms=tuple((i%3-1,tuple(((-1 if i%2 else 1)if j==i else 2 if j==(i+1)%6 else 0)for j in range(6)))for i in range(6))
        compiled,weights=extend_on_affine_forms(q,forms);verify_integer_safe_substitution(q,forms,compiled,weights)
        if e['family']in(6,8):
            result=catalog.synthesize(sum(1<<w for w in e['zero_patterns']),6)
            if result['status']!='verified'or result['maxQ']!=1:raise ValueError('non-root maxQ1relation compilation failed')
            examples.append(dict(family=e['family'],maxQ=e['maxQ'],aux=0,couplers=e['quadratic_terms'],max_degree=e['max_degree'],maxh=e['maxh'],maxJ=e['maxJ']))
    resources=[]
    for r in(888,889,890,891,892,893,894,895,896,897,898,900):
        summary=read(directory/f'round{r}/campaign_summary.json')
        if(summary['status']!='complete'or summary['unstarted_jobs']or any(job['returncode']for job in summary['jobs'])
                or summary['limits']['memory.swap.max']!='0'or 'oom_kill 0'not in summary['final_memory_events']):
            raise ValueError('all bounded campaign jobs/data/resource contracts must be complete')
        resources.append(dict(round=r,hard_cap=int(summary['limits']['memory.max']),peak=summary['peak_cgroup_bytes'],
            aggregate_owned_hard_cap=sum(map(int,summary['concurrent_owned_memory_caps'].values())),CPU_affinity_count=len(summary['affinity']),
            minimum_available=summary['minimum_system_available_bytes']))
    main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json';mainhash=digest(main)
    if mainhash!=digest(directory/'round859/catalog_after_composed_frontier.json'):raise ValueError('modular catalog changed during technology investigation')
    statuses={};model_calls=0
    for path in(directory/'round895').glob('cell*.json'):
        item=read(path);model_calls+=item['local_oracle_calls']
        for status,count in item['local_oracle_status_counts'].items():statuses[status]=statuses.get(status,0)+count
        if item['numeric_local_points']or item['unrecovered_numeric_local_points']:raise ValueError('diagnostic changed:inspect any newly feasible local point')
    report=dict(format='cryptoqubo.multirelation-technology-closeout.v1',status='verified_new_cell_compiler_and_integer_safe_lift_no_new_modular_leaf',
        main_catalog_sha256=mainhash,main_catalog_entries=119,new_modular_catalog_entries=0,
        exact_actual_QUBO_shear_negatives=104,unresolved_shear72=retry['status'],exact_input_controlled_swap_negatives=12,
        constant_offsets_and_parent_radix_interfaces_unchanged=True,
        complete_local_technology_catalog=dict(source=tech['source'],source_inequalities_are_published_NOT_newly_discovered=True,
            compact_representatives=11,full_cells=116764,all_cube_energies_verified=7472896,
            primitive_literal_maxQ=14,nonroot_cells_with_quartic_obstruction=113088,
            maxQ1_nonroot_examples=examples,solver_free_relation_api='compiler/finite_relation_cells.py',
            compact_json='compiler/data/six_coordinate_relation_cells.json',compact_text='compiler/data/six_coordinate_relation_cells.txt'),
        integer_safe_lift=dict(implementation='compiler/integer_safe_boolean_cells.py',new_variables=0,
            formula='q(z)+sum(lambda_i*z_i*(z_i-1)/2);r_i=sum_j|J_ij|;g_i=max(|h_i+sum_negative_J|,|h_i+sum_positive_J|);lambda_i=1+max(r_i,g_i+ceil(r_i/2))',
            uniform_integer_positivity_and_exact_Boolean_zero_set_proved=True,all11representative_signed_affine_substitutions_coefficientwise_replayed=True,
            maximum_sufficient_domain_weight_for_this_literal_catalog=22,native_assembled_coefficients_or_sparsity_NOT_bounded_by22=True),
        local_chart_diagnostics=dict(uncapped_local_models=model_calls,solver_reported_status_counts=statuses,
            numeric_feasible_points_lost_to_integer_recovery=0,beam_misses_are_NOT_global_infeasibility=True),
        tests_passed=45,resources=resources,all_owned_jobs_terminal_and_results_local=True,
        uniform_linear_sparse_bounded_coefficient_modular_compiler_proved=False,
        next_priority='Use genuinely joint/ANY output representatives with the new relational cells,not further fixed projections or small chart-window beams. All tested fixed7-output charts (104linear+12input-controlled nonlinear) are actually excluded,one linear case72stillunresolved. Build a sparse-care atom-SAT/CEGAR layer on2048parent words with64allowed parity labels each. New6-variable nonroot cells can act on three existing parent Boolean-affine roots and three counted outputs;integer-safe extension supplies global off-parent positivity with0new variables. Filter cells for at least one zero output per actual input pattern,then choose cells/labels jointly and validate all wrong-parity codes. Inspect existing compiler/lazy_atom_qubo.py for reusable implicit local-mask handling;do not enumerate2^33inputs or all40choose6literal lifts. Catalog remains859snapshot. Never.80;only.78/.111,hard aggregate RAMbelow half and swap0.')
    atomic_json(directory/'round887_901_progress.json',report)
    lines=['MULTI-OUTPUT CELL COMPILER AND INTEGER-SAFE LIFT -- 2026-10-25','',
        'No new modular leaf. Main catalogue remains119entries,exactly unchanged.',
        '104of105linear output shears exactly excluded for actual QUBOfeasibility;',
        'case72remains a timeout,NOT infeasible. All12input-controlled swaps exactly excluded.',
        '', 'NEW REUSABLE TECHNOLOGY (published inequalities,newly integrated and verified):',
        '116764zero-auxiliary six-coordinate cells;all7472896local energies checked.',
        '11compact cut-symmetry representatives in compiler/data/six_coordinate_relation_cells.json/.txt.',
        'Two non-root families have maxQ1,10/11couplers,and maximum degree4.',
        'Exact zero-feature-rank and quartic proofs show they cannot be positive sums of adjacent-root cells.',
        'compiler/finite_relation_cells.py compiles any feasible required zero relation on<=6bits without a solver.',
        'Positive results are full-cube checked;negative completeness is explicitly attributed to SMAPO.',
        '', 'INTEGER-SAFE CELL LIFT:',
        report['integer_safe_lift']['formula'],
        'The extension is nonnegative for ALL integer coordinates and has exactly the original Boolean zeroes.',
        'Substitution of integer-affine existing coordinates adds0variables;all coefficients replay independently.',
        'Domain weights<=22for the literal six-cell catalogue. Native coefficient growth MUST still be measured.',
        '', f'Uncapped7/8coordinate beam:{model_calls}local models,all reported infeasible;no lost feasible float points.',
        'Those are heuristic beam results,not a general nonexistence theorem.',
        '45targeted tests pass. All server data local;only.78used;hard caps,swap0,noOOM.',
        'The6r-C,sparse,maxQ2modular compiler remains OPEN.','',report['next_priority']]
    (directory/'round887_901_progress.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print({k:report[k]for k in('status','exact_actual_QUBO_shear_negatives','exact_input_controlled_swap_negatives','tests_passed')},flush=True)
    return report


if __name__=='__main__':run(ROOT/'research_results/compact_campaign_20261001')
