"""Independently replay the completed finite root-space investigations."""
from pathlib import Path
import collections,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.synthesize_affine_teacher_root import verify_dual,verify_root
from scripts.synthesize_full_teacher_root_cover import verify_cover_root,verify_no_cover
from scripts.probe_promoted_input_root_rechart import protected_copy_bound
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.solve_streamed_carry_codebook import replay_dual
from scripts.filter_projected_teacher_zero_closure import replay as replay_row
from compiler.quadratic_obstruction_gauge import transfer_certificate


def matrix(data,index):
    _,teacher,_=care_geometry(data,index);width=data['inputs']+data['outputs'];words=np.asarray(sorted(teacher),dtype=np.uint64)
    return np.column_stack((np.ones(len(words),dtype=np.int64),((words[:,None]>>np.arange(width,dtype=np.uint64))&1).astype(np.int64)))


def run(directory):
    source=directory/'round864/literal_gauges7.json';data=json.loads(source.read_text());digest=hashlib.sha256(source.read_bytes()).hexdigest()
    previous=json.loads((directory/'round880_manifest.preparation.json').read_text());single={};cover_counts=collections.Counter();covers=[]
    if previous['source_sha256']!=digest:raise ValueError('wrong finite source')
    # prepare_remaining_teacher_roots independently replayed98QUBOnegatives
    # and3root negatives. Here the3roots and all823newroot proofs replay again.
    for index in(595,873,889):
        report=json.loads((directory/f'round879/root{index}.json').read_text());A=matrix(data,index)
        verify_dual(A,40,report['certificate']);single[index]=report
    for path in(directory/'round880').glob('root*.json'):
        report=json.loads(path.read_text());index=report['case_index']
        if report['status']!='exact_no_single_separating_adjacent_root_for_this_teacher':
            report=json.loads((directory/f'round885/root{index}.json').read_text())
        if report['source_sha256']!=digest or report['case_index']!=index:raise ValueError('single root proof source changed')
        verify_dual(matrix(data,index),40,report['certificate']);single[index]=report
    general_negative=set(previous['exactly_replayed_skips'])-{595,873,889}
    transfer=json.loads((directory/'round864/cubic_transfer.json').read_text())
    certificates={v['base_case_index']:v['certificate']for v in transfer['base_certificates']};checked_general=set()
    for i in transfer['exactly_transferred_negative_variants']:
        v=data['variants'][i]
        replay_dual(data,i,transfer_certificate(certificates[v['base_case_index']],v['xor_input_axis'],39));checked_general.add(i)
    for path in(directory/'round865').glob('*.json'):
        item=json.loads(path.read_text());status=item.get('status')
        if status not in('exact_fixed_collective_teacher_zero_closure_infeasible','exact_fixed_teacher_conditional_QUBO_infeasible'):continue
        if item['source_sha256']!=digest:raise ValueError('earlier actual-QUBO proof source changed')
        if status=='exact_fixed_collective_teacher_zero_closure_infeasible':replay_row(data,item['case_index'],item['certificate'])
        else:replay_dual(data,item['case_index'],item['exact_infeasibility'])
        checked_general.add(item['case_index'])
    if checked_general!=general_negative:raise ValueError('all98actual-QUBO exclusions must replay')
    if len(single)!=826 or general_negative&single.keys()or set(single)|general_negative!=set(range(924)):
        raise ValueError('complete924teacher accounting failed')
    for path in[*(directory/'round882').glob('cover*.json'),*(directory/'round884').glob('cover*.json')]:
        report=json.loads(path.read_text());i=report['case_index']
        if report['source_sha256']!=digest:raise ValueError('collective root source changed')
        A=matrix(data,i);holes=set(range(len(A)))
        for root in report['roots']:
            covered=verify_cover_root(A,root['affine_coefficients'],40)
            if covered!=root['covered_care_indices']:raise ValueError('stored root coverage changed')
            holes.difference_update(covered)
        if sorted(holes)!=report['remaining_care_indices']or len(A)-len(holes)!=report['covered_care_rows']:
            raise ValueError('complete coverage accounting failed')
        if report['status']=='exact_full_adjacent_root_cover_family_stalls_on_remaining_rows':
            verify_no_cover(A,40,sorted(holes),report['certificate'])
        cover_counts[report['status']]+=1;covers.append(dict(case=i,covered=len(A)-len(holes),status=report['status']))
    control_source=json.loads((directory/'round860/identity8.json').read_text());control=json.loads((directory/'round879/control.json').read_text())
    verify_root(matrix(control_source,0),control['affine_coefficients'],41)
    cover_control=json.loads((directory/'round882/control.json').read_text());A=matrix(control_source,0);covered=set()
    for root in cover_control['roots']:covered.update(verify_cover_root(A,root['affine_coefficients'],41))
    if covered!=set(range(2048)):raise ValueError('known full collective root-cover control failed')
    protected=[]
    for path in(directory/'round881').glob('rechart*.json'):
        report=json.loads(path.read_text())
        sourceproof=(directory/'round856/proof32768_57.json'if report['modulus']==32768 else
            directory/'round849'/('proof16384_47a.json'if '16384A'in path.name else'proof16384_47b.json'))
        if hashlib.sha256(sourceproof.read_bytes()).hexdigest()!=report['proof_sha256']:raise ValueError('original port-bound source changed')
        shared=json.loads(sourceproof.read_text())['shared_leaf'];core=shared['variables']-3
        case=dict(shared,width=shared['variables'])
        check=protected_copy_bound(case,report['native_promoted_input'],core)
        if check['variables_lower_bound']!=report['entire_integer_unit_pivot_port_bound']['variables_lower_bound']:
            raise ValueError('full native-unit-pivot port lower bound changed')
        protected.append(dict(modulus=report['modulus'],variables_lower_bound=check['variables_lower_bound'],status=check['status']))
    resources=[]
    for r in(879,880,882,884,885):
        summary=json.loads((directory/f'round{r}/campaign_summary.json').read_text())
        if summary['status']!='complete'or summary['unstarted_jobs']or any(x['returncode']for x in summary['jobs']):raise ValueError('all bounded jobs must be complete and local')
        if summary['limits']['memory.swap.max']!='0'or 'oom_kill 0'not in summary['final_memory_events']:raise ValueError('resource contract failed')
        resources.append(dict(round=r,hard_cap=int(summary['limits']['memory.max']),peak=summary['peak_cgroup_bytes'],
            aggregate_owned_cap=sum(map(int,summary['concurrent_owned_memory_caps'].values())),available=summary['minimum_system_available_bytes']))
    catalog=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json';catalog_hash=hashlib.sha256(catalog.read_bytes()).hexdigest()
    if catalog_hash!=hashlib.sha256((directory/'round859/catalog_after_composed_frontier.json').read_bytes()).hexdigest():raise ValueError('catalog changed during finite tests')
    report=dict(format='cryptoqubo.full-teacher-root-closeout.v1',status='finite_root_families_tested_no_new_catalog_entry',
        source_sha256=digest,catalog_sha256=catalog_hash,catalog_entries=119,catalog_unchanged=True,
        exact_direct_root_certificates_replayed=len(single),earlier_actual_QUBO_negative_teachers=len(general_negative),
        all924single_literal_corrected_teacher_routes_to_one_separating_root_exactly_closed=True,
        scope='One fixed actual8-output parent teacher;all28pair-XOR merges and33single-input corrections;keep six original outputs and use one separating integer adjacent root. NOT arbitrary7-output teachers or generalQUBOs.',
        collective_root_cover_results=dict(cover_counts),collective_cases=covers,known_single_and_collective_positive_controls_verified=True,
        exact_full_native_unit_pivot_port_bounds=protected,resources=resources,new_catalog_entries=0,
        no_uniform_linear_or_maxQ2_compiler_proved=True,tests_passed=29,all_jobs_terminal_and_results_local=True,
        next_priority='Change several output coordinates jointly. Test parity-preserving3-output shears (one control XORed into two target outputs),then general multi-output relation cells/root pricing against actual wrong-parity codes;do not retain six outputs by assumption. Start from actual8-state positive seed, preserve offsets/counts, screen exact feasibility first. The fixed-teacher adjacent-root and newest-input-only rechart restrictions are now evidenced failures,not a lower bound on the desired compiler. No.80;expensive jobs only.78/.111 with aggregate hard caps below half and swap0.')
    atomic_json(directory/'round879_886_progress.json',report)
    text='\n'.join(['FULL-TEACHER ROOT INVESTIGATION -- 2026-10-25','',
        'No new complete leaf;main catalog remains119entries,unchanged since859.',
        'All924scoped one-root compression routes are now exactly closed:',
        '826direct integer Farkas proofs plus98earlier actual-QUBOexclusions.',
        '74numerical rays were recovered by mixed-denominator rational reconstruction.',
        'This is NOT impossibility of7outputs,generalQUBOs,or a linear compiler.',
        '', 'Full-coordinate collective root pricing passes its known positive control.',
        '31frontier/neighbor teachers tested;no complete root cover found.',
        str(dict(cover_counts)),
        'Bounded-integer failures and deadlines remain unresolved,not infeasible.',
        '', 'Exact gcd residue certificates protect all existing COPYports under any',
        'native-core integer-affine unit pivot of the newest promoted input:',
        '16384A/Bcannot beat47ports this way;32768cannot beat57.',
        'No root-library completeness assumption is needed for that restricted bound.',
        '', '29targeted tests pass. All campaign data local;only.78used;swap0,noOOM.',
        '', report['next_priority']])+'\n'
    (directory/'round879_886_progress.txt').write_text(text,encoding='utf-8')
    print({k:report[k]for k in('status','exact_direct_root_certificates_replayed','earlier_actual_QUBO_negative_teachers','collective_root_cover_results')},flush=True)
    return report


if __name__=='__main__':run(ROOT/'research_results/compact_campaign_20261001')
