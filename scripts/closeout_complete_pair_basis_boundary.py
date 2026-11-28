"""Close the explicit1948-layout boundary without inflating its scope."""
from pathlib import Path
import hashlib,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.certify_recharted_coefficient_floor import replay_record

D=ROOT/'research_results/compact_campaign_20261001'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def run():
    source=D/'round783/all_basis35.json';full=read(source);digest=sha(source)
    if not full['all_matching_geometries_materialized']or len(full['cases'])!=1948:raise ValueError('incomplete census')
    by_id={r['id']:r for r in full['cases']};retiring={i for i,r in by_id.items()if any(d['retired_axes']for d in r['derivations'])}
    nonretiring=set(by_id)-retiring
    if len(retiring)!=1493 or len(nonretiring)!=455:raise ValueError('unexpected grammar boundary')
    exclusions={};hashes={}
    for p in [*(D/'round766').glob('case34_*.json'),*(D/'round785').glob('case*.json'),*(D/'round787').glob('case*.json')]:
        r=read(p)
        if r['status']!='exact_fixed_teacher_infeasible':continue
        if r['case_id']not in retiring or r['case']!=by_id[r['case_id']]['case']:raise ValueError('teacher changed')
        s=ROOT/r['source']
        if s not in hashes:hashes[s]=sha(s)
        if hashes[s]!=r['source_sha256']:raise ValueError('source binding failed')
        replay_farkas(r['case'],r['exact_proof']);exclusions[r['case_id']]=p.relative_to(D).as_posix()
    if set(exclusions)!=retiring:raise ValueError('not every retiring layout resolved')
    bounds={}
    for p in (D/'round789').glob('case*.json'):
        r=read(p);i=r['case_id']
        if i not in nonretiring or r['status']!='exact_fixed_basis_chart_coefficient_bound_verified':raise ValueError('unresolved coefficient bound')
        if r['case_index']!=full['cases'].index(by_id[i])or r['excluded_cap']!=6:raise ValueError('different stored chart or cap')
        replay_record(r,by_id[i],digest);bounds[i]=p.relative_to(D).as_posix()
    if set(bounds)!=nonretiring:raise ValueError('not every stored nonretiring layout bounded')
    upper=read(D/'round775/proof4096_35Q7.json')
    if upper['case']!=full['cases'][68]['case']or upper['metrics']['maxQ']!=7:raise ValueError('upper/lower chart mismatch')
    previous=read(D/'round746_782_progress.json');main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(main)!=previous['main_catalog_sha256']:raise ValueError('catalog changed outside this no-promotion round')
    for name,d in previous['strict_and_shared_catalog_hashes_unchanged'].items():
        if sha(ROOT/'sat_qubo/data'/name)!=d:raise ValueError('companion changed')
    resources=[]
    for n in (783,784,785,786,787,788,789,791):
        r=read(D/f'round{n}/campaign_summary.json');limits=r['limits'];aggregate=sum(map(int,r['concurrent_owned_memory_caps'].values()))
        if r['status']!='complete'or r['unstarted_jobs']or any(j['returncode']for j in r['jobs']):raise ValueError('nonterminal/failed batch')
        if (str(limits['memory.swap.max'])!='0'or aggregate>134909212672 or len(r['affinity'])>64
                or 'oom_kill 0'not in r['final_memory_events']):raise ValueError('resource audit failed')
        resources.append(dict(round=n,hard_RAM_bytes=int(limits['memory.max']),aggregate_owned_hard_RAM_bytes=aggregate,
            sampled_peak_cgroup_bytes=r['peak_cgroup_bytes'],CPU_affinity_count=len(r['affinity']),
            minimum_system_available_bytes=r['minimum_system_available_bytes'],swap_limit=0,OOM_kills=0))
    local=ET.parse(D/'round790/complete_local_regression.xml').getroot()
    suites=list(local.iter('testsuite'));tests={k:sum(int(s.attrib.get(k,0))for s in suites)for k in('tests','failures','errors','skipped')}
    if tests['failures']or tests['errors']:raise ValueError('local regression failed')
    native=(D/'round791/licensed_boundary_and_counter_regressions.log').read_text()
    if '30 passed'in native:pass
    else:raise ValueError('native licensed regression incomplete')
    counter=read(D/'round786/counter_carry.json')
    report=dict(format='cryptoqubo.complete-pair-basis-boundary.v1',date='2026-10-24',goal_status='active',
        previous_goal_turn_classification='progress:two independently verified catalog improvements plus complete root census',
        this_goal_turn_classification='progress:completed truncated finite geometry audit and1948exact layout decisions',
        public_catalog_gains=0,new_moduli=0,main_catalog_sha256=sha(main),strict_maxQ2_catalog_unchanged=True,
        finite_source_sha256=digest,source='round783/all_basis35.json',
        geometry_count=1948,count_histogram=full['count_histogram'],
        source_original_native_states=20,nonretiring_stored_layouts=455,retiring_stored_layouts=1493,
        exact_retiring_teacher_exclusions=exclusions,exact_nonretiring_cap6_exclusions=bounds,
        independently_replayed_total=1948,
        restricted_optimum=dict(variables=35,maxQ=7,upper='round775/proof4096_35Q7.json',
            matching_fixed_chart_lower='round788/bound35Q7.json',
            scope='These1948stored canonical one/two integer-affine-root unimodular basis layouts of one fixed parent chart only',
            other_Boolean_representatives_or_bit_complement_gauges_or_COPY_distributions_NOT_excluded=True,
            global_radix_or_general_QUBO_optimum_NOT_claimed=True),
        screen_first_full_followups=dict(new_nonretiring_screens=203,new_retiring_screens=1489,
            early_retiring_Farkas_certificates=1451,remaining38_closed_by_whole_cube_followup=True,
            numeric_floors_never_used_as_exact_certificates=True),
        new_counter_primitive=dict(implementation='scripts/synthesize_symplectic_counter_carry.py',
            formula='(S-2y-4z)(S-2y-4z-1)/2',seven_Boolean_affine_inputs=True,
            existing_z_reused_only_after_full_truth_identity=True,
            global_nonnegativity_by_integer_adjacent_root_lemma=True,
            rank_six_counter_plane_recognition='Exact symplectic6clique;rank drop independently replayed',
            next_carry_result=counter['status'],equal_rank_one_two_kernel_neighbors_screened=counter['initial_care_equivalent_rank_neighbors_examined'],
            candidate_counter_planes_found=counter['counters_screened'],
            general_gate_or_QUBO_infeasibility_NOT_claimed=True),
        regressions=dict(local=tests,native='30 passed;includes licensed Gurobi controls',
            local_artifact='round790/complete_local_regression.xml',native_artifact='round791/licensed_boundary_and_counter_regressions.log'),
        resources=resources,maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resources),
        all_owned_jobs_terminal_and_all_results_local=True,forbidden80_never_used=True,
        new16384_leaf=False,uniform_6r_minus_C_compiler_proved=False,
        next_priority='Use genuinely new nonlinear multi-output state functions,not more polishing of these stored layouts. Try rank-normal-form five-product carry coordinates,then exact LP feasibility of parity-preserving five-to-four collective projections with all four outputs counted. A conditional relation is not a leaf until off-parent nonnegativity,coefficient control,and full arithmetic interfaces are independently proved.')
    output=D/'round783_791_progress.json';atomic_json(output,report)
    output.with_suffix('.txt').write_text('\n'.join([
        'COMPLETE FINITE PAIR-BASIS BOUNDARY -- 2026-10-24','',
        'No new catalog entry this round. Current4096:35vars,0aux,maxQ7;8192:39vars,0aux,maxQ26.',
        'All1948stored canonical root-basis layouts now resolved with exact integer certificates:',
        '1493retiring required teachers infeasible;455nonretiring layouts exclude maxQ<=6.',
        'The existing35-variable Q7point attains this restricted finite-layout optimum.',
        'NOT a global radix/QUBO optimum;other witnesses,bit gauges,and physical COPY distributions remain outside scope.',
        '',
        'New7-input counter/high-bit reuse primitive is verified,but its tested carry beam found no match.',
        'No16384leaf,no all-width6r-C recurrence,no new maxQ2 claim.',
        'Next:new nonlinear collective multi-output coordinates,not unchanged fixed-root polishing.',
        'Local24passed,6license skips;native30passed including licensed controls.',
        'All completed native results retrieved;hard RAM caps below half host,swap0,no OOM kills.',
    ])+'\n')
    ledger_path=D/'campaign_ledger.json';ledger=read(ledger_path)
    ledger['latest_research_progress_artifact']=output.name
    ledger['complete_pair_basis_boundary_closeout']=dict(report=output.name,public_catalog_gains=0,
        exact_stored_layout_decisions=1948,restricted4096_optimum='35variables,maxQ7;stored canonical layouts ONLY',
        native_history_replacement_achieved=False,uniform_linear_compiler_proved=False,
        all_owned_jobs_terminal_and_results_local=True,next_priority=report['next_priority'])
    atomic_json(ledger_path,ledger);print(dict(report=output.as_posix(),decisions=1948,public_catalog_gains=0,
        maximum_owned_RAM_cap_bytes=report['maximum_aggregate_owned_hard_RAM_bytes']),flush=True);return report


if __name__=='__main__':run()
