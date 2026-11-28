"""Close profiled/native-XOR and genuine coupled/history counter experiments."""
from pathlib import Path
from collections import Counter
import hashlib,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
D=ROOT/'research_results/compact_campaign_20261001'


def read(name):return json.loads((D/name).read_text())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run():
    previous=read('round1060_1068_progress.json');main=ROOT/'sat_qubo/data/qubo_mod_n_eq_k.json'
    if sha(main)!=previous['main_catalog_sha256']:raise ValueError('main catalog changed')
    for name,digest in previous['companion_catalogs_unchanged'].items():
        if sha(main.parent/name)!=digest:raise ValueError('companion catalog changed')
    profiles={};radicals={}
    for number in(1069,1072,1076,1077):
        saved=read(f'round{number}/master.json');checked=read(f'round1078/radical{number}.json')
        if(checked['status']!='all_radical_cuts_exactly_verified_NOT_a_feasibility_decision'
                or checked['cuts']!=len(saved['cuts'])or saved.get('difference')is not None):raise ValueError('inspect a resolved or invalid geometry run')
        radicals[number]=dict(status=saved['status'],seconds=saved['seconds'],initial_cuts=saved['seed_dual_constraints'],final_cuts=len(saved['cuts']),
            queries=len(saved['queries']),last_SAT_status=saved['queries'][-1]['SAT_status'],audit=f'round1078/radical{number}.json',
            symbolic_primary_difference_bits=38,solver_only_variables=saved.get('native_variables',saved.get('SAT_variables')),
            native_XOR_clauses=saved.get('native_XOR_clauses'),native_solver_options=saved.get('native_solver_options'))
    fast=read('round1072/master.json')
    profiles=dict(report='round1072/master.json',stage_times=fast['stage_timings'],
        total_SAT_seconds=sum(q['SAT_seconds']for q in fast['queries']),periodic_checkpoint_writes=fast['periodic_checkpoint_writes'],
        selected_polar_ranks=dict(Counter(r for q in fast['queries']for r in q.get('selected_ranks',[]))),
        lower_polar_rank_is_heuristic_NOT_proven_optimal=True,
        diagnosis='After throttled checkpointing and exact vectorized replay,the dominant measured cost is SAT search,not LP/coefficient polish or JSON serialization.')
    counter=[]
    for number in(1071,1073):
        saved=read(f'round{number}/triangle88.json');checked=read(f'round1078/counter{number}.json')
        if saved['status']!='modular_counter_unresolved_NOT_infeasibility'or checked['status']!='all_counter_candidates_gates_and_constraints_exactly_replayed':raise ValueError('inspect changed counter outcome')
        counter.append(dict(round=number,status=saved['status'],seconds=saved['seconds'],queries=len(saved['queries']),
            exact_SAT_points=checked['exact_SAT_points'],range_cuts=checked['range_cuts'],phase_cuts=checked['phase_cuts'],
            solver_only_variables=saved['SAT_variables'],clauses=saved['SAT_clauses'],audit=f'round1078/counter{number}.json'))
    mip=read('round1074/triangle88.json');control=read('round1071/control.json');mcontrol=read('round1074/control.json')
    if(mip['status']!='direct_counter_unresolved_NOT_infeasibility'or mip['LP_solver_status']!=2 or mip['solutions']!=0
            or control['actual_count_values']!=list(range(8))or mcontrol['actual_count_values']!=list(range(8))):raise ValueError('complete counter model or controls changed')
    hist=read('round1079/history.json');ha=read('round1081/history.json')
    if(hist['status']!='history_counter_portfolio_unfinished_NOT_infeasibility'or ha['exact_chart_exclusions']!=len(hist['queries'])
            or ha['duplicate_chart_aliases']!=0):raise ValueError('history portfolio audit incomplete or changed')
    resources=[];failures=[]
    for number in[*range(1069,1080),1081]:
        r=read(f'round{number}/campaign_summary.json');cap=sum(map(int,r['concurrent_owned_memory_caps'].values()))
        if(r['unstarted_jobs']or str(r['limits']['memory.swap.max'])!='0'or cap>134909212672
                or 'oom_kill 0'not in r['final_memory_events']or len(r['affinity'])>64):raise ValueError('unsafe or incomplete campaign')
        bad=[j for j in r['jobs']if j['returncode']]
        if number==1070:
            if r['status']!='complete_with_failed_jobs'or len(bad)!=1:raise ValueError('compatibility failure record changed')
            log=(D/'round1070/profiled_low_rank_radical_continuation.log').read_text()
            if 'bitwise_count'not in log or 'AttributeError'not in log:raise ValueError('unexpected failure')
            failures.append(dict(round=number,reason='NumPy1.26 lacks bitwise_count;job failed before any new query. Portable byte-parity fallback added and tested;1072repaircompleted.',**bad[0]))
        elif r['status']!='complete'or bad:raise ValueError('unexpected campaign failure')
        resources.append(dict(round=number,aggregate_owned_hard_RAM_bytes=cap,sampled_peak_bytes=r['peak_cgroup_bytes'],
            CPU_affinity_count=len(r['affinity']),swap_limit_bytes=0,OOM_kills=0))
    suites=list(ET.parse(D/'round1080/regression.xml').getroot().iter('testsuite'))
    tests={k:sum(int(s.attrib.get(k,0))for s in suites)for k in('tests','failures','errors','skipped')}
    if tests!=dict(tests=123,failures=0,errors=0,skipped=0):raise ValueError('regression incomplete')
    archive=D/'round1080/native_counter_sources.zip'
    if not archive.exists():raise ValueError('reproducible source archive missing')
    result=dict(format='cryptoqubo.native-XOR-coupled-history-progress.v1',date='2026-10-26',goal_status='active',
        previous_goal_turn_classification='progress:independent geometry exclusions and exact differential/radical reduction;no catalog gain',
        this_goal_turn_classification='progress:profiled and removed serialization overhead;portable low-rank separation and isolated native-XOR backend;exact all-phase coupled-count model and two-stage parent-history DAG probe,all constraints audited;still no leaf',
        catalog_improvements=0,new_moduli=0,variable_count_improvements=0,
        main_catalog_sha256=sha(main),authoritative_snapshot=previous['authoritative_snapshot'],companion_catalogs_unchanged=previous['companion_catalogs_unchanged'],
        radical_continuations=radicals,profiling=profiles,
        isolated_solver=dict(version='pycryptosat5.17.0',path='tool_envs/cryptominisat_20261026',
            main_venv_NOT_modified=True,install_log='round1075/isolated_XOR_solver_wheel_install.log',
            official_API='https://github.com/msoos/cryptominisat/blob/master/python/README.md',
            first_native_matrix_limit12000_below_actual_formula22529_NOT_evidence_of_Gauss_activity=True,
            subsequent_matrix_limit60000_single_matrix_auto_disable_OFF=True,
            latest_complete_primary_geometry_still_unresolved=True,latest_checkpoint='round1077/master.json'),
        genuine_coupled_counter=dict(
            family='Any integer-affine countS0..7inoriginalparent+literalretainedstates;both bit1andbit2charged,onlytheirXORmustrecovercarrymodfreeoriginalparentaffinephase.',
            no_individual_output_quadratic_restriction=True,no_QUBO_coefficient_cap_or_guessed_height=True,
            SAT_architecture='Minor counts b0..7;c=M*b;sharedmodularadderDAG;original-parentphaseeliminatedbyexactminor;lazyfullcare0<=C*b<=7andcarryphaseconstraints.',
            modular_SAT_results=counter,
            direct_Gurobi=dict(report='round1074/triangle88.json',status=mip['status'],LP_status=mip['LP_solver_status'],
                solver_status=mip['solver_status'],seconds=mip['seconds'],variables=mip['model_variables'],constraints=mip['model_constraints'],incumbents=0),
            fixed_full_range_controls_both_pass=True,all8countvalues_and_both_outputbits_exercised=True,
            timeout_NOT_infeasibility=True),
        parent_history_retirement=dict(report='round1079/history.json',audit='round1081/history.json',
            structural_evidence='AllsixliteralparentMajgatesreplayed. Ofcurrent8publishedcountforms,onlystate6depends onparentcoordinate31;retainedstatescanremainacyclicwhenitandothercurrentstatesareremoved. Otherlastfiveparentoutputsarenotusedbycurrentcountforms.',
            family='Onecountbit1recoversretiredparentu;bit2recoversremovedcurrentoutputparityH. Input excludesu;retainedcurrentcountformsindependentofu. Testraw/canonicalH,optionalXORu,complement;LPthenintegeronlyifLPfeasible.',
            submitted_chart_cases=len(hist['queries']),exact_Farkas_replays=ha['exact_chart_exclusions'],distinct_targets=ha['distinct_literal_strip_targets'],
            parent_and_removed_output_cases=ha['distinct_parent_and_removed_output_cases'],duplicate_tests=ha['duplicate_chart_aliases'],
            elapsed_seconds=hist['seconds'],portfolio_not_exhausted=True,all_phase_or_arbitrary_QUBO_retirement_infeasibility_NOT_claimed=True,
            future_literal_target_dedup_implemented=True,any_positive_requires_full_native_parent_gate_removal_COPY_decoders_and_unitcoverage=True),
        operational_failure_and_repair=failures,regressions=tests,resources=resources,
        maximum_aggregate_owned_hard_RAM_bytes=max(r['aggregate_owned_hard_RAM_bytes']for r in resources),
        maximum_sampled_cgroup_bytes=max(r['sampled_peak_bytes']for r in resources),
        all_owned_jobs_terminal=True,all_essential_evidence_local=True,server80_not_used=True,
        source_archive='round1080/native_counter_sources.zip',source_archive_sha256=sha(archive),
        uniform_linear_sparse_maxQ2_compiler_proved=False,
        next_priority='The genuine new direction is parent-history retirement,not keepingtheentireoldstatebasisfixed. Expandfixedraw/canonicalhistorycharts toALLphysicalaffinephases withbit1fixedtoretiredparenttruthandbit2flexible,usingnativeXORandLPstripcuts;orallowgeneralgloballynonnegativejointrelationcellsratherthanoneadjacentcounter. Do not repeat977exactlyexcludedfixedcharts or cold starts ontheunresolvedtwo-independent-countmaster;6119exactcutsarecached. Any positive needs native parent-gate removal,COPY,offset,completeunitcoverage proof before catalog promotion. No6r-C,maxQ2,sparseuniformcompiler yet. Never.80;only.78/.111with aggregate hardRAM/CPU<=half,swap0.')
    path=D/'round1069_1081_progress.json';atomic_json(path,result)
    print(dict(report=str(path),catalog_gains=0,tests=123,latest_exact_radical_cuts=6119,history_strip_exclusions=ha['exact_chart_exclusions']),flush=True);return result


if __name__=='__main__':run()
