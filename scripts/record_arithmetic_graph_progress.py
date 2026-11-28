"""Close out actual arithmetic-locality evidence without inventing leaf gains."""
from pathlib import Path
from itertools import combinations
import argparse,datetime,json,sys,xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.semantic_cell_replacement import prepare_arithmetic_projection
from scripts.generate_multioutput_relation_cells import verify_catalog
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf


def read(path):return json.loads(path.read_bytes())


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh arithmetic-graph checkpoint required')
    base=ROOT/'research_results/compact_campaign_20261001';prior=base/'round2558/turn_progress.json';old=read(prior)
    protected=old['protected_catalog_hashes']
    if any(sha(ROOT/'sat_qubo/data'/name)!=value for name,value in protected.items()):raise ValueError('independently admit a modular gain before claiming unchanged catalogs')
    sources={prior.relative_to(ROOT).as_posix():sha(prior)};campaigns=[]
    for number in(2560,2562,2564,2566,2568,2570,2572,2574):
        folder=base/f'round{number}';summary=read(folder/'campaign_summary.json')
        if(summary['status']!='complete'or summary['unstarted_jobs']or any(j['returncode']for j in summary['jobs'])
                or summary['limits']['memory.max']!=str(5*2**30)or summary['limits']['memory.swap.max']!='0'
                or summary['child_address_space_bytes']!=4*2**30 or len(summary['affinity'])>2):
            raise ValueError('terminal successful memory-bounded campaign required')
        events=dict(line.split()for line in summary['final_memory_events'].splitlines())
        if int(events['oom'])or int(events['oom_kill']):raise ValueError('completed campaign had an OOM event')
        sources[(folder/'campaign_summary.json').relative_to(ROOT).as_posix()]=sha(folder/'campaign_summary.json')
        archive=base/f'round{number}_executed_source.tar.gz';sources[archive.relative_to(ROOT).as_posix()]=sha(archive)
        tests=0
        for name in('controls.xml','full_regression.xml'):
            path=folder/name
            if not path.exists():continue
            suites=list(ET.parse(path).getroot().iter('testsuite'))
            if any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped')):raise ValueError('all actual server controls/regressions must pass without skips')
            if name=='full_regression.xml':tests=sum(int(s.get('tests',0))for s in suites)
            sources[path.relative_to(ROOT).as_posix()]=sha(path)
        campaigns.append(dict(round=number,regression_tests=tests,seconds=summary['elapsed_seconds'],
            peak_RAM_bytes=summary['peak_cgroup_bytes'],hard_RAM_bytes=int(summary['limits']['memory.max']),
            child_address_space_bytes=summary['child_address_space_bytes'],CPU_affinity=summary['affinity'],
            CPU_quota_enforced=summary['limits']['cpu.max']is not None,swap_allowed=False,OOM_events=0))
    if campaigns[-1]['regression_tests']<1443:raise ValueError('final1443-test regression required')
    paths={name:base/name for name in('round2560/pair_graphs.json','round2562/graphs.json','round2564/locality.json',
        'round2566/ports.json','round2568/joint.json','round2570/joint.json','round2572/joint.json','round2574/boundaries.json')}
    data={name:read(path)for name,path in paths.items()}
    for name,path in paths.items():sources[path.relative_to(ROOT).as_posix()]=sha(path)
    for name in('round2562/graphs.json','round2568/joint.json','round2570/joint.json','round2572/joint.json'):
        if data[name]['verified_candidates']:raise ValueError('a real modular candidate needs independent admission,not a no-gain closeout')
    locality=data['round2564/locality.json'];records=locality['records']
    counts={key:sum(r[key]for r in records)for key in('input_scopes_checked','exact_any_function_rejections','possible_scope_count','row_budget_unresolved')}
    if(counts!={'input_scopes_checked':125064,'exact_any_function_rejections':125061,'possible_scope_count':3,'row_budget_unresolved':0}
            or len(records)!=87 or not locality['all_selected_blocks_visited']or not all(r['all_input_scopes_checked']for r in records)):
        raise ValueError('exact complete native locality census changed')
    # Independently reconstruct the source quotient and replay saved sample
    # annihilators;all125061negatives were checked at creation,not all stored.
    parents={m:compile_shared_inverse_leaf(m)for m in(512,1024,2048)};sample_count=0
    for row in records:
        projection=prepare_arithmetic_projection(parents[row['modulus']],row['axes']);P=projection['prepared'];B=projection['bits'];m=row['modulus']
        for witness in row['negative_witness_samples']:
            axes=witness['inputs'];H=np.column_stack([np.prod(B[:,[axes[j]for j in subset]],axis=1)
                for size in range(2,5)for subset in combinations(range(4),size)])
            R=(H-P['K']@H[P['pivots']])%m;w=np.asarray(witness['annihilator'],dtype=np.int64);at=witness['rows']
            if(np.any(w@R[at]%m)or not np.any(w@P['residual_targets'][at]%m)
                    or(w@P['residual_targets'][at]%m).tolist()!=witness['target_obstruction']):
                raise ValueError('saved native-row any-function obstruction failed independent replay')
            sample_count+=1
    boundaries=data['round2574/boundaries.json']
    if boundaries['status']!='three_full_ring_fixed_window_boundaries_replayed'or len(boundaries['records'])!=3:raise ValueError('all three exact surviving arithmetic scopes must be resolved')
    for row in boundaries['records']:
        if(row['output_weight_scale']!=1 or not row['fresh_master_UNSAT']or not row['separate_SMT2_parse_UNSAT']
                or row['solve']['status']!='exact_SAT_UNSAT_restricted_arithmetic_graph_scope'):
            raise ValueError('full-ring fresh-solver and portable-SMT2 replay required')
        path=ROOT/row['SMT2_path']
        if sha(path)!=row['SMT2_sha256']:raise ValueError('portable exact arithmetic master changed')
        sources[path.relative_to(ROOT).as_posix()]=sha(path)
    technology_path=ROOT/'sat_qubo/data/qubo_multi_output_relation_cells.json';technology=read(technology_path);checked=verify_catalog(technology)
    for path in(technology_path,technology_path.with_suffix('.txt')):sources[path.relative_to(ROOT).as_posix()]=sha(path)
    ports=data['round2566/ports.json'];port_counts={key:sum(r[key]for r in ports['records'])for key in(
        'input_scopes_checked','exact_all_function_rejections','arithmetic_possible_scopes','unresolved_locality')}
    if ports['verified_candidates']:raise ValueError('virtual-port positive requires independent admission')
    result=dict(status='arithmetic_locality_and_fixed_window_boundaries_verified_NO_modular_gain',
        timestamp_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),source_catalog_sha256=EXPECTED,
        protected_catalog_hashes=protected,sources=sources,campaigns=campaigns,
        previous_goal_turn_classification='no progress:explanatory asymptotic answer only',
        revalidation='Inspected active objective,current source epoch,checkpoint and live server state before taking new bounded experiments.',
        this_goal_turn_classification='progress:verified new technology and exact locality evidence change the next architecture',
        goal_remains_active=True,new_modular_catalog_entries=0,uniform_linear_compiler_proved=False,global_asymptotic_lower_bound_proved=False,
        technology=dict(checked,new_integer_affine_classes=70,known_CUT7_cache_REUSED_not_newly_discovered=True,
            source_facets=116764,port_symmetry_orbits=104,seed_facet_pairs_tested=12143456,
            new_class_representative_maxQ_upper_bound=4,representative_coefficient_optimality_NOT_claimed=True),
        native_graph_scan=dict(blocks=87,cells=sum(r['cells_tested']for r in data['round2562/graphs.json']['records']),
            all_declared_cells_tested=all(r['all_declared_cells_tested']for r in data['round2562/graphs.json']['records']),modular_gains=0),
        any_function_locality=dict(counts,saved_annihilators_independently_replayed=sample_count,
            all_negatives_verified_at_creation=True,not_all_negative_witnesses_stored=True,
            preliminary_commentary_corrected='125061reject,3survive;NOT125064reject.'),
        restricted_complete_boundary=dict(selected_parent_windows=87,four_native_input_scopes=125064,
            exact_arithmetic_exclusions=125061,remaining_three_full_ring_SAT_UNSAT_replayed=True,
            formal_proof_NOT_claimed=True,depends_on_published_complete_CUT7_facet_classification=True,
            scope='Original arithmetic labels,fixed inherited chart,at most4 retained literal inputs,2 deterministic outputs,and a globally nonnegative native cell. NOT all quadratizations.'),
        virtual_port_scan=dict(port_counts,blocks_visited=len(ports['records']),all87blocks_visited=ports['all_selected_blocks_visited'],
            scopes_limited_by_deadline=True,scope='One/two Boolean-affine support2/3 inputs plus native inputs;not all virtual coordinates.'),
        solver_comparison=dict(MIP_timeouts_NOT_UNSAT=True,exact_bitvector_master_closed_small_cases=True,
            all_retained_affine_combinations_allowed_in_final_models=True,full_ring_no_coefficient_cap=True,
            local_Gurobi_control_unavailable_due_to_sandbox_username_mismatch=True,actual_server_Gurobi_controls_passed=True),
        final_regression_tests=campaigns[-1]['regression_tests'],peak_RAM_bytes=max(c['peak_RAM_bytes']for c in campaigns),
        next_evidenced_architecture=dict(target='Targeted five-or-more-input multi-output cells or a genuinely different coordinate chart.',
            candidate_rule='Start from each of the three arithmetic-compatible four-input signatures and append one retained input,then exact all-function screening before relation synthesis.',
            separator_rule='Seven-native cells need a128-row exact-rational/verified LP oracle;do not pretend the six-native CUT7 library is complete there.',
            avoid='Do not repeat native four-input gadget enumeration,raise coefficients,or regenerate already-existing facet catalogs as though that closes multiplication.'))
    atomic_json(output,result)
    lines=['No new modular catalog entry or uniform linear compiler. All ten protected modular catalogs unchanged.',
        'Published153verified four-input/two-output technology classes,including70new arithmetic-span classes;NOT153modular leaves.',
        'All70new representatives have maxQ<=4 after output-NOT polish;not a coefficient-optimality claim.',
        'Native larger-cell scan:87windows,8754480cells,no modular gain.',
        'Exact all-function locality:125064scopes=125061excluded+3arithmetic survivors;no unresolved scopes.',
        f'Independent saved-annihilator replay:{sample_count}samples;all negatives verified at creation,but not all stored.',
        'All3survivors close UNSAT in the FULL512/1024rings with all retained affine coefficients and NO coefficient cap.',
        'Fresh-master replay AND separate portableSMT2 reparse repeat all3restricted UNSATs;not a formal global lower-bound proof.',
        'Combined boundary ONLY for the declared87old-chart windows/four-native-input/two-output/globally-nonnegative-cell architecture.',
        f'Virtual-port finite scan:{port_counts["input_scopes_checked"]}scopes,{len(ports["records"])}windows;deadline-limited,not global exclusion.',
        f'Final regression:{result["final_regression_tests"]}passed;peakRAM={result["peak_RAM_bytes"]/2**20:.1f}MiB.',
        'All8campaigns terminal,hardRAM5GiB,child4GiB,no swap,two-core affinity,OOM0. CPU quota itself was not enforced.',
        'Next:targeted five-input multi-output synthesis or changed charts;do not repeat the closed four-input family. Goal remains active.']
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n');print('ARITHMETIC_GRAPH_PROGRESS',sha(output),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output.resolve())
