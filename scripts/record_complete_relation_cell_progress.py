"""Source-bound complete small-cell census and honest modular search closeout."""
from pathlib import Path
from itertools import combinations
import argparse,datetime,json,sys,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.zero_field_relation_cells import verify,graph_truths
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh complete-cell research checkpoint required')
    base=ROOT/'research_results/compact_campaign_20261001';prior=base/'round2550/turn_progress.json'
    previous=json.loads(prior.read_bytes());protected=previous['protected_catalog_hashes']
    if any(sha(ROOT/'sat_qubo/data'/name)!=value for name,value in protected.items()):
        raise ValueError('a protected modular catalog changed; independently admit any gain first')
    sources={prior.relative_to(ROOT).as_posix():sha(prior)};campaigns=[]
    for number,minimum in((2552,1422),(2555,1426),(2556,1429)):
        folder=base/f'round{number}';path=folder/'campaign_summary.json';summary=json.loads(path.read_bytes())
        if(summary['status']!='complete'or summary['unstarted_jobs']or any(j['returncode']for j in summary['jobs'])
                or summary['limits']['memory.max']!=str(5*2**30)or summary['limits']['memory.swap.max']!='0'
                or summary['child_address_space_bytes']!=4*2**30 or len(summary['affinity'])>2):
            raise ValueError('all final campaigns must be terminal, successful and safely bounded')
        suites=list(ET.parse(folder/'full_regression.xml').getroot().iter('testsuite'))
        total=sum(int(s.get('tests',0))for s in suites)
        if total<minimum or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped')):
            raise ValueError('full zero-failure regression required')
        events=dict(line.split()for line in summary['final_memory_events'].splitlines())
        if int(events['oom'])or int(events['oom_kill']):raise ValueError('unexpected OOM in completed campaign')
        for source in(path,folder/'controls.xml',folder/'full_regression.xml',base/f'round{number}_executed_source.tar.gz'):
            sources[source.relative_to(ROOT).as_posix()]=sha(source)
        campaigns.append(dict(round=number,tests=total,seconds=summary['elapsed_seconds'],peak_RAM_bytes=summary['peak_cgroup_bytes'],
            hard_RAM_bytes=int(summary['limits']['memory.max']),child_address_space_bytes=summary['child_address_space_bytes'],
            CPU_affinity=summary['affinity'],CPU_quota_enforced=summary['limits']['cpu.max']is not None,swap_allowed=False,OOM_events=0))
    failed=base/'round2554/campaign_summary.json';broken=json.loads(failed.read_bytes())
    if broken['status']!='complete_with_failed_jobs'or not any(j['returncode']for j in broken['jobs']):
        raise ValueError('retain the actual initial dependency failure,not an all-green rewrite')
    repair=base/'round2555/restore_shared_environment.log'
    if 'Successfully uninstalled pplpy-0.9.0'not in repair.read_text()or 'Successfully uninstalled gmpy2-2.3.2'not in repair.read_text():
        raise ValueError('shared environment rollback was not verified')
    for source in(failed,repair,base/'round2554/graph_catalog.log',base/'round2554_executed_source.tar.gz',base/'round2555/hull.json'):
        sources[source.relative_to(ROOT).as_posix()]=sha(source)
    path=ROOT/'sat_qubo/data/qubo_zero_field_relation_cells.json';library=json.loads(path.read_bytes());checked=verify(library)
    if(checked['raw_graphs_covered']!=12480 or checked['verified_classes']!=27
            or not library['cut_hull_verification']['all_facets_matched']or any(e['maxQ']>2 for e in library['entries'])):
        raise ValueError('reviewed complete small-cell classification changed')
    source_pop=ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json';old=json.loads(source_pop.read_bytes())
    new=[e['id']for e in library['entries']if e['id']not in{r['id']for r in old['entries']}]
    # Independent ground-first-port replay gives unrestricted5-native
    # three-input/two-output graphs,including nonzero Ising fields.
    grounded=0
    for e in library['entries']:
        q=restrict_coefficients(e['coefficients'],[(None,0,0),*((i,0,1)for i in range(5))],5)
        c,L,P=_zero_auxiliary_terms(q,5);truth=graph_truths(e['graph_code'])
        for word in range(32):
            value=c+sum(v*(word>>i&1)for i,v in enumerate(L))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in P.items())
            inputs=(word&7)<<1;expected=int(truth[inputs,0])+2*int(truth[inputs,1])
            if value<0 or(value==0)!=(word>>3==expected):raise ValueError('grounded graph identity failed')
            grounded+=1
    searches={}
    for name in('round2552/translated.json','round2556/relations.json'):
        source=base/name;data=json.loads(source.read_bytes())
        if data['source_catalog_sha256']!=EXPECTED or data['verified_candidates']:
            raise ValueError('a discovered modular candidate requires separate admission before this closeout')
        searches[name]=dict(blocks=len(data['records']),cells=sum(r.get('counter_cells_tested',r.get('cells_tested',0))for r in data['records']),
            all_declared_cells_tested=all(r.get('all_selected_class_cells_tested',r.get('all_declared_cells_tested',False))for r in data['records']),
            scope='Only the declared current-parent windows and finite cell/translation portfolio.',seconds=data['seconds'])
        sources[source.relative_to(ROOT).as_posix()]=sha(source)
    for source in(path,path.with_suffix('.txt'),source_pop):sources[source.relative_to(ROOT).as_posix()]=sha(source)
    result=dict(status='complete_small_relation_cell_catalog_verified_NO_modular_gain',
        timestamp_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),source_catalog_sha256=EXPECTED,
        protected_catalog_hashes=protected,sources=sources,campaigns=campaigns,
        previous_goal_turn_classification='progress',this_goal_turn_classification='progress',goal_remains_active=True,
        new_modular_catalog_entries=0,uniform_linear_compiler_proved=False,asymptotic_lower_bound_proved=False,
        technology=dict(known_CUT6_primitive_facets=368,exact_rational_V_to_H_replay=True,
            candidate_graphs=65536,feasible_graphs=12480,integer_affine_output_span_classes=27,
            exact_integer_forward_reverse_maps=checked['exact_integer_forward_reverse_maps'],
            representative_maxQ_upper_bound=2,representative_coefficient_optimality_NOT_proved=True,
            new_four_input_modules_relative_to_popcount=len(new),new_class_ids=new,
            zero_field_interface=dict(inputs=4,outputs=2,physical_variables=6),
            grounded_unrestricted_field_interface=dict(inputs=3,outputs=2,physical_variables=5,
                independently_replayed_representative_assignments=grounded),
            NOT_all_arbitrary_field_six_native_functions=True,NOT_all_nondeterministic_relations=True,
            maxQ2_claim_is_for_representatives_NOT_every_named_raw_graph=True),
        verified_controls=dict(translated_labels_can_remove_a_state_that_original_labels_cannot=True,
            nested_multi_output_replacement_and_grounded_AND_graph=True,controls_are_NOT_catalog_gains=True),
        finite_searches=searches,
        dependency_failure=dict(round=2554,status='terminal_failed_initial_binary_dependency',
            error='PPL0.9.0 expects a C API absent in shared cysignals1.12.5',
            repaired_in_round2555=True,shared_cysignals_NOT_modified=True,
            only_new_pplpy_and_gmpy2_removed_from_shared_venv=True,
            exact_hull_dependencies='Task-local pinned pplpy0.9.0,gmpy2.3.2,cysignals1.12.6,python-S isolation'),
        final_regression_tests=campaigns[-1]['tests'],peak_RAM_bytes=max(c['peak_RAM_bytes']for c in campaigns),
        next_evidenced_architecture=dict(
            target='Known completeCUT7 facet oracle for arbitrary six-native relation cells,including NON-hypermetric classes.',
            why='The complete five-native/zero-field-six alphabet has now been tested on these windows. '
                'CUT7 has116764facets in11orbits,including five non-hypermetric orbits;weighted-count roots alone are not the complete next-size cone.',
            literature=['https://optimization-online.org/wp-content/uploads/2001/10/384.pdf',
                'https://comopt.ifi.uni-heidelberg.de/software/SMAPO/cut/cut.html'],
            scheduling='Use arithmetic-compatible candidate tables or selected actual windows,not blind enumeration of2^32four-inputtwo-output tables.',
            safety='Non-hypermetric cells must use physical Boolean ports or a separately proved composition; '
                'doNOTassume their energy stays nonnegative on arbitrary off-domain integer-affine virtual ports.'))
    atomic_json(output,result)
    lines=['No new modular leaf or uniform linear compiler. All ten protected modular catalogs unchanged.',
        'New COMPLETE finite technology census:65536graphs,12480feasible,27integer-affine output-span classes.',
        'All27chosen representatives have maxQ<=2;this is NOT a maxQ2 statement for every specifically named raw graph.',
        'Complete interfaces:4inputs/2outputs with zero Ising fields(6physical),or3inputs/2outputs with arbitrary fields(5physical) by grounding one port.',
        'Independent rational CUT6 hull:32vertices,15dimensions,368facets;all primitive facets and all native cell assignments checked.',
        'Seven4input output-span classes are new relative to the earlier population catalog.',
        'Positive translated-label,nested-output,and grounded-AND controls pass;none is a modular catalog gain.']
    lines.extend(f'{name}:blocks={r["blocks"]},cells={r["cells"]},seconds={r["seconds"]:.2f},complete={r["all_declared_cells_tested"]},no modular gain.'for name,r in searches.items())
    lines.extend(['Initial2554dependency run failed.2555restored shared packages and isolated exact hull dependencies;failure retained in the record.',
        f'Final regression:{result["final_regression_tests"]}passed;successful campaign peakRAM={result["peak_RAM_bytes"]/2**20:.1f}MiB.',
        'Successful final campaigns:5GiB hard RAM,4GiB child,no swap,two-CPU affinity,OOM0. No unenforced CPU quota claim.',
        'Next:the known CUT7 non-hypermetric facet families for arbitrary6-native cells,using arithmetic-compatible candidate tables.',
        'Do not repeat the closed smaller alphabet or treat finite failures as a global lower bound. Goal remains active.'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('COMPLETE_RELATION_CELL_PROGRESS',result['final_regression_tests'],sha(output),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output.resolve())
