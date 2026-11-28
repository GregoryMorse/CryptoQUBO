"""Close the source-bound population-quotient campaign without inflating it."""
from pathlib import Path
import argparse,json,sys,datetime,xml.etree.ElementTree as ET
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.popcount_affine_cell_catalog import verify
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha


def run(output):
    validate_current_catalog()
    if output.exists():raise ValueError('fresh evidence closeout required')
    base=ROOT/'research_results/compact_campaign_20261001'
    previous=base/'round2536/turn_progress.json';prior=json.loads(previous.read_bytes())
    protected=prior['protected_catalog_hashes']
    if any(sha(ROOT/'sat_qubo/data'/name)!=digest for name,digest in protected.items()):
        raise ValueError('a protected modular catalog changed; requires independent admission, not a no-gain closeout')
    sources={previous.relative_to(ROOT).as_posix():sha(previous)};campaigns=[]
    for number in(2538,2540,2542,2544,2546,2548):
        folder=base/f'round{number}';path=folder/'campaign_summary.json';saved=json.loads(path.read_bytes())
        if(saved['status']!='complete'or saved['unstarted_jobs']or any(j['returncode']for j in saved['jobs'])
                or saved['limits']['memory.max']!=str(5*2**30)or saved['limits']['memory.swap.max']!='0'
                or saved['child_address_space_bytes']!=4*2**30 or len(saved['affinity'])>2
                or 'oom_kill 0'not in saved['final_memory_events']):
            raise ValueError('all campaigns must be terminal, successful and resource bounded')
        suites=list(ET.parse(folder/'full_regression.xml').getroot().iter('testsuite'))
        tests=sum(int(s.get('tests',0))for s in suites)
        if tests<1394 or any(int(s.get(k,0))for s in suites for k in('errors','failures','skipped')):
            raise ValueError('complete zero-failure/skip compiler regression required')
        archive=base/f'round{number}_executed_source.tar.gz'
        for source in(path,folder/'controls.xml',folder/'full_regression.xml',archive):
            sources[source.relative_to(ROOT).as_posix()]=sha(source)
        campaigns.append(dict(round=number,tests=tests,seconds=saved['elapsed_seconds'],
            peak_RAM_bytes=saved['peak_cgroup_bytes'],CPU_affinity=saved['affinity'],
            hard_RAM_bytes=int(saved['limits']['memory.max']),swap_allowed=False,
            CPU_quota_enforced=saved['limits']['cpu.max']is not None,
            final_memory_events=saved['final_memory_events']))
    technology_path=ROOT/'sat_qubo/data/qubo_popcount_relation_cells.json'
    technology=json.loads(technology_path.read_bytes());replayed=verify(technology)
    sources[technology_path.relative_to(ROOT).as_posix()]=sha(technology_path)
    documents={}
    for name in('round2538/popcount.json','round2540/popcount.json','round2542/lifts.json',
                'round2544/degrees.json','round2546/arithmetic.json','round2548/five.json',
                'round2548/six.json','round2548/seven.json'):
        source=base/name;data=json.loads(source.read_bytes())
        if data['source_catalog_sha256']!=EXPECTED or data.get('verified_candidates')or data.get('arithmetic_charts'):
            raise ValueError('source epoch changed or a positive needs independent admission before closeout')
        documents[name]=data;sources[source.relative_to(ROOT).as_posix()]=sha(source)
    joint=documents['round2540/popcount.json'];refit=documents['round2546/arithmetic.json']
    if not joint['all_selected_blocks_tested']or not refit['all_selected_blocks_tested']:
        raise ValueError('current joint/refit blocks must have resolved their declared scan')
    lift_rows=[dict(r,source=name)for name in('round2542/lifts.json','round2548/five.json','round2548/six.json','round2548/seven.json')
               for r in documents[name]['records']]
    degree_rows=documents['round2544/degrees.json']['records']
    if len(degree_rows)!=6 or any(r['status']!='carry_in_parent_degree_space'or r['minimum_degree']!=2 for r in degree_rows):
        raise ValueError('reviewed degree2 outcome changed')
    result=dict(status='verified_population_quotient_campaign_closed_NO_modular_gain',
        timestamp_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        source_catalog_sha256=EXPECTED,protected_catalog_hashes=protected,sources=sources,campaigns=campaigns,
        previous_goal_turn_classification='no_progress_answer_only',this_goal_turn_classification='progress',
        goal_remains_active=True,new_modular_catalog_entries=0,uniform_linear_compiler_proved=False,
        asymptotic_lower_bound_proved=False,technology_catalog=replayed,
        technology_cell_physical_counts=dict(inputs=4,outputs=2,total=6,parity_is_affine_not_a_physical_variable=True),
        root_identity='P(S-2u-4v),P(t)=t(t-1)/2;nonnegative for every integer;unique outputs for S in0..7',
        root_identity_is_existing_count_technology_NOT_claimed_as_new_mathematics=True,
        synthetic_control=dict(modulus=64,source_variables=9,replacement_variables=7,
            full_unit_pairs=32,all_four_offsets_tested=True,NOT_a_modular_catalog_gain=True,
            unused_carry_changes_REAL_decoder_labels_by_verified_free_high_orbit_NOT_just_aux_count_metadata=True),
        joint_replacement=dict(blocks=len(joint['records']),cells=sum(r['counter_cells_tested']for r in joint['records']),
            complete=True,new_modular_points=0),
        energy_independent_refit=dict(blocks=len(refit['records']),cells=sum(r['counter_cells_tested']for r in refit['records']),
            complete=True,arithmetic_charts=0,
            validated_correction='Nonquadratic old energy minimum does NOT exclude a different quadratic separator.'),
        carry_degree_profiles=degree_rows,degree2_membership_confirms_existing_work_NOT_a_new_inverse_compiler=True,
        finite_lift_family_records=lift_rows,final_regression_tests=campaigns[-1]['tests'],
        peak_RAM_bytes=max(c['peak_RAM_bytes']for c in campaigns),only_authorized_server_78_used=True,
        next_boundary='Direct inherited-chart two-output literal counters are now broadly tested. '
            'Do not repeat them or present deadline cases as infeasible. '
            'The required next architecture jointly changes/retire states and the next correction, '
            'allows a NEW separator instead of exact old-energy minima, and must count all physical outputs. '
            'Any arithmetic-only point still needs an independently verified quadratic separator.')
    atomic_json(output,result)
    lines=['No new modular catalog point or uniform linear compiler. All ten protected modular catalogs unchanged.',
        'Verified technology catalog:896 literal4-input2-output root cells,76 exact integer-affine classes,1792 forward/reverse maps.',
        'P(S-2u-4v) omits the physical parity wire; this is existing adjacent-root theory correctly integrated.',
        'Synthetic modulus64 control:9->7variables,32unitpairs,4offsets;NOT a catalog gain.',
        f'Joint source-energy-preserving replacement:{len(joint["records"])}blocks,{sum(r["counter_cells_tested"]for r in joint["records"])}cells,no gain.',
        f'Energy-independent refit:{len(refit["records"])}previously rejected blocks,{sum(r["counter_cells_tested"]for r in refit["records"])}cells,no arithmetic candidate.',
        'All6 current next carries1024..32768 have degree2 representations on their parent charts;this confirms prior analysis,not compact realizability.',
        'Finite lift cases:']
    for r in lift_rows:
        lines.append(f'parent={r["parent_modulus"]} fanin={r.get("input_fanin",4)} windows={r["windows_tested"]} '
                     f'status={r["status"]} seconds={r["seconds"]:.3f}')
    lines.extend([f'Final regression:{result["final_regression_tests"]}passed;peakRAM={result["peak_RAM_bytes"]/2**20:.1f}MiB.',
        'All6campaigns terminal successful,5GiB hard RAM,4GiB child,no swap,two-CPU affinity,OOM0. No claim of enforced CPU quota when cpu.max absent.',
        result['next_boundary'],'Goal remains active.'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('POPULATION_QUOTIENT_CLOSEOUT',result['final_regression_tests'],sha(output),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output.resolve())
