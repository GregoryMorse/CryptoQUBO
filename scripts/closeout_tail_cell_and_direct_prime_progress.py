"""Hash-bind retained tail-cell experiments, exact proofs and publications."""
from pathlib import Path
from datetime import datetime,timezone
from xml.etree import ElementTree
import argparse,hashlib,json,subprocess,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.native_zero_chart_obstruction import verify
from sat_qubo.modular_cache import load_modular_cache
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json,physical_score


def read(path):return json.loads(path.read_bytes())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(base):
    base=base.resolve();out=base/'round1368';out.mkdir(exist_ok=True)
    progress=base/'round1349_1368_progress.json';archive=base/'evidence1349_1368.zip'
    if progress.exists()or archive.exists():raise ValueError('immutable closeout already exists')
    publications=[read(base/f'round{r}/publication.json')for r in(1360,1367)]
    if publications[0]['new_main_sha256']!=publications[1]['old_main_sha256']:
        raise ValueError('publication chain gap')
    before_path=base/'round1360/catalog_before_metric_prime_gains/qubo_mod_n_eq_k.json'
    after_path=base/'round1367/catalog_after_metric_prime_gains.json'
    if sha(before_path)!=publications[0]['old_main_sha256']or sha(after_path)!=publications[1]['new_main_sha256']:
        raise ValueError('immutable production snapshot changed')
    before=load_modular_cache(before_path);after=load_modular_cache(after_path)
    changed={k for k in before if canonical_entry(before[k])!=canonical_entry(after[k])}
    if set(before)!=set(after)or changed!={(79,1,False)}:
        raise ValueError('unrelated catalog change')
    proof=read(base/'round1367/prime79.audit.json')
    if proof['legacy_entry']!=canonical_entry(after[79,1,False]):
        raise ValueError('independent prime proof differs from publication')
    rounds=list(range(1349,1360))+list(range(1361,1367))
    failures={1350:{'dyadic32768_order_two_parity_quotient_34core_feasibility'},
              1361:{'prime79_627_incumbent_next_finite_neighborhood'}}
    campaigns={};terminal={}
    for r in rounds:
        d=read(base/f'round{r}/campaign_summary.json');expected=failures.get(r,set())
        if d['status']!=('complete_with_failed_jobs'if expected else'complete')or d['unstarted_jobs']:
            raise ValueError(f'nonterminal campaign {r}')
        for j in d['jobs']:
            if j['returncode']!=(1 if j['name']in expected else 0):raise ValueError('unexpected failed job')
            if not(base/f'round{r}'/(j['name']+'.log')).exists():raise ValueError('missing producer log')
        if(int(d['limits']['memory.swap.max'])or int(d['limits']['memory.max'])>134909212672
           or sum(map(int,d['concurrent_owned_memory_caps'].values()))>134909212672
           or len(d['affinity'])>64):raise ValueError('resource safeguard failed')
        events=dict(line.split()for line in d['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('campaign OOM')
        unit=f'cryptoqubo-compact-20261027-r{r}'
        state=subprocess.run(['systemctl','--user','show',unit,
            '--property=LoadState,ActiveState,SubState,Result,ExecMainStatus'],
            capture_output=True,text=True,check=False)
        values=dict(line.split('=',1)for line in state.stdout.splitlines()if'='in line)
        if not values or values.get('ActiveState')not in('inactive','failed'):
            raise ValueError('authoritative research handle is still live or unreadable')
        terminal[r]=values;campaigns[r]=d
    native_proofs=[]
    for r,name in((1354,'parity34'),(1354,'parity39'),(1358,'mixed15'),(1358,'mixed85')):
        p=base/f'round{r}'/f'{name}.proof.json';d=read(p)
        source=(ROOT/d['source']).resolve();source.relative_to(ROOT)
        if sha(source)!=d['source_sha256']:raise ValueError('native chart source changed')
        verdict=verify(d['exact_certificate'],d['decoder'],d['core_bits'],d['source_selected_zero_words'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('literal moment replay mismatch')
        native_proofs.append(dict(proof=p.relative_to(ROOT).as_posix(),sha256=sha(p),verdict=verdict))
    suites=list(ElementTree.parse(base/'round1366/regression.xml').getroot().iter('testsuite'))
    if not suites or any(int(s.attrib.get(k,0))for s in suites for k in('failures','errors','skipped')):
        raise ValueError('licensed final regression is not green')
    tests=sum(int(s.attrib['tests'])for s in suites)
    four=read(base/'round1361/four_cells.json');cascade=read(base/'round1363/cascade.json')
    if not four['search']['exhausted']or not cascade['search']['exhausted']:
        raise ValueError('the finite cell dictionary scans did not finish')
    old=before[79,1,False];new=after[79,1,False]
    report=dict(format='cryptoqubo.tail-cell-and-direct-prime-progress.v1',
        date=datetime.now(timezone.utc).isoformat(),goal_status='active',
        previous_goal_turn_classification='progress: local and server LP/MIP controls confirmed accepted Gurobi licenses',
        classification='progress: independently published prime coefficient gain; exact fixed-chart exclusions; finite cell dictionary boundaries; full-coefficient-space LP/ILP recovery',
        catalog_entries=len(after),new_moduli=0,production_catalog_entries_improved=1,
        first_main_sha256=publications[0]['old_main_sha256'],final_main_sha256=publications[1]['new_main_sha256'],
        publication_reports=['round1360/publication.json','round1367/publication.json'],
        companion_JSON_sha256_unchanged=publications[1]['companion_JSON_hashes'],
        all_unrelated_entries_preserved=True,
        prime79=dict(variables=20,auxiliaries=0,left_basis=new[2],right_basis=new[3],
            initial_score=cache_entry_score(old),final_score=cache_entry_score(new),
            initial_physical_score=physical_score(old[6]),final_physical_score=physical_score(new[6]),
            coefficients=new[6],radices_unchanged=True,
            independent_gray_assignments=proof['candidate_Gray_integer_audit']['assignments'],
            independent_inverse_pairs=proof['candidate_Gray_integer_audit']['covered_semantics'],
            raw_zeros_independently_compared_in_reversed_order=True),
        exact_native_fixed_chart_obstructions=native_proofs,
        cell_searches=dict(parallel_four_cells=four,cascaded_two_states=cascade,
            interpretation='Only the stated exact dictionaries on the complete required table are excluded. Not all cells, other charts, general circuits or a linear family.'),
        full_box_recovery=dict(direct_feasibility=read(base/'round1364/prime79.json'),
            direct_optimization=read(base/'round1365/prime79_opt.json'),
            direct_512=read(base/'round1365/prime79_512.json'),
            prime73=read(base/'round1364/prime73.json'),
            restricted_lattice_move_failure_is_NOT_general_infeasibility=True),
        retained_engineering_failures=dict(
            round1350='Old exact kernel helper had a 512-row guard; the corrected native helper used full 2048-row rational kernels in1352.',
            round1361='Restart producer omitted LP/native-basis provenance; source-bound incumbent bridge and self-contained outputs fixed and tested in1362.'),
        final_native_regression_tests=tests,regression='round1366/regression.xml',
        resources=dict(server='157.181.172.78',forbidden_server_used=False,
            all_research_units_terminal=terminal,all_swap_caps_zero=True,no_OOM=True,
            peak_sampled_cgroup_bytes=max(d['peak_cgroup_bytes']for d in campaigns.values()),
            largest_recorded_aggregate_RAM_cap_bytes=max(sum(map(int,d['concurrent_owned_memory_caps'].values()))for d in campaigns.values()),
            minimum_system_available_bytes=min(d['minimum_system_available_bytes']for d in campaigns.values()),
            maximum_CPU_affinity=max(len(d['affinity'])for d in campaigns.values())),
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
        next_priority='Keep the new valid full-space integer incumbent and LP constraints. Do not repeat the four exactly excluded parity-projected charts or the exhausted parallel<=4/two-state cascade dictionaries. The uniform compiler needs a repeatable multioutput state-retirement invariant or a richer relation cell, with original affine offsets, all free modes and full positivity proof. Prime73 still lacks a valid integer point on the numerically better chart; a source-bound near-feasible lattice repair hint is preferable to another cold root solve.')
    atomic_json(progress,report);atomic_json(out/'resource_summaries.json',campaigns)
    sources=out/'research_sources.zip'
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in('compiler','scripts','sat_qubo','tests'):
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,p.relative_to(ROOT).as_posix())
    paths=[p for r in range(1349,1368)for p in(base/f'round{r}').rglob('*')if p.is_file()]
    paths +=[base/f'round{r}_manifest.json'for r in rounds]
    paths +=[progress,sources,out/'resource_summaries.json']
    for relative in('round1287/decoder.json','round1147/kernel.json','round1319/prime73.json',
                     'round1347/catalog_after_metric_prime_gains.json'):
        p=base/relative
        if p.exists():paths.append(p)
    paths=sorted(set(paths));inventory=[]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in paths:
            relative=p.relative_to(ROOT).as_posix();z.write(p,relative)
            inventory.append(dict(path=relative,bytes=p.stat().st_size,sha256=sha(p)))
    receipt=dict(archive=archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,
        progress_sha256=sha(progress),files=inventory,originals_preserved=True,
        local_extract_and_every_file_SHA256_verification_required=True)
    atomic_json(out/'archive_receipt.json',receipt)
    print(json.dumps(dict(archive=archive.name,sha256=receipt['archive_sha256'],
        bytes=receipt['archive_bytes'],files=len(inventory),catalog_maxQ=cache_entry_score(new)[2],
        regression_tests=tests)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True)
    run(p.parse_args().base)
