"""Archive exact count-family boundaries and the repaired master-tree view."""
from pathlib import Path
from datetime import datetime,timezone
from xml.etree import ElementTree
import argparse,hashlib,json,subprocess,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.native_zero_chart_obstruction import verify as verify_native
from compiler.count_face_quotient import verify_certificate,certify_free_orbit_validity
from scripts.polish_streaming_fixed_leaf import atomic_json


def read(path):return json.loads(path.read_bytes())
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(base):
    base=base.resolve();out=base/'round1383';out.mkdir(exist_ok=True)
    progress=base/'round1369_1383_progress.json';archive=base/'evidence1369_1383.zip'
    if progress.exists()or archive.exists():raise ValueError('immutable closeout already exists')
    publication=read(base/'round1380/publication.json')
    catalog=base/'round1367/catalog_after_metric_prime_gains.json'
    if sha(catalog)!=publication['source_catalog_sha256']or sha(base/'round1379/feasibility_tree.json')!=publication['new_tree_sha256']:
        raise ValueError('published tree/current catalog binding changed')
    tree=read(base/'round1379/feasibility_tree.json')
    if tree['status']!='partial'or tree['scope']['chart_counts_are_population_censuses']:
        raise ValueError('tree completeness was incorrectly upgraded')
    campaigns={};states={}
    rounds=[*range(1369,1380),1381,1382]
    for r in rounds:
        d=read(base/f'round{r}/campaign_summary.json')
        expected='complete_with_failed_jobs'if r==1369 else'stopped_wall_limit'if r==1378 else'complete'
        if d['status']!=expected or d['unstarted_jobs']:raise ValueError(f'unexpected campaign status {r}')
        for job in d['jobs']:
            failure=r==1369 and job['name']=='prime73_full_space_L1_near_feasible_hint_repair'
            if job['returncode']!=int(failure):raise ValueError('unexpected producer failure')
        if(int(d['limits']['memory.swap.max'])or int(d['limits']['memory.max'])>134909212672
           or sum(map(int,d['concurrent_owned_memory_caps'].values()))>134909212672
           or len(d['affinity'])>64):raise ValueError('unsafe resource record')
        events=dict(line.split()for line in d['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('campaign OOM')
        result=subprocess.run(['systemctl','--user','show',f'cryptoqubo-compact-20261027-r{r}',
            '--property=LoadState,ActiveState,SubState,Result,ExecMainStatus'],capture_output=True,text=True,check=False)
        state=dict(line.split('=',1)for line in result.stdout.splitlines()if'='in line)
        if state.get('ActiveState')not in('inactive','failed'):raise ValueError('research handle still live or unreadable')
        states[r]=state;campaigns[r]=d
    exact=[]
    for name in('count7','count43','count43_alt'):
        path=base/'round1372'/f'{name}.proof.json';d=read(path);source=(ROOT/d['source']).resolve();source.relative_to(ROOT)
        if sha(source)!=d['source_sha256']:raise ValueError('fixed native count chart changed')
        verdict=verify_native(d['exact_certificate'],d['decoder'],d['core_bits'],d['source_selected_zero_words'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('exact native moment identity failed')
        exact.append(dict(path=path.relative_to(ROOT).as_posix(),sha256=sha(path),verdict=verdict,
            free_orbit_validity=certify_free_orbit_validity(d['decoder'],d['core_bits'])))
    universal=[]
    for r,kind in((1376,'unverified-rephased40core-candidate'),(1377,'actual-verified57port-production-source')):
        path=base/f'round{r}/universal.json';d=read(path);source=(ROOT/d['source']).resolve();source.relative_to(ROOT)
        if sha(source)!=d['source_sha256']:raise ValueError('universal chart source changed')
        maximum=d.get('maximum_count',7)
        verdict=verify_certificate(d['exact_certificate'],d['decoder'],d['prefix_bits'],d['source_selected_zero_words'],maximum)
        if verdict!=d['independent_scalar_replay']:raise ValueError('universal count moment identity failed')
        orbit=certify_free_orbit_validity(d['decoder'],d['prefix_bits']+maximum.bit_length())
        universal.append(dict(path=path.relative_to(ROOT).as_posix(),sha256=sha(path),source_kind=kind,
            maximum_count=maximum,universal_real_features=d['universal_real_coefficients'],verdict=verdict,
            free_mode_zero_restriction_is_sufficient_by_exact_arithmetic_identity=orbit,
            scope='Only decoder-preserving deterministic functions of this one total count, with this fixed prefix and required zero chart. No bound on number of count-code bits or real coefficients. Other decoders, signed/weighted counts, split counts, prefix-dependent states and other representatives remain open.'))
    verified=read(base/'round1377/verified_source.json')
    if(verified['source_catalog_sha256']!=sha(catalog)or verified['actual_core_variables']!=41
       or not verified['all16384source_zero_energies_and_inverse_pairs_replayed']):
        raise ValueError('actual verified source was not used in the decisive test')
    suites=list(ElementTree.parse(base/'round1382/regression.xml').getroot().iter('testsuite'))
    if not suites or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):
        raise ValueError('final licensed regression is not green')
    tests=sum(int(s.attrib['tests'])for s in suites)
    report=dict(format='cryptoqubo.universal-count-boundary-and-master-tree-progress.v1',
        date=datetime.now(timezone.utc).isoformat(),goal_status='active',
        previous_goal_turn_classification='progress: independently published p79Q626 with exhaustive integer audits and123tests',
        classification='progress: exact whole count-code-family exclusions including the actual verified source; corrected source/phase provenance; LP-first controls and full-lattice repair; updated stale minimum-width master tree',
        new_modular_QUBO_solutions=0,new_variable_or_coefficient_gains=0,
        main_catalog_sha256=sha(catalog),main_catalog_NOT_mutated=True,
        master_tree_publication=publication,master_tree_nodes=tree['node_count'],tree_status='partial',
        exact_binary_count_chart_obstructions=exact,exact_universal_count_family_boundaries=universal,
        verified_source_binding=dict(artifact='round1377/verified_source.json',sha256=sha(base/'round1377/verified_source.json'),
            source_disjoint_variables=57,actual_native_variables=44,actual_nonfree_core=41,free_bits=3,
            old_rephased40core_candidate_was_NOT_a_verified_energy=True,
            independent_scalar_quadratic_identity_points=verified['scalar_identity_points'],
            selected_unit_pairs_replayed=16384,all_affine_offsets_preserved=True),
        prime73_attempts=dict(full_coefficient_L1_hint=read(base/'round1371/prime73.json')['status'],
            full_saturated_lattice_no_radius=[read(base/f'round1374/{name}.json')['status']for name in('prime73_feasible','prime73_L1')],
            no_timeout_is_an_infeasibility_or_minimum_proof=True),
        engineering=dict(round1369='NumPy int64 metric serialization failed before solving;fixed with a native JSON regression test.',
            round1373='Exact full kernel extraction exhausted the parent-control budget before its first LP.',
            round1375='Deferred exact kernel construction;the same budget now executed10actual LP iterations,still no R1 closure.',
            round1378='Enforced wall stop after11completed full-cube audits;1379resumed exact source-bound checkpoints and completed remaining3.'),
        final_native_regression_tests=tests,regression='round1382/regression.xml',
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all_research_units_terminal=states,
            all_swap_caps_zero=True,no_OOM=True,
            peak_sampled_cgroup_bytes=max(d['peak_cgroup_bytes']for d in campaigns.values()),
            largest_recorded_aggregate_RAM_cap_bytes=max(sum(map(int,d['concurrent_owned_memory_caps'].values()))for d in campaigns.values()),
            minimum_system_available_bytes=min(d['minimum_system_available_bytes']for d in campaigns.values()),
            maximum_single_campaign_CPU_affinity=max(len(d['affinity'])for d in campaigns.values())),
        next_priority='Use the actual verified41core teacher and preserve its exact selected zero chart unless intentionally changing representatives. Total-count-only recoding is now exactly excluded on that chart, even with arbitrary count code size/real coefficients;do not enumerate more Gray codes for that same count. Try context-sensitive/signed/split-state signatures,especially retaining information from terminal axes33/34/36 while retiring others collectively. Decoder redesign and different semantic representatives remain open. Do not cold-repeat the same p73cap477 integer root solves;all remain unresolved. The refreshed tree is a partial observed database,not a full global feasibility census. Never.80;only.78/.111 with combined hard RAM caps and CPU affinity below half.')
    atomic_json(progress,report);atomic_json(out/'resource_summaries.json',campaigns)
    sources=out/'research_sources.zip'
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in('compiler','scripts','sat_qubo','tests'):
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,p.relative_to(ROOT).as_posix())
    paths=[p for r in range(1369,1383)for p in(base/f'round{r}').rglob('*')if p.is_file()]
    paths+=[p for p in(base/'round1378_inputs').rglob('*')if p.is_file()]
    paths+=[base/f'round{r}_manifest.json'for r in rounds]
    paths+=[progress,sources,out/'resource_summaries.json']
    paths+=[base/name for name in('round1147/kernel.json','round1287/decoder.json','round1351/prime73.json',
        'round1351/p73.relaxation.json','round1347/catalog_after_metric_prime_gains.json',
        'round1367/catalog_after_metric_prime_gains.json')]
    inventory=[]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in sorted(set(paths)):
            relative=p.relative_to(ROOT).as_posix();z.write(p,relative)
            inventory.append(dict(path=relative,bytes=p.stat().st_size,sha256=sha(p)))
    receipt=dict(archive=archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,
        progress_sha256=sha(progress),files=inventory,originals_preserved=True,
        local_every_file_SHA256_and_exact_proof_replay_required=True)
    atomic_json(out/'archive_receipt.json',receipt)
    print(json.dumps(dict(archive=archive.name,sha256=receipt['archive_sha256'],bytes=receipt['archive_bytes'],
        files=len(inventory),exact_universal_boundaries=2,tests=tests,main_new_solutions=0)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);run(p.parse_args().base)
