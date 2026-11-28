"""Preserve exact decoder-family evidence, unresolved LPs and resource records."""
from pathlib import Path
from datetime import datetime,timezone
from xml.etree import ElementTree
import argparse,hashlib,json,subprocess,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import verify_certificate,certify_free_orbit_validity
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_bytes())


def run(base):
    base=base.resolve();out=base/'round1392';out.mkdir(exist_ok=True)
    progress=base/'round1384_1392_progress.json';archive=out/'evidence1384_1392.zip'
    if progress.exists()or archive.exists():raise ValueError('immutable closeout exists')
    catalog=base/'round1367/catalog_after_metric_prime_gains.json'
    if sha(catalog)!='6ecb6a0ce74205551ca2d0f06c14031e2117710a9a5975c1f31172309c6e3feb':
        raise ValueError('verified catalog binding changed')
    campaigns={};states={}
    for r in range(1384,1392):
        campaign=read(base/f'round{r}/campaign_summary.json')
        if campaign['status']!=('complete_with_failed_jobs'if r==1386 else'complete')or campaign['unstarted_jobs']:
            raise ValueError(f'unexpected campaign status {r}')
        if any(job['returncode']!=(4 if r==1386 and job['name']=='exact_square_decoder_positive_negative_controls'else 0)
               for job in campaign['jobs']):raise ValueError('unexpected worker failure')
        if(int(campaign['limits']['memory.swap.max'])or int(campaign['limits']['memory.max'])>134909212672
           or sum(map(int,campaign['concurrent_owned_memory_caps'].values()))>134909212672
           or len(campaign['affinity'])>64):raise ValueError('unsafe resource record')
        events=dict(line.split()for line in campaign['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('OOM event')
        result=subprocess.run(['systemctl','--user','show',f'cryptoqubo-compact-20261027-r{r}',
            '--property=LoadState,ActiveState,SubState,Result,ExecMainStatus'],capture_output=True,text=True,check=False)
        state=dict(line.split('=',1)for line in result.stdout.splitlines()if'='in line)
        if state.get('ActiveState')not in('inactive','failed'):raise ValueError('research unit live or unreadable')
        campaigns[r]=campaign;states[r]=state
    count=[]
    for axis in(33,34,36):
        p=base/f'round1384/keep{axis}/universal.json';d=read(p);source=ROOT/d['source']
        if sha(source)!=d['source_sha256']:raise ValueError('retained-state source changed')
        verdict=verify_certificate(d['exact_certificate'],d['decoder'],d['prefix_bits'],
            d['source_selected_zero_words'],d['maximum_count'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('count-family scalar replay differs')
        count.append(dict(retained_axis=axis,path=p.relative_to(ROOT).as_posix(),sha256=sha(p),verdict=verdict,
            free_modes=certify_free_orbit_validity(d['decoder'],d['prefix_bits']+d['maximum_count'].bit_length())))
    joint=[]
    for axis in(33,34,36):
        p=base/f'round1385/joint{axis}/universal.json';d=read(p)
        if sha(ROOT/d['source'])!=d['source_sha256']:raise ValueError('joint source changed')
        joint.append(dict(axis=axis,path=p.relative_to(ROOT).as_posix(),sha256=sha(p),
            status=d['status'],solver_status=d['solver_status'],seconds=d['seconds']))
    audit=read(base/'round1390/independent_square_audit.json')
    if audit['catalog_sha256']!=sha(catalog):raise ValueError('independent square audit source differs')
    for row in audit['reports']:
        if sha(base/row['path'])!=row['sha256']:raise ValueError('audited square report changed')
    suites=list(ElementTree.parse(base/'round1390/regression.xml').getroot().iter('testsuite'))
    if not suites or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):
        raise ValueError('licensed final regression not green')
    old_ipm=read(base/'round1390/joint34_ipm.json');ipm=read(base/'round1391/joint34_ipm.json')
    if sha(base/'round1390/source_snapshot/scripts/probe_joint_faces_interior_point.py')!=old_ipm['implementation_sha256']:
        raise ValueError('historical IPM producer snapshot changed')
    if ipm['status'].endswith('in_progress'):raise ValueError('IPM producer incomplete')
    source_files=[Path('compiler')/name for name in('count_face_quotient.py','square_decoder_equations.py','finite_field_sign_rechart.py')]
    source_files+=[Path('scripts')/name for name in('prepare_context_count_source.py','prepare_joint_context_signature.py',
        'probe_universal_count_faces.py','probe_square_decoder_equations.py','probe_square_partition_recharts.py',
        'probe_square_transversal_decoders.py','audit_square_decoder_boundaries.py','probe_joint_faces_interior_point.py',
        'rechart_square_auxiliary_signs.py','run_bounded_research_campaign.py','research_server_preflight.py',
        'closeout_decoder_boundary_progress.py')]
    source_files+=list(Path('tests').glob('test_square_*decoder*.py'))
    source_files+=list(Path('tests').glob('test_square_partition_recharts.py'))
    report=dict(format='cryptoqubo.decoder-boundary-progress.v1',date=datetime.now(timezone.utc).isoformat(),
        goal_status='active',previous_goal_turn_classification='progress: renewed Gurobi licenses verified with unrestricted-size tiny MIQPs locally and on authorized .78',
        classification='progress: exact nonzero-coefficient decoder obstruction tool with real positive control;645 independently source-bound polynomial exclusions;tested optional source witness representatives;all evidence preserved',
        new_modular_QUBO_solutions=0,new_variable_or_coefficient_gains=0,
        main_catalog_sha256=sha(catalog),main_catalog_NOT_mutated=True,
        retained_state_count_family_exact_boundaries=count,joint_signature_dual_simplex_runs=joint,
        independent_square_audit=audit,licensed_regression_tests=sum(int(s.attrib['tests'])for s in suites),
        source_transversal_search=dict(square29=dict(tested=144,total=144,candidates=0),
            square31=dict(tested=262,total=1376,candidates=0,remaining_unsearched=1114)),
        IPM_default=dict(status=old_ipm['status'],solver_status=old_ipm['barrier_status'],
            actual_stop='Gurobi soft memory limit, not mathematical infeasibility'),
        IPM_forced_dual=dict(status=ipm['status'],solver_status=ipm['barrier_status'],seconds=ipm['seconds']),
        engineering=dict(round1386='Missing remote test file caused returncode4 before controls;all source outputs preserved;corrected uploaded controls pass in1387 and1390. Precursor output is not the authoritative accepted proof.',
            old_precursor_compiler_version_NOT_archived=True,
            authoritative_exact_square_proofs_are_round1387_onward=True),
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False,
        resources=dict(server='157.181.172.78',forbidden_server_used=False,all_units_terminal=states,
            all_swap_caps_zero=True,no_OOM=True,
            largest_simultaneous_owned_hard_caps=max(sum(map(int,d['concurrent_owned_memory_caps'].values()))for d in campaigns.values()),
            peak_sampled_cgroup_bytes=max(d['peak_cgroup_bytes']for d in campaigns.values()),
            minimum_system_available_bytes=min(d['minimum_system_available_bytes']for d in campaigns.values()),
            maximum_campaign_CPU_affinity=max(len(d['affinity'])for d in campaigns.values())),
        next_priority='No automatic promotion: no new QUBO exists in these rounds. Fixed complete square zero-chart absorption is now cheaply excluded for the tested ports;do not retry coefficient polishing on those same impossible decoder charts. Prime31 representative/port scan remains partial. The general joint-state question remains open unless an exact, source-bound family certificate says otherwise;numeric statuses/timeouts/memory limits are not lower bounds. Prefer new zero-chart/cell construction or better necessary-LP decomposition over another identical root solve. Keep affine offsets and count zero-decoder states as auxiliaries. Never.80;combined resources below half.')
    atomic_json(progress,report);atomic_json(out/'resource_summaries.json',campaigns)
    paths=[p for r in range(1384,1392)for p in(base/f'round{r}').rglob('*')if p.is_file()]
    paths+=[base/f'round{r}_manifest.json'for r in range(1384,1392)]
    paths+=[base/'round1377/verified_source.json',catalog,progress,out/'resource_summaries.json']
    paths+=[ROOT/p for p in source_files]
    inventory=[]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in sorted(set(paths)):
            relative=p.relative_to(ROOT).as_posix();z.write(p,relative)
            inventory.append(dict(path=relative,bytes=p.stat().st_size,sha256=sha(p)))
    receipt=dict(archive=archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,
        progress_sha256=sha(progress),files=inventory,originals_preserved=True,
        local_every_file_hash_and_exact_scalar_replay_required=True)
    atomic_json(out/'archive_receipt.json',receipt)
    print(json.dumps(dict(archive=str(archive.relative_to(ROOT)),sha256=sha(archive),bytes=archive.stat().st_size,
        files=len(inventory),tests=report['licensed_regression_tests'],exact_polynomial_certificates=sum(r['exact_polynomial_certificates']for r in audit['reports']),
        new_catalog_entries=0,IPM=report['IPM_forced_dual'])),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--base',type=Path,required=True);run(a.parse_args().base)
