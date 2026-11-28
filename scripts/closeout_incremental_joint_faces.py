"""Archive the fast incremental-LP exact family decisions and replay them."""
from pathlib import Path
import argparse,hashlib,json,subprocess,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import verify_signature_certificate,certify_free_orbit_validity
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())


def run(base):
    base=base.resolve();out=base/'round1395';out.mkdir(exist_ok=True)
    if(out/'progress.json').exists():raise ValueError('immutable incremental closeout exists')
    results=[];sources=[];campaigns={};states={}
    for r in(1393,1394):
        c=read(base/f'round{r}/campaign_summary.json')
        if c['status']!='complete'or c['unstarted_jobs']or any(j['returncode']for j in c['jobs']):
            raise ValueError('incremental campaign not complete and green')
        if(int(c['limits']['memory.swap.max'])or sum(map(int,c['concurrent_owned_memory_caps'].values()))>134909212672
           or int(c['limits']['memory.max'])>134909212672 or len(c['affinity'])>64):raise ValueError('resource safety failed')
        events=dict(line.split()for line in c['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('OOM event')
        state=subprocess.run(['systemctl','--user','show',f'cryptoqubo-compact-20261027-r{r}',
            '--property=ActiveState,SubState,Result,ExecMainStatus'],capture_output=True,text=True,check=False)
        parsed=dict(line.split('=',1)for line in state.stdout.splitlines()if'='in line)
        if parsed.get('ActiveState')not in('inactive','failed'):raise ValueError('incremental handle live or unreadable')
        campaigns[r]=c;states[r]=parsed
    for r,axis in((1393,34),(1394,33),(1394,36)):
        p=base/f'round{r}/joint{axis}.json';d=read(p);source=ROOT/d['source']
        if sha(source)!=d['source_sha256']:raise ValueError('source joint signature changed')
        if d['status']!='joint_signature_family_exactly_excluded_on_fixed_chart':
            raise ValueError('joint-family decision requires a fresh scoped audit')
        verdict=verify_signature_certificate(d['exact_certificate'],d['decoder'],d['prefix_bits'],
            d['source_selected_zero_words'],d['maximum_count'],d['finite_signature'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('joint family scalar identity failed')
        results.append(dict(axis=axis,path=p.relative_to(ROOT).as_posix(),sha256=sha(p),
            seconds=d['total_seconds'],iterations=d['iterations'],verdict=verdict,
            zero_rows_in_certificate=len(d['exact_certificate']['zero_word_weights']),
            inequality_rows_in_certificate=len(d['exact_certificate']['inequality_word_weights']),
            free_modes=certify_free_orbit_validity(d['decoder'],37)))
        sources.append(source)
    report=dict(format='cryptoqubo.incremental-joint-face-progress.v1',goal_status='active',
        classification='progress: same three previously timed-out joint-state LPs exactly closed using512initial inequalities;no new coefficient cap or encoder restriction',
        exact_joint_signature_families=results,new_QUBO_entries=0,production_catalog_mutated=False,
        no_general_linear_leaf_impossibility_claimed=True,
        remaining_open='Different required zero charts,decoder changes,prefix-dependent new coordinates,and signatures retaining two or more hard states. No uniform linear compiler established.',
        next_priority='Exploit the small exact supports as local obstructions to the one-context signature. Test a two-hard-state joint signature with incremental LP before any full coefficient model. This is a necessary test only;positives still require an actual compact code,integer QUBO and independent arithmetic audit.',
        resource_unit_states=states,resource_summaries=campaigns,
        peak_sampled_cgroup_bytes=max(c['peak_cgroup_bytes']for c in campaigns.values()),
        all_resource_caps_enforced_below_half=True,no_OOM=True)
    atomic_json(out/'progress.json',report)
    paths=[p for r in(1393,1394)for p in(base/f'round{r}').rglob('*')if p.is_file()]
    paths+=[base/f'round{r}_manifest.json'for r in(1393,1394)]
    paths+=[ROOT/'scripts/probe_joint_faces_incremental.py',ROOT/'scripts/closeout_incremental_joint_faces.py',
        ROOT/'tests/test_incremental_joint_faces.py',ROOT/'compiler/count_face_quotient.py',out/'progress.json',*sources]
    archive=out/'incremental_joint_faces.zip';inventory=[]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in sorted(set(paths)):
            name=p.relative_to(ROOT).as_posix();z.write(p,name)
            inventory.append(dict(path=name,bytes=p.stat().st_size,sha256=sha(p)))
    receipt=dict(archive=archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,files=inventory)
    atomic_json(out/'archive_receipt.json',receipt)
    print(json.dumps(dict(archive=str(archive.relative_to(ROOT)),sha256=sha(archive),bytes=archive.stat().st_size,
        files=len(inventory),results=[{k:r[k]for k in('axis','seconds','zero_rows_in_certificate','inequality_rows_in_certificate')}for r in results],
        peak_sampled_cgroup_bytes=report['peak_sampled_cgroup_bytes'])),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);run(p.parse_args().base)
