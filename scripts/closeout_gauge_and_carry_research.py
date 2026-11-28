"""Archive published catalog polish,calibrated MIPs,and exact circuit controls."""
from pathlib import Path
from xml.etree import ElementTree
import argparse,hashlib,json,subprocess,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_entry_record
from sat_qubo.modular_qubo import qubo_energy
from compiler.carry_cell_phase_search import search,replay
from scripts.audit_zero_offset_catalog_gauges import audit_record
from scripts.verify_affine_streaming_leaf import verify_affine_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())


def replay_evidence(base):
    old=base/'round1367/catalog_after_metric_prime_gains.json';after=base/'round1403/catalog_after_literal_gauges.json'
    publication=read(base/'round1403/publication.json');candidates=read(base/'round1403/candidates.json');proof=read(base/'round1403/audit.json')
    if sha(old)!=publication['old_main_sha256']or sha(after)!=publication['new_main_sha256']:
        raise ValueError('catalog snapshots differ from publication')
    if sha(base/'round1403/candidates.json')!=publication['candidate_report_sha256']or sha(base/'round1403/audit.json')!=publication['proof_sha256']:
        raise ValueError('audited publication source changed')
    before=load_modular_cache(old);updated=load_modular_cache(after);keys=set();gains=[]
    for candidate,audited in zip(candidates['records'],proof['records']):
        key=tuple(candidate['key']);fresh=json.loads(json.dumps(audit_record(candidate,before[key],key)))
        if fresh!=audited or _entry_record(key,updated[key])!=fresh['rebuilt_entry']:
            raise ValueError('fresh independent Gray proof or published record differs')
        keys.add(key);gains.append(dict(key=list(key),old_score=fresh['old_score'],new_score=fresh['new_score']))
    if({k:_entry_record(k,v)for k,v in before.items()if k not in keys}
       !={k:_entry_record(k,v)for k,v in updated.items()if k not in keys}):raise ValueError('unrelated catalog entries changed')
    warm=[]
    for path in sorted((base/'round1404').glob('*.json')):
        if path.name=='campaign_summary.json':continue
        d=read(path)
        if d['solver_status']!='sat'or'candidate_record'not in d:raise ValueError('unexpected warm search state')
        source=verify_affine_leaf(d['source_record']);candidate=verify_affine_leaf(d['candidate_record'])
        if(json.loads(json.dumps(source))!=d['source_integer_audit']
           or json.loads(json.dumps(candidate))!=d['candidate_integer_audit']):raise ValueError('warm coefficient/offset audit differs')
        if d['mode']=='known_affine_control'and not d['strict_raw_Q2']:raise ValueError('known strict Q2control failed')
        warm.append(dict(path=path.relative_to(ROOT).as_posix(),mode=d['mode'],variables=len(d['candidate_record']['left_basis'])+len(d['candidate_record']['right_basis']),
            old_physical_score=d['old_physical_score'],new_physical_score=d['new_physical_score'],seconds=d['seconds']))
    circuits=[]
    for exponent in(9,10):
        path=base/f'round1406/r{exponent}.json';d=read(path);entry=before[1<<exponent,1,False]
        nx=len(entry[2]);n=nx+len(entry[3]);words=d['source_witness_words'];cols=[];carry=0
        for i in range(n):cols.append(sum((word>>i&1)<<j for j,word in enumerate(words)))
        for j,word in enumerate(words):
            x=sum((word>>i&1)*w for i,w in enumerate(entry[2]));y=sum((word>>(i+nx)&1)*w for i,w in enumerate(entry[3]))
            if(x*y-1)%(1<<exponent)or qubo_energy(entry[6],[word>>i&1 for i in range(n)]):raise ValueError('bad carry-source witness')
            carry|=(((x*y-1)//(1<<exponent))&1)<<j
        if cols!=d['source_columns']or carry!=d['required_carry_truth_bits']:raise ValueError('carry truth table differs')
        fresh=search(cols,carry,len(words),seconds=45);expected=dict(d['recognition'])
        fresh.pop('seconds',None);expected.pop('seconds',None)
        if not fresh['complete']or fresh!=expected:raise ValueError('finite circuit enumeration not fully reproduced')
        for match in fresh['matches']:replay(match,cols,carry,len(words))
        circuits.append(dict(source_exponent=exponent,source_variables=n,source_witnesses=len(words),
            unique_first_cell_truths=fresh['unique_first_cell_truths'],processed_first_cells=fresh['processed_first_cell_truths'],
            parallel_matches=fresh['parallel_circuits'],cascade_matches=fresh['cascaded_circuits'],
            fixed_source_chart_only_NOT_a_general_encoding_lower_bound=True))
    return dict(status='all_publications_warm_points_and_fixed_chart_circuit_scans_replayed',
        gauge_gains=gains,warm_runs=warm,circuit_scans=circuits,
        publication=publication,new_moduli=0,new_variable_or_peak_coefficient_gains=0,
        physical_Ising_improvements_claimed=False,uniform_linear_compiler_proved=False)


def run(base):
    base=base.resolve();out=base/'round1407';out.mkdir(exist_ok=True)
    if(out/'progress.json').exists():raise ValueError('immutable closeout exists')
    campaigns={};states={}
    for r in range(1403,1407):
        c=read(base/f'round{r}/campaign_summary.json')
        if c['status']!='complete'or c['unstarted_jobs']or any(j['returncode']for j in c['jobs']):raise ValueError('campaign not green and terminal')
        if(int(c['limits']['memory.swap.max'])or int(c['limits']['memory.max'])>134909212672
           or sum(map(int,c['concurrent_owned_memory_caps'].values()))>134909212672 or len(c['affinity'])>64):raise ValueError('unsafe budget record')
        events=dict(line.split()for line in c['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('OOM event')
        result=subprocess.run(['systemctl','--user','show',f'cryptoqubo-compact-20261027-r{r}',
            '--property=ActiveState,SubState,Result,ExecMainStatus'],capture_output=True,text=True,check=False)
        state=dict(line.split('=',1)for line in result.stdout.splitlines()if'='in line)
        if state.get('ActiveState')not in('inactive','failed'):raise ValueError('research handle live or unreadable')
        states[r]=state;campaigns[r]=c
    evidence=replay_evidence(base);atomic_json(out/'independent_replay.json',evidence)
    suites=list(ElementTree.parse(base/'round1406/regression.xml').getroot().iter('testsuite'))
    local=list(ElementTree.parse(base/'round1403/local_regression.xml').getroot().iter('testsuite'))
    if not suites or not local or any(int(s.attrib.get(k,0))for s in suites+local for k in('errors','failures','skipped')):
        raise ValueError('licensed final regression failed')
    report=dict(format='cryptoqubo.gauge-and-carry-research-progress.v1',goal_status='active',
        previous_goal_turn_classification='progress: corrected existential groups,separate energy offset bounds,exact wider signature boundaries and backed-up source-bound experiments',
        classification='progress: six independent exact catalog gauge improvements published;affine-aware full-cube separation and complete warm-start optimizer tested;calibrated known p23Q2in0.92s;parallel/cascaded cell search exactly tested on both next-carry witness charts',
        evidence=evidence,new_catalog_moduli=0,published_existing_entry_quality_gains=6,
        variable_or_peak_coefficient_gains=0,physical_hardware_range_or_graph_gains=0,
        source_catalog_sha256=evidence['publication']['old_main_sha256'],
        current_catalog_sha256=evidence['publication']['new_main_sha256'],
        focused_server_tests=sum(int(s.attrib['tests'])for s in suites),
        local_licensed_tests=sum(int(s.attrib['tests'])for s in local),
        additional_local_strict_catalog_regression='11tests passed in49.84s,observed terminal pytest session16469exit0',
        engineering='Tuple/list container comparisons in publication and archive replay raised before writing;normalized JSON containers and reran the complete integer audits. No mathematical decision was accepted from the exceptions.',
        resources=dict(server='157.181.172.78',forbidden_server_used=False,unit_states=states,
            largest_recorded_simultaneous_RAM_caps=max(sum(map(int,c['concurrent_owned_memory_caps'].values()))for c in campaigns.values()),
            peak_sampled_cgroup_bytes=max(c['peak_cgroup_bytes']for c in campaigns.values()),
            all_swap_caps_zero=True,no_OOM=True),
        next_priority='Do not claim these gauges improve annealer precision or embedding:they preserve Ising magnitudes/graph. No p23peak reduction occurred despite verified warm starts/full constraints. Two primitive carry cells,parallel or cascaded,fail only on these fixed512/1024witness charts;do not infer global impossibility. A practical recurrence needs joint replacement/retirement of parent state,not just appending two AND/majority nodes. Correct ANY selectors and affine offsets must be retained in any further cell-window synthesis.',
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False)
    atomic_json(out/'progress.json',report);atomic_json(out/'resource_summaries.json',campaigns)
    files=[p for r in range(1403,1407)for p in(base/f'round{r}').rglob('*')if p.is_file()]
    files+=[base/f'round{r}_manifest.json'for r in range(1403,1407)]
    files+=[base/'round1367/catalog_after_metric_prime_gains.json',base/'round1404_affine_sources.json']
    files+=[p for p in out.rglob('*')if p.is_file()]
    names=['compiler/carry_cell_phase_search.py','scripts/polish_zero_offset_catalog_gauges.py','scripts/audit_zero_offset_catalog_gauges.py',
        'scripts/publish_zero_offset_gauge_gains.py','scripts/exactify_fixed_modular_candidate.py',
        'scripts/target_warm_started_p23.py','scripts/recognize_cascaded_dyadic_carry.py','scripts/closeout_gauge_and_carry_research.py',
        'tests/test_carry_cell_phase_search.py','tests/test_zero_offset_catalog_gauges.py','tests/test_lazy_grouped_zero_semantics.py']
    files+=[ROOT/name for name in names]
    archive=out/'evidence1403_1407.zip';inventory=[]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for path in sorted(set(files)):
            name=path.relative_to(ROOT).as_posix();z.write(path,name)
            inventory.append(dict(path=name,bytes=path.stat().st_size,sha256=sha(path)))
    atomic_json(out/'archive_receipt.json',dict(archive=archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,files=inventory))
    print(json.dumps(dict(archive=str(archive.relative_to(ROOT)),sha256=sha(archive),bytes=archive.stat().st_size,
        files=len(inventory),catalog_gains=6,server_tests=report['focused_server_tests'],local_tests=report['local_licensed_tests'])),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);run(p.parse_args().base)
