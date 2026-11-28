"""Bind the wider signature tests,fast prime pilot,and corrected ANY solver."""
from pathlib import Path
from xml.etree import ElementTree
import argparse,hashlib,json,subprocess,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import verify_signature_certificate,certify_free_orbit_validity
from scripts.verify_metric_prime_gain import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())


def prime_chart_replay(row):
    p=row['modulus'];L=row['left_basis'];R=row['right_basis'];n=len(L)+len(R)
    proof=row['LP']['exact_matrix_certificate'];zero=row['selected_words'];iz=proof['zero_indices'];ir=proof['inequality_indices'];v=proof['weights']
    if len(v)!=len(iz)+len(ir)or any(w<0 for w in v[len(iz):]):raise ValueError('invalid Farkas weight domain')
    moments=[0]*(n*(n+1)//2+1);rhs=0
    def semantic(word):
        x=sum((word>>i&1)*w for i,w in enumerate(L))%p
        y=sum((word>>(i+len(L))&1)*w for i,w in enumerate(R))%p
        return x,y
    if {semantic(w)for w in zero}!={(a,pow(a,-1,p))for a in range(1,p)}:
        raise ValueError('selected chart does not cover all unit pairs')
    for word,weight,iszero in[(zero[i],w,True)for i,w in zip(iz,v[:len(iz)])]+[(i,w,False)for i,w in zip(ir,v[len(iz):])]:
        if not 0<=word<1<<n:raise ValueError('proof word outside complete native cube')
        x,y=semantic(word);invalid=x*y%p!=1
        if iszero and invalid:raise ValueError('invalid selected zero')
        bits=[word>>i&1 for i in range(n)];at=n
        for i,b in enumerate(bits):moments[i]+=int(weight)*b
        for i in range(n):
            for j in range(i+1,n):moments[at]+=int(weight)*bits[i]*bits[j];at+=1
        moments[-1]+=int(weight)
        if not iszero:rhs+=int(weight)*int(invalid)
    if any(moments)or rhs<=0:raise ValueError('literal prime quadratic moment identity failed')
    return dict(status='exact_fixed_transversal_excluded_NOT_the_radix',variables=n,positive_rhs=rhs)


def audit(base,catalog):
    count=[]
    for filename in('round1396/joint33_36/universal.json','round1396/joint34_36/universal.json',
                     'round1397/joint33_34_36/universal.json','round1398/pair33_34.proof.json'):
        path=base/filename;d=read(path)
        verdict=verify_signature_certificate(d['exact_certificate'],d['decoder'],d['prefix_bits'],
            d['source_selected_zero_words'],d['maximum_count'],d['finite_signature'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('signature scalar replay differs')
        count.append(dict(path=filename,sha256=sha(path),verdict=verdict,
            free_modes=certify_free_orbit_validity(d['decoder'],d['prefix_bits']+d['maximum_count'].bit_length())))
    pilot=read(base/'round1399/prime83.json')
    if pilot['catalog_sha256']!=sha(catalog)or pilot['integer_candidates']:raise ValueError('unexpected pilot state requires fresh gain audit')
    primes=[prime_chart_replay(row)for row in pilot['records']]
    p23=read(base/'round1400/p23.json')
    if p23['catalog_sha256']!=sha(catalog)or p23['integer_candidates']:raise ValueError('unexpected p23gain requires fresh audit')
    copies=[]
    for row in p23['records']:
        q=list(map(int,row['known_feasible_COPY_coefficients']))
        checked=gray_audit(q,row['left_basis'],row['right_basis'],23)
        old=row['known_feasible_cube_audit']
        if checked['all_zero_words']!=old['all_zero_words']or checked['covered_semantics']!=22:
            raise ValueError('independent COPY feasibility audit differs')
        copies.append(dict(index=row['index'],variables=row['variables'],assignments=checked['assignments'],
            covered_semantics=22,solver_status=row['solver_status']))
    return dict(status='multi_context_and_discovery_evidence_independently_replayed',
        exact_signature_families=count,exact_prime83_fixed_chart_decisions=primes,
        prime83_charts_tested=len(primes),prime83_total_seconds=pilot['seconds'],
        p23_COPY_feasibility_audits=copies,p23_bounded_search_seconds=p23['seconds'],
        new_QUBO_entries=0,production_catalog_mutated=False)


def run(base):
    base=base.resolve();out=base/'round1402';out.mkdir(exist_ok=True)
    if(out/'progress.json').exists():raise ValueError('immutable closeout exists')
    catalog=base/'round1367/catalog_after_metric_prime_gains.json'
    if sha(catalog)!='6ecb6a0ce74205551ca2d0f06c14031e2117710a9a5975c1f31172309c6e3feb':raise ValueError('source catalog differs')
    campaigns={};states={}
    for r in range(1396,1402):
        c=read(base/f'round{r}/campaign_summary.json')
        expected='complete_with_failed_jobs'if r in(1396,1400)else'complete'
        if c['status']!=expected or c['unstarted_jobs']:raise ValueError(f'unexpected campaign state {r}')
        for job in c['jobs']:
            rc=1 if r==1396 and job['name']=='retain_all_hard33_34_36_jointly_count_other5'else -6 if r==1400 and job['name']=='exact_groups_false_UNSAT_offset_and_split_feasibility_regression'else 0
            if job['returncode']!=rc:raise ValueError('unexpected failure or unreviewed state')
        if(int(c['limits']['memory.swap.max'])or int(c['limits']['memory.max'])>134909212672
           or sum(map(int,c['concurrent_owned_memory_caps'].values()))>134909212672 or len(c['affinity'])>64):raise ValueError('unsafe budget')
        events=dict(line.split()for line in c['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('OOM event')
        result=subprocess.run(['systemctl','--user','show',f'cryptoqubo-compact-20261027-r{r}',
            '--property=ActiveState,SubState,Result,ExecMainStatus'],capture_output=True,text=True,check=False)
        state=dict(line.split('=',1)for line in result.stdout.splitlines()if'='in line)
        if state.get('ActiveState')not in('inactive','failed'):raise ValueError('research handle still live/unreadable')
        campaigns[r]=c;states[r]=state
    evidence=audit(base,catalog);atomic_json(out/'independent_replay.json',evidence)
    suites=list(ElementTree.parse(base/'round1401/regression.xml').getroot().iter('testsuite'))
    if not suites or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):raise ValueError('focused licensed regression not green')
    p23=read(base/'round1400/p23.json')
    # Preserve the precise worker version,which differs only in later status
    # messages. Do not merely label the current source as the historical one.
    current=(ROOT/'scripts/exactify_fixed_modular_candidate.py').read_text()
    historical=current.replace('f"verified by exhaustive lazy separation in {rounds} rounds; "\n          + ("exact indicator witness groups" if candidate_groups is not None else "fixed codebook")',
        'f"verified by exhaustive lazy separation in {rounds} rounds"')
    historical=historical.replace('f"lazy {\'exact-indicator-group\' if candidate_groups is not None else \'fixed-codebook\'} "\n      f"recovery {status} after {rounds} rounds"',
        'f"lazy fixed-codebook recovery {status} after {rounds} rounds"')
    historical_bytes=next((blob for blob in(historical.encode(),historical.replace('\n','\r\n').encode())
                          if hashlib.sha256(blob).hexdigest()==p23['exactifier_sha256']),None)
    if historical_bytes is None:
        raise ValueError('could not recover the exact source version used by the p23 worker')
    snapshot=out/'source_snapshot/scripts/exactify_fixed_modular_candidate.py';snapshot.parent.mkdir(parents=True,exist_ok=True)
    snapshot.write_bytes(historical_bytes)
    report=dict(format='cryptoqubo.multi-context-and-existential-group-progress.v1',goal_status='active',
        previous_goal_turn_classification='progress: three joint one-context families exactly closed in2.37-2.48s,90+20artifacts retrieved and locally replayed',
        classification='progress: stronger triple-context family exactly excluded,including the unresolved pair by certificate refinement;52prime83fixed charts screened exactly;corrected an over-restrictive existential-group helper and tested compact p23 splits',
        independent_evidence=evidence,new_catalog_entries=0,main_catalog_sha256=sha(catalog),main_catalog_NOT_mutated=True,
        group_model_correction=dict(old_model='sum(E(group))<=len(group)-1: sufficient,not necessary',
            counterexample=dict(modulus=2,left_basis=[1,1],right_basis=[1],coefficients=[-1,100,-1,0,0,0,2],valid_group_energies=[0,101]),
            replacement='nonnegative energies + binary indicator OR of zero witnesses',
            aggregate_restriction_was_already_documented='docs/fixed_modulus_qubo_research.md:1585',
            novelty_is_helper_repair_and_regression_NOT_discovery_of_the_old_restriction=True,
            previous_exhaustively_verified_SAT_certificates_remain_sound=True,
            prior_sum_model_UNSAT_is_NOT_unrestricted_existential_UNSAT=True,
            physical_coefficient_and_energy_constant_bounds_now_separately_expressible=True),
        p23=dict(tested=len(p23['records']),candidate_bank=p23['candidates'],
            outcomes=[r['solver_status']for r in p23['records']],all_charts_feasible_before_Q2_search=True,
            no_timeout_is_an_infeasibility_proof=True),
        final_focused_server_tests=sum(int(s.attrib['tests'])for s in suites),
        engineering=dict(round1396='Triple label family exceeded literal decoder batch guard;fixed by complete chunked threshold evaluation;1397closes it exactly.',
            round1400='Old full codebook suite aborted inside unrelated SciPy/HiGHS native path under bounded server environment after5new controls passed. Log preserved. The same full suite passed locally24tests+11subtests. Focused server suite1401passes.'),
        resources=dict(server='157.181.172.78',forbidden_server_used=False,unit_states=states,
            peak_sampled_cgroup_bytes=max(c['peak_cgroup_bytes']for c in campaigns.values()),
            largest_recorded_simultaneous_caps=max(sum(map(int,c['concurrent_owned_memory_caps'].values()))for c in campaigns.values()),
            all_swap_caps_zero=True,no_OOM=True),
        uniform_linear_compiler_proved=False,
        next_priority='Stop deterministic aggregation of the five literal roots on this fixed33prefix teacher:even the strongest tested three-hard-state signature is exactly impossible. Change the zero chart/technology cell or permit prefix-dependent coordinates. For catalog discovery,52min-popcount charts do NOT reject their83radices:use exact representative-selection,not the old energy-sum shortcut. p23corrected indicator cases were only3-second bounded runs;no global negative result. Preserve offsets and independently audit any new integer hit before publication.')
    atomic_json(out/'progress.json',report);atomic_json(out/'resource_summaries.json',campaigns)
    source_names=['compiler/count_face_quotient.py','compiler/native_inverse_decoder.py','compiler/exact_farkas_support.py',
        'compiler/signature_certificate_coarsening.py','scripts/probe_universal_count_faces.py',
        'scripts/probe_joint_faces_incremental.py','scripts/prepare_multi_context_signature.py',
        'scripts/transfer_joint_signature_obstruction.py','scripts/scan_parent_lift_feasibility.py',
        'scripts/exactify_fixed_modular_candidate.py','scripts/probe_corrected_grouped_p23.py',
        'scripts/closeout_multi_context_and_group_fix.py']
    source_names+=['tests/'+name for name in('test_multi_context_signature.py','test_exact_farkas_support.py',
        'test_signature_certificate_coarsening.py','test_parent_lift_lp_feasibility.py',
        'test_lazy_grouped_zero_semantics.py','test_corrected_p23_split_feasibility.py','test_native_inverse_decoder.py')]
    paths=[p for r in range(1396,1402)for p in(base/f'round{r}').rglob('*')if p.is_file()]
    paths+=[base/f'round{r}_manifest.json'for r in range(1396,1402)]
    paths+=[p for p in out.rglob('*')if p.is_file()]+[catalog,base/'round1377/verified_source.json']
    paths+=[ROOT/name for name in source_names]
    archive=out/'evidence1396_1402.zip';inventory=[]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for path in sorted(set(paths)):
            name=path.relative_to(ROOT).as_posix();z.write(path,name)
            inventory.append(dict(path=name,bytes=path.stat().st_size,sha256=sha(path)))
    atomic_json(out/'archive_receipt.json',dict(archive=archive.name,archive_sha256=sha(archive),archive_bytes=archive.stat().st_size,files=inventory))
    print(json.dumps(dict(archive=str(archive.relative_to(ROOT)),sha256=sha(archive),bytes=archive.stat().st_size,
        files=len(inventory),exact_signature_boundaries=4,exact_fixed_prime83_charts=len(evidence['exact_prime83_fixed_chart_decisions']),
        tests=report['final_focused_server_tests'],new_catalog_entries=0)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);run(p.parse_args().base)
