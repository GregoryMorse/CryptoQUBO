"""Record scoped results, preserve failures, archive immutable research evidence."""
from pathlib import Path
from datetime import datetime,timezone
import argparse,json,os,sys,tarfile,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.anchored_relation_cells import canonical_anchored_cell
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base):
    destination=base/'round1194';destination.mkdir(exist_ok=True)
    catalog_hashes={'qubo_mod_n_eq_k.json':'e3f91a15954a822b67433039405ebef998b2af69077172d4c95910db4717f0b6',
        'qubo_mod_n_eq_k_maxQ2.json':'1b2dd637174143bea68fa736da8696f2d9a4fbc656bef25232c9b4bd92e2a792',
        'qubo_mod_n_eq_k_shared_decoders.json':'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f'}
    for name,expected in catalog_hashes.items():
        if file_sha256(destination/'catalogs'/name)!=expected:raise ValueError('authoritative local catalog snapshot changed')
    campaigns={};failures=[]
    for number in range(1155,1194):
        path=base/f'round{number}/campaign_summary.json'
        if not path.exists():continue
        r=json.loads(path.read_text())
        if r['status']not in('complete','complete_with_failed_jobs')or r['unstarted_jobs']:raise ValueError('campaign has not reached an observed terminal state')
        if int(r['limits']['memory.swap.max'])or int(r['limits']['memory.max'])>134909212672:raise ValueError('unsafe resource record')
        events=dict(line.split()for line in r['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('unexpected OOM event must be investigated')
        campaigns[number]=r
        failures.extend(dict(round=number,**j)for j in r['jobs']if j['returncode'])
    orbits=json.loads((base/'round1169/orbits.json').read_text());closed=set();evidence=[]
    def collect(result,audit):
        r=json.loads(result.read_text());a=json.loads(audit.read_text())
        if not a.get('exact_UNSAT_RUP_replayed'):return
        if a['result_sha256']!=file_sha256(result):raise ValueError('independent orbit audit is stale')
        q,_=canonical_anchored_cell(tuple(r['template_coefficients']),r['anchor_slot'])
        found=[i for i,e in enumerate(orbits['entries'])if tuple(e['coefficients'])==q]
        if len(found)!=1:raise ValueError('audited closure cannot be assigned a unique orbit')
        closed.add(found[0]);evidence.append(dict(orbit=found[0],result=result.as_posix(),audit=audit.as_posix()))
    collect(base/'round1167/embedding.json',base/'round1170/audit_embedding.json')
    for old,audit in((1171,1172),(1174,1177),(1178,1181),(1182,1187),(1188,1190)):
        for p in sorted((base/f'round{old}').glob('orbit*.json')):
            check=base/f'round{audit}'/(p.stem+'.audit.json')
            if check.exists():collect(p,check)
    unresolved=sorted(set(range(len(orbits['entries'])))-closed)
    if len(closed)!=294 or unresolved!=[157,236,272]:raise ValueError('unexpected orbit portfolio accounting')
    majority=json.loads((base/'round1189/majorities.json').read_text());majority_audit=json.loads((base/'round1190/majority.audit.json').read_text())
    counts=json.loads((base/'round1192/counts.json').read_text());counts_audit=json.loads((base/'round1193/counts.audit.json').read_text())
    if(majority_audit['report_sha256']!=file_sha256(base/'round1189/majorities.json')or majority_audit['matching_triples']
            or majority_audit['exact_triples_enumerated']!=101274096):raise ValueError('majority replay differs')
    if(counts_audit['report_sha256']!=file_sha256(base/'round1192/counts.json')or not counts_audit['complete']
            or counts_audit['matching_queries']or counts_audit['exact_quotient_queries']!=92371200):raise ValueError('count-parity replay differs')
    current_unknown=[]
    for index in unresolved:
        p=base/f'round1188/orbit{index}.json';r=json.loads(p.read_text())
        if r['status']!='fixed_cell_embedding_SAT_unresolved_NOT_infeasibility':raise ValueError('unresolved case incorrectly classified')
        current_unknown.append(dict(orbit=index,checkpoint=p.as_posix(),checkpoint_sha256=file_sha256(p),saved_care_rows=len(r['enforced_care_rows'])))
    from xml.etree import ElementTree
    suite=ElementTree.parse(base/'round1192_regression.xml').getroot();suites=list(suite.iter('testsuite'))
    tests=sum(int(s.attrib['tests'])for s in suites)
    if tests!=21 or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):raise ValueError('regression evidence differs')
    next_priority=('Do not repeat the closed six-coordinate orbit tests or unchanged parent-root/teacher-span neighborhoods. '
        'Three fixed-cell templates remain genuinely unresolved with their semantic checkpoints preserved. '
        'For a uniform compiler, change the collective state representation or use a genuinely larger/new multi-output primitive. '
        'Prove bounded-interface closure and amortized <=6 counted ports per width, independent global nonnegativity, '
        'coefficient accumulation and decoder/coverage invariants; a finite linear-looking count sequence is not such a proof.')
    report=dict(format='cryptoqubo.collective-relation-and-count-parity-closeout.v1',date=datetime.now(timezone.utc).isoformat(),goal_status='active',
        production_catalog_improvements=0,new_moduli=0,uniform_linear_sparse_maxQ2_compiler_proved=False,public_catalogs_unchanged=True,
        authoritative_local_catalog_SHA256=catalog_hashes,server_default_catalogs_are_stale_and_were_not_used_for_these_probes=True,
        present_finite_frontier=[dict(modulus=1024,variables=26,maxQ=2),dict(modulus=4096,variables=35,maxQ=7),dict(modulus=8192,variables=39,maxQ=18)],
        growth_claim=dict(width='r=log2(modulus), not the modulus itself',
            desired_bound='V(r+1)<=V(r)+6 implies V(r)<=6*r-(6*r0-V(r0)) only AFTER a uniform inductive transition is proved.',
            user_examples='V(12)=36,V(13)=40 fit 4*r-12; they do not fit one exact 6*r-C with the same C.',
            separate_obligations=['constant number of newly counted variables per width','bounded or amortized finite interface; no retained-history explosion',
                'complete modular unit coverage and no false zero energies','linear newly added interactions and bounded reuse/degree',
                'assembled, not merely gadget-local, max|Q|<=2','efficient radix/binary and factor-range interfaces for a factoring application']),
        positive_partial_cell=dict(audit=(base/'round1164/audit_cells.json').as_posix(),covered_wrong_rows=512,newly_covered_rows=256,
            combined_with_previous_cover=1024,total_wrong_rows=2048,primitive='gauged NAE3 / adjacent-root, not a new abstract gadget family',not_full_leaf=True),
        fixed_nonroot_cell_portfolio=dict(anchored_orbits=297,independently_UNSAT_closed=294,unresolved=current_unknown,
            evidence=evidence,scope='One fixed phase/chart,855 saved Boolean-affine features,distinct feature slots,and the selected published six-coordinate nonroot facets;NOT all QUBOs or all phases.'),
        exact_collective_majority_probe=dict(triples=101274096,matches=0,seconds=majority['seconds'],independent_audit=majority_audit,scope=majority['scope']),
        exact_count_coordinate_probe=dict(one_root_queries=217344,two_root_queries=92371200,matching_odd_weight_vectors=0,
            seconds=counts['seconds_total'],independent_audit=counts_audit,scope=counts['scope']),
        other_scoped_probes=['Full475-kernel support<=8 mining found one partial cell,not a leaf.',
            '544 selected fixed-base lifts and544 unrestricted selected eight-coordinate LP queries found no hit;producer results only,not general infeasibility.',
            '359128 root product pairs and two-product quotient matching found no carry rewrite.',
            '13624 short-range Ti+/-root orTi+/-Tj proposals found no collective rewrite.'],
        operational_failures_preserved=failures,
        proof_memory_repair='Four1182proof serialization MemoryErrors recovered with all semantic care rows. Streaming proof export/replay now passes controls;232closed and independently replayed,157/236/272remain UNKNOWN.',
        regressions=dict(tests=tests,failures=0,artifact='round1192_regression.xml'),
        resources=dict(campaigns=len(campaigns),jobs=sum(len(r['jobs'])for r in campaigns.values()),
            maximum_sampled_cgroup_bytes=max(r['peak_cgroup_bytes']for r in campaigns.values()),
            maximum_recorded_aggregate_owned_RAM_cap_bytes=max(sum(map(int,r['concurrent_owned_memory_caps'].values()))for r in campaigns.values()),
            minimum_system_available_bytes=min(r['minimum_system_available_bytes']for r in campaigns.values()),
            maximum_campaign_CPU_affinity=len(max((r['affinity']for r in campaigns.values()),key=len)),
            all_campaign_swap_caps_zero=True,all_campaigns_terminal=True,server='157.181.172.78',forbidden_80_never_used=True),
        next_priority=next_priority)
    report_path=base/'round1155_1193_progress.json';atomic_json(report_path,report)
    atomic_json(destination/'resource_summaries.json',campaigns)
    ledger_path=base/'campaign_ledger.json';ledger=json.loads(ledger_path.read_text())
    ledger.update(goal_status='active',latest_collective_relation_report=report_path.name,latest_owned_running_campaigns=1,next_priority_after1193=next_priority)
    atomic_json(ledger_path,ledger)
    # Only repository Python source and the public finite cell tables:never
    # include home files,licenses,credentials,virtualenvs or arbitrary paths.
    archive_sources=destination/'collective_relation_sources.zip'
    if archive_sources.exists():raise ValueError('immutable source bundle already exists')
    source_dirs=('scripts','compiler','sat_qubo','tests')
    with zipfile.ZipFile(archive_sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in source_dirs:
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,p.relative_to(ROOT).as_posix())
        for name in('six_coordinate_facets.npz','six_coordinate_relation_cells.json'):
            p=ROOT/'compiler/data'/name;z.write(p,p.relative_to(ROOT).as_posix())
    archive=base/'evidence1155_1193.tar.gz'
    if archive.exists():raise ValueError('immutable evidence archive already exists')
    paths=[base/f'round{n}'for n in range(1155,1194)if(base/f'round{n}').exists()]
    paths += [p for n in range(1155,1195)if(p:=base/f'round{n}_manifest.json').exists()]
    paths += [report_path,base/'round1192_regression.xml',destination,
        base/'round1057/triangle88.npz',base/'round975/roots.json',base/'round1153/native.json',base/'round1147/kernel.json']
    total=sum(p.stat().st_size if p.is_file()else sum(f.stat().st_size for f in p.rglob('*')if f.is_file())for p in paths)
    if os.statvfs(base).f_bavail*os.statvfs(base).f_frsize<total+(1<<30):raise ValueError('insufficient archive disk headroom')
    with tarfile.open(archive,'w:gz',compresslevel=1)as tar:
        for p in paths:tar.add(p,arcname=p.resolve().relative_to(ROOT).as_posix())
    receipt=dict(evidence_archive=archive.name,evidence_sha256=file_sha256(archive),evidence_bytes=archive.stat().st_size,
        source_bundle_sha256=file_sha256(archive_sources),source_bundle_bytes=archive_sources.stat().st_size,
        progress_sha256=file_sha256(report_path),originals_preserved=True)
    atomic_json(destination/'archive_receipt.json',receipt);print(receipt,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);a=p.parse_args();run(a.base)
