"""Preserve terminal radix experiments and precisely scoped arithmetic results."""
from pathlib import Path
from datetime import datetime, timezone
from xml.etree import ElementTree
import argparse
import json
import os
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def read(path):
    return json.loads(path.read_text())


def run(base):
    base = base.resolve()
    destination = base / 'round1214'
    destination.mkdir(exist_ok=True)
    archive = base / 'evidence1196_1213.zip'
    sources = destination / 'moment_radix_sources.zip'
    progress = base / 'round1196_1213_progress.json'
    if archive.exists() or sources.exists() or progress.exists():
        raise ValueError('immutable closeout already exists: inspect instead of replacing')
    snapshots = base / 'round1194/catalogs'
    expected_hashes = {
        'qubo_mod_n_eq_k.json':'e3f91a15954a822b67433039405ebef998b2af69077172d4c95910db4717f0b6',
        'qubo_mod_n_eq_k_maxQ2.json':'1b2dd637174143bea68fa736da8696f2d9a4fbc656bef25232c9b4bd92e2a792',
        'qubo_mod_n_eq_k_shared_decoders.json':'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f',
    }
    for name, digest in expected_hashes.items():
        if file_sha256(snapshots/name) != digest:
            raise ValueError('authoritative catalog snapshot changed')
    campaigns = {}
    failures = []
    for number in range(1196,1214):
        r = read(base/f'round{number}/campaign_summary.json')
        if r['status'] not in ('complete','complete_with_failed_jobs') or r['unstarted_jobs']:
            raise ValueError('unobserved terminal campaign')
        if int(r['limits']['memory.swap.max']) or int(r['limits']['memory.max']) > 134909212672:
            raise ValueError('resource budget violation')
        if sum(map(int,r['concurrent_owned_memory_caps'].values())) > 134909212672:
            raise ValueError('aggregate owned resource budget violation')
        events = dict(line.split() for line in r['final_memory_events'].splitlines())
        if any(int(events.get(k,0)) for k in ('oom','oom_kill')):
            raise ValueError('OOM must be investigated before closeout')
        campaigns[number] = r
        failures.extend(dict(round=number,**j) for j in r['jobs'] if j['returncode'])
    moment = read(base/'round1212/moment_covers.json')
    audit = read(base/'round1213/moment_covers.audit.json')
    if audit['source_sha256'] != file_sha256(base/'round1212/moment_covers.json'):
        raise ValueError('stale moment audit')
    if audit['status'] != 'moment_cover_independent_formal_series_audit_complete':
        raise ValueError('independent moment audit incomplete')
    if len(audit['records']) != len(moment['records']):
        raise ValueError('missing moment records')
    conflicts = read(base/'round1206/conflicts.audit.json')
    signs = read(base/'round1209/signs.audit.json')
    if signs['report_sha256'] != file_sha256(base/'round1201/recharts.json'):
        raise ValueError('stale square-sign audit')
    suites = list(ElementTree.parse(base/'round1213_regression.xml').getroot().iter('testsuite'))
    tests = sum(int(s.attrib['tests']) for s in suites)
    if tests != 53 or any(int(s.attrib.get(k,0)) for s in suites for k in ('errors','failures','skipped')):
        raise ValueError('regression evidence differs')
    portfolio = [read(p) for p in sorted((base/'round1202').glob('square*.json'))]
    if any(q.get('coefficients') for r in portfolio for q in r['queries']):
        raise ValueError('unreviewed positive must be audited before closeout')
    next_priority = (
        'The O(r) inverse compiler is still open. Do not repeat unchanged fixed-root/sign, '
        'mean-copy, or minimum-output square portfolios. Moment/cumulant reconstruction '
        'predicts square OUTPUT radices, not inverse QUBO separators. For square search, '
        'relax output width where unique-root-pair Hall/trade obstructions dominate and '
        'batch those exact trade constraints before LP. For the main dyadic goal, a '
        'genuinely different collective state transition must establish constant/amortized '
        'variable and interaction increments, coverage and assembled coefficient bounds. '
        'No literal constant-state finite automaton is being assumed: that would be an '
        'additional restriction, not a necessary condition for a sparse linear QUBO.'
    )
    report = dict(
        format='cryptoqubo.moment-radix-closeout.v1',date=datetime.now(timezone.utc).isoformat(),
        goal_status='active',production_catalog_improvements=0,new_moduli=0,
        uniform_linear_sparse_maxQ2_compiler_proved=False,public_catalogs_unchanged=True,
        authoritative_local_catalog_SHA256=expected_hashes,
        server_default_catalogs_are_stale_and_not_used=True,
        present_finite_frontier=[dict(modulus=1024,variables=26,maxQ=2),
                                dict(modulus=4096,variables=35,maxQ=7),
                                dict(modulus=8192,variables=39,maxQ=18)],
        growth_claim=dict(width='r=log2(modulus)',desired_bound='V(r)<=6*r-C',
                          status='unproved; neither a compiler nor a full multiplication encoding follows from finite leaf counts',
                          proof_obligations=['uniform constructive transition and decoded arithmetic coverage',
                                             'constant or amortized counted-variable increment',
                                             'linear nonzero interactions independently of variable count',
                                             'assembled max|Q|<=2, including repeated gadget contributions',
                                             'efficient factor-range and decoder interfaces for factoring']),
        positive_structural_results=dict(
            square_output_reflection_bound='Every affine cube image is closed under y -> t-y; QR(p) union(t-QR(p)) is mandatory.',
            character_sum_formula='For nonzero t: |QR0 intersect(t-QR0)|=(p+2-chi(-1)+2chi(t))/4.',
            tight_minus_three_obstruction='Under checked nonzero-cumulant/order conditions, p=2^(k+1)-3 has no k-digit affine square-output cover; examples29,61,509,1021,4093.',
            moment_reconstruction='Enumerate reflection-invariant image MULTISETS; even cumulants and Newton identities recover squared radix weights; full image comparison verifies them.',
            moment_constructor=(base/'round1212/moment_covers.json').as_posix(),
            independent_formal_log_audit=audit,
            not_a_QUBO_separator_or_uniform_linear_family=True),
        square_minimum_output_widths=[dict(modulus=r['modulus'],minimum_width=r['minimum_output_width_proved']) for r in audit['records']],
        sound_square_witness_obstructions=dict(Hall=conflicts['Hall'],trades=conflicts['trades'],Farkas=conflicts['Farkas'],
                                               audit=(base/'round1206/conflicts.audit.json').as_posix(),
                                               these_are_necessary_QUBO_obstructions_not_Sidon_proxies=True),
        bounded_square_portfolio=dict(pairs=sum(len(r['queries']) for r in portfolio),
                                      LP_queries=sum(q['LP_queries'] for r in portfolio for q in r['queries']),
                                      new_entries=0,scope='Selected affine input/output radices at29,31,37,41; NOT global infeasibility.',
                                      numerical_only_Farkas_blocks_are_heuristic_not_certificates=True),
        source_bound_sign_recharts=dict(independent_audit=signs,new_zero_auxiliary_interfaces=0,
                                       scope='Fixed source QUBO zero set and specified coordinate allocations; not all encodings.'),
        mean_copy_result=dict(theorem='Nonnegative multilinear source evaluated at group means stays nonnegative; isolated source zeros force copies consistent.',
                              weighted_1_2_means_supported=True,new_compact_catalog_entries=0,
                              p23_LP_first_source_templates_and_variants='1196-1213 evidence retained; no general13/14-variable maxQ2 infeasibility claim.'),
        operational_failures_preserved=failures,
        repairs=['SAT phases are not a warm start: explicitly test seeded witness first.',
                 'Legacy auxiliary coefficient ordering differs from flat full-pair ordering: converter and independent legacy energy audit added.'],
        regressions=dict(tests=tests,failures=0,artifact='round1213_regression.xml'),
        resources=dict(campaigns=len(campaigns),jobs=sum(len(r['jobs']) for r in campaigns.values()),
                       maximum_sampled_cgroup_bytes=max(r['peak_cgroup_bytes'] for r in campaigns.values()),
                       maximum_recorded_aggregate_owned_RAM_cap_bytes=max(sum(map(int,r['concurrent_owned_memory_caps'].values())) for r in campaigns.values()),
                       minimum_system_available_bytes=min(r['minimum_system_available_bytes'] for r in campaigns.values()),
                       maximum_campaign_CPU_affinity=max(len(r['affinity']) for r in campaigns.values()),
                       all_campaign_swap_caps_zero=True,all_campaigns_terminal=True,
                       server='157.181.172.78',forbidden_80_never_used=True),
        next_priority=next_priority)
    atomic_json(progress,report)
    atomic_json(destination/'resource_summaries.json',campaigns)
    ledger_path = base/'campaign_ledger.json'
    ledger = read(ledger_path)
    ledger.update(goal_status='active',latest_moment_radix_report=progress.name,
                  latest_owned_running_campaigns=0,next_priority_after1213=next_priority)
    atomic_json(ledger_path,ledger)
    source_folders = ('scripts','compiler','sat_qubo','tests')
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1) as z:
        for folder in source_folders:
            for p in sorted((ROOT/folder).glob('*.py')):
                z.write(p,p.relative_to(ROOT).as_posix())
    paths = [p for n in range(1196,1214) for p in (base/f'round{n}').rglob('*') if p.is_file()]
    paths += [base/f'round{n}_manifest.json' for n in range(1196,1215) if (base/f'round{n}_manifest.json').exists()]
    paths += [progress,base/'round1213_regression.xml',sources,destination/'resource_summaries.json']
    if os.statvfs(base).f_bavail * os.statvfs(base).f_frsize < sum(p.stat().st_size for p in paths) + (1<<28):
        raise ValueError('insufficient backup disk headroom')
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1) as z:
        for p in sorted(set(paths)):
            z.write(p,p.relative_to(ROOT).as_posix())
    receipt = dict(archive=archive.name,archive_sha256=file_sha256(archive),archive_bytes=archive.stat().st_size,
                   sources_sha256=file_sha256(sources),progress_sha256=file_sha256(progress),
                   originals_preserved=True,production_catalog_entries_added=0)
    atomic_json(destination/'archive_receipt.json',receipt)
    print(receipt,flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base',type=Path,required=True)
    args = parser.parse_args()
    run(args.base)
