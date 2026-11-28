"""Record the expanded-output/joint-model comparison without inflating negatives."""
from pathlib import Path
from datetime import datetime,timezone
from xml.etree import ElementTree
import argparse
import json
import sys
import zipfile

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def load(path):return json.loads(path.read_text())


def run(base):
    base=base.resolve();out=base/'round1221';out.mkdir(exist_ok=True)
    report_path=base/'round1215_1220_progress.json';archive=base/'evidence1215_1220.zip';sources=out/'expanded_square_sources.zip'
    if any(p.exists()for p in(report_path,archive,sources)):raise ValueError('immutable closeout already exists')
    campaigns={}
    for n in range(1215,1221):
        d=load(base/f'round{n}/campaign_summary.json')
        if d['status']!='complete'or d['unstarted_jobs']or any(j['returncode']for j in d['jobs']):raise ValueError('campaign not successfully terminal')
        if int(d['limits']['memory.swap.max'])or sum(map(int,d['concurrent_owned_memory_caps'].values()))>134909212672:raise ValueError('resource limit violation')
        events=dict(line.split()for line in d['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('unexpected OOM')
        campaigns[n]=d
    queries=[];profiles=[]
    for f in sorted((base/'round1216').glob('square*.json')):
        d=load(f);q=d['queries']
        if any(r.get('coefficients')or'continuous_coefficients'in r for r in q):raise ValueError('new feasible point requires its own audit')
        queries+=q;profiles.append(dict(file=f.name,sha256=file_sha256(f),modulus=d['modulus'],input_width=d['input_width'],output_width=d['output_width'],
            pairs=len(q),LP_queries=sum(r['LP_queries']for r in q),preloaded_trades=sum(len(r.get('preloaded_trade_blocks',[]))for r in q),
            lazy_trades=sum(len(r['exact_trade_blocks'])for r in q),seconds=d['seconds'],selected_pool_finished=d['selected_pair_portfolio_completed']))
    cuts=load(base/'round1219/conflicts.audit.json')
    if cuts['status']!='all_submitted_square_witness_conflicts_independently_checked':raise ValueError('cut audit incomplete')
    for r in cuts['records']:
        if r['sha256']!=file_sha256(base/'round1216'/r['file']):raise ValueError('stale cut audit')
    controls=load(base/'round1220/controls.audit.json')
    if controls['source_sha256']!=file_sha256(base/'round1218/controls.json'):raise ValueError('stale joint control audit')
    joint=[]
    for f in sorted((base/'round1218').glob('square*.json')):
        d=load(f)
        if d.get('coefficients')or d.get('sol_count'):raise ValueError('new joint incumbent requires verification')
        # All four experiments ended at a solver time limit, not UNSAT.
        if d['solver_status']!=9:raise ValueError('joint status differs from observed timeout')
        source=base/'round1216'/f"square{d['modulus']}_x{len(d['left_basis'])}_y{len(d['right_basis'])}.json"
        original=load(source)['queries'][d['source_query_index']]
        if any(d[k]!=original[k]for k in('modulus','left_basis','right_basis','left_offset','right_offset')):raise ValueError('joint and LP charts differ')
        joint.append(dict(file=f.name,modulus=d['modulus'],variables=d['variables'],continuous_coefficient_cap=d['coefficient_cap'],
            status='TIME_LIMIT_NO_INCUMBENT_NOT_UNSAT',nodes=d['nodes'],seconds=d['seconds'],
            observed_source_hash_matches_terminal_file=d['source_sha256']==file_sha256(source)))
    suites=list(ElementTree.parse(base/'round1220_regression.xml').getroot().iter('testsuite'))
    tests=sum(int(s.attrib['tests'])for s in suites)
    if tests!=57 or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):raise ValueError('regressions differ')
    catalog_hashes=load(base/'round1196_1213_progress.json')['authoritative_local_catalog_SHA256']
    report=dict(format='cryptoqubo.expanded-square-joint-comparison.v1',date=datetime.now(timezone.utc).isoformat(),goal_status='active',
        production_catalog_improvements=0,new_moduli=0,uniform_linear_sparse_maxQ2_compiler_proved=False,
        authoritative_local_catalog_SHA256=catalog_hashes,public_catalogs_unchanged=True,
        concrete_progress='Batched exact quadratic rectangle cuts before SAT/LP; expanded square output interfaces from5to6 digits; compared four identical charts with one-shot joint representative/separator MILPs.',
        methodology=dict(physical_auxiliaries=0,LP_coefficients_unbounded=True,maxQ2_was_NOT_a_search_constraint=True,
                         joint_MILP_continuous_coefficient_cap=4096,bounded_candidate_pools_NOT_all_radices=True),
        expanded_square_profiles=profiles,total_radix_pairs=len(queries),total_LP_queries=sum(r['LP_queries']for r in queries),
        independently_checked_conflicts=cuts,independently_checked_joint_controls=controls,joint_same_chart_comparisons=joint,
        interpretation='Batching removes most repeated trade iterations, but no selected chart reached continuous LP feasibility. Four joint MILPs also timed out with no incumbent. These results do NOT prove those charts infeasible and do NOT bound all square or inverse encodings.',
        regressions=dict(tests=tests,failures=0,artifact='round1220_regression.xml'),
        resources=dict(campaigns=len(campaigns),jobs=sum(len(d['jobs'])for d in campaigns.values()),
            peak_sampled_cgroup_bytes=max(d['peak_cgroup_bytes']for d in campaigns.values()),
            largest_recorded_aggregate_owned_RAM_cap_bytes=max(sum(map(int,d['concurrent_owned_memory_caps'].values()))for d in campaigns.values()),
            minimum_system_available_bytes=min(d['minimum_system_available_bytes']for d in campaigns.values()),
            maximum_single_campaign_CPU_affinity=max(len(d['affinity'])for d in campaigns.values()),
            all_campaigns_terminal=True,all_campaign_swap_caps_zero=True,server='157.181.172.78',forbidden_80_never_used=True),
        next_priority='Do not cold-restart these selected fixed-chart witness portfolios or treat timeout as UNSAT. The remaining difficulty is selecting jointly compatible coordinates/representatives and separator. For the dyadic O(r) goal, investigate a concrete collective transition or additional multi-output structure rather than extrapolate finite counts. Expanded-output squares remain open beyond the explicitly tested pools.')
    atomic_json(report_path,report);atomic_json(out/'resource_summaries.json',campaigns)
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in('compiler','scripts','sat_qubo','tests'):
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,p.relative_to(ROOT).as_posix())
    paths=[p for n in range(1215,1221)for p in(base/f'round{n}').rglob('*')if p.is_file()]
    paths +=[base/f'round{n}_manifest.json'for n in range(1215,1222)]
    paths +=[report_path,base/'round1220_regression.xml',sources,out/'resource_summaries.json']
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in sorted(set(paths)):z.write(p,p.relative_to(ROOT).as_posix())
    receipt=dict(archive=archive.name,archive_sha256=file_sha256(archive),archive_bytes=archive.stat().st_size,
        progress_sha256=file_sha256(report_path),sources_sha256=file_sha256(sources),originals_preserved=True)
    atomic_json(out/'archive_receipt.json',receipt);print(receipt,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);a=p.parse_args();run(a.base)
