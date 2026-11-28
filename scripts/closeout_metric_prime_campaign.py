"""Archive actual verified prime improvements and their exact limited scope."""
from pathlib import Path
from datetime import datetime,timezone
from xml.etree import ElementTree
import argparse
import json
import sys
import zipfile
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.publish_conditioned_prime_gains import canonical_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.proof_streaming import file_sha256


def read(path):return json.loads(path.read_text())


def run(base):
    base=base.resolve();out=base/'round1229';out.mkdir(exist_ok=True)
    progress=base/'round1222_1228_progress.json';archive=base/'evidence1222_1228.zip';sources=out/'metric_prime_sources.zip'
    if any(p.exists()for p in(progress,archive,sources)):raise ValueError('immutable closeout already exists')
    first=read(base/'round1225/promotion.json');second=read(base/'round1228/promotion.json')
    initial=base/'round1225/catalog_before_metric_prime_gains/qubo_mod_n_eq_k.json'
    final=base/'round1228/catalog_after_metric_prime_gains.json'
    if file_sha256(initial)!=first['old_main_sha256']or file_sha256(final)!=second['new_main_sha256']or first['new_main_sha256']!=second['old_main_sha256']:
        raise ValueError('publication chain hashes differ')
    before=load_modular_cache(initial);after=load_modular_cache(final);keys={(p,1,False)for p in(71,73,79)}
    if {k:canonical_entry(v)for k,v in before.items()if k not in keys}!={k:canonical_entry(v)for k,v in after.items()if k not in keys}:
        raise ValueError('unrelated catalog changes in publication chain')
    gains=[]
    for p in(71,73,79):
        key=(p,1,False);proof=read(base/f'round1227/proof{p}.json')
        if proof['legacy_entry']!=canonical_entry(after[key])or proof['source_catalog_sha256']!=second['old_main_sha256']:
            raise ValueError('published result is not bound to its independent proof')
        if cache_entry_score(after[key])>=cache_entry_score(before[key]):raise ValueError('not an actual overall gain')
        gains.append(dict(modulus=p,variables=int(after[key][0])+int(after[key][1]),auxiliaries=0,
            initial_score=cache_entry_score(before[key]),final_score=cache_entry_score(after[key]),
            proof=f'round1227/proof{p}.json',proof_sha256=file_sha256(base/f'round1227/proof{p}.json'),
            independent_candidate_assignments=proof['candidate_Gray_integer_audit']['assignments'],
            independent_unit_pairs=proof['candidate_Gray_integer_audit']['covered_semantics'],
            radices_unchanged=before[key][2:5]==after[key][2:5]))
    campaigns={}
    for n in(1222,1223,1224,1226,1227):
        d=read(base/f'round{n}/campaign_summary.json')
        if d['status']!='complete'or d['unstarted_jobs']or any(j['returncode']for j in d['jobs']):raise ValueError('scientific job not successfully terminal')
        if int(d['limits']['memory.swap.max'])or sum(map(int,d['concurrent_owned_memory_caps'].values()))>134909212672:raise ValueError('unsafe resource record')
        events=dict(line.split()for line in d['final_memory_events'].splitlines())
        if any(int(events.get(k,0))for k in('oom','oom_kill')):raise ValueError('unexpected OOM')
        campaigns[n]=d
    oldteacher=read(base/'round949/profile79.json');coherent=read(base/'round962/chart1.profile.json')
    _,F=features(oldteacher['selected_words'],20);E=F.astype(np.int64)@np.asarray(after[79,1,False][6],dtype=np.int64)
    released=[dict(word=w,energy=int(e))for w,e in zip(oldteacher['selected_words'],E)if e]
    _,G=features(coherent['selected_words'],20)
    if np.any(G.astype(np.int64)@np.asarray(after[79,1,False][6],dtype=np.int64))or released!=[dict(word=12172,energy=180)]:
        raise ValueError('new chart / exact old-teacher escape accounting differs')
    suites=list(ElementTree.parse(base/'round1227_regression.xml').getroot().iter('testsuite'))
    tests=sum(int(s.attrib['tests'])for s in suites)
    if tests!=63 or any(int(s.attrib.get(k,0))for s in suites for k in('errors','failures','skipped')):raise ValueError('regression evidence differs')
    report=dict(format='cryptoqubo.verified-inequality-metric-prime-progress.v1',date=datetime.now(timezone.utc).isoformat(),goal_status='active',
        production_catalog_entries_improved=3,new_moduli=0,catalog_entries=len(after),
        uniform_linear_sparse_maxQ2_compiler_proved=False,gains=gains,
        initial_main_SHA256=first['old_main_sha256'],current_main_SHA256=second['new_main_sha256'],
        unchanged_companion_JSON_SHA256=second['companion_JSON_hashes'],all_unrelated_entries_preserved=True,
        method='Exact full native integer zero lattice; append tight-row energy images to the LLL metric; verify unimodular native basis preservation; nearest-plane/randomized rounding and small exact-coordinate repair. Then rebase on actual valid integer incumbents.',
        why_not_a_new_linear_compiler='Unchanged finite radices and variable counts. The metric is a rounding/recovery heuristic; no all-width state transition, maxQ2 family, or optimality claim follows.',
        exact_p79_representative_finding=dict(old_selected_rank=oldteacher['exact_zero_parameterization']['exact_zero_rank'],
            coherent_selected_rank=coherent['exact_zero_parameterization']['exact_zero_rank'],
            released_old_teacher_zeros=released,all_coherent_selected_zeros_preserved=True,
            interpretation='Old fixed-teacher floor2107 remains correct for that required raw witness. The new point uses a different complete semantic representative chart;every inverse pair remains represented.'),
        priority_tradeoffs='Coefficient magnitude precedes NNZ/L1. Final p79L1 rises82699->100297 while maxQ falls2107->1955;no claim of improvement in every annealer metric.',
        independently_verified_by=['Python-integer Gray-code energy updates on every native word',
                                  'Different reversed-coordinate half-cube oracle;all raw zeros compared',
                                  'Fresh local publisher full-cube/complete-residue/all-semantic-pair audit'],
        publication_reports=['round1225/promotion.json','round1228/promotion.json'],
        regressions=dict(tests=tests,failures=0,artifact='round1227_regression.xml'),
        resources=dict(scientific_campaigns=len(campaigns),jobs=sum(len(d['jobs'])for d in campaigns.values()),
            peak_sampled_cgroup_bytes=max(d['peak_cgroup_bytes']for d in campaigns.values()),
            largest_recorded_aggregate_owned_RAM_cap_bytes=max(sum(map(int,d['concurrent_owned_memory_caps'].values()))for d in campaigns.values()),
            minimum_system_available_bytes=min(d['minimum_system_available_bytes']for d in campaigns.values()),
            maximum_campaign_CPU_affinity=max(len(d['affinity'])for d in campaigns.values()),
            all_scientific_jobs_terminal=True,all_campaign_swap_caps_zero=True,server='157.181.172.78',forbidden_80_never_used=True),
        next_priority='Use the newly verified integer chart incumbents and energy-aware metrics rather than repeat coefficient-Euclidean rounding. Remaining numeric LP radii71~551.7,73~349.7,79~1366.4 are diagnostics only. Further coefficient gains do not solve the principal O(r) dyadic state-retirement/compiler problem;that still requires a genuinely repeatable compact transition.')
    atomic_json(progress,report);atomic_json(out/'resource_summaries.json',campaigns)
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in('compiler','scripts','sat_qubo','tests'):
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,p.relative_to(ROOT).as_posix())
    paths=[p for n in range(1222,1229)for p in(base/f'round{n}').rglob('*')if p.is_file()]
    paths +=[base/f'round{n}_manifest.json'for n in(1222,1223,1224,1226,1227,1229)]
    paths +=[base/'round1227_regression.xml',progress,sources,out/'resource_summaries.json']
    paths +=[base/path for path in('round949/profile71.json','round949/lp71.json','round949/profile73.json','round949/lp73.json',
        'round949/profile79.json','round951/p71.json','round951/p73.json','round962/chart1.profile.json','round962/chart1.json','round963/p79.json')]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in sorted(set(paths)):z.write(p,p.relative_to(ROOT).as_posix())
    receipt=dict(archive=archive.name,archive_sha256=file_sha256(archive),archive_bytes=archive.stat().st_size,
        sources_sha256=file_sha256(sources),progress_sha256=file_sha256(progress),originals_preserved=True,
        production_catalog_entries_improved=3,current_main_sha256=second['new_main_sha256'])
    atomic_json(out/'archive_receipt.json',receipt);print(receipt,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);a=p.parse_args();run(a.base)
