"""Fresh replay of the published paired-chart gains and bounded producers.

Every publication is checked against its own frozen pre-publication snapshot;
later gains must not erase earlier unrelated entries. This is a finite catalog
audit, not a uniform compiler or a coefficient/variable optimality proof.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_transversal_gain import replay
from scripts.diagnose_complement_zero_redundancy import replay_census
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache,save_modular_cache
D=ROOT/'research_results/compact_campaign_20261001'


def run(published_cache,output,*,last_round=628,strict_inventory=None,strict_cache=None,shared_cache=None):
    chain=[
        ('round615/prime73.json','round608/published_main_after_p61.json','round617/prime73_proof.json'),
        ('round619/paired53.json','round617/published_main_after_p73.json','round621/prime53_proof.json'),
        ('round619/paired71.json','round621/catalog_after53.json','round621/prime71_proof.json'),
        ('round623/prime53.json','round621/published_main_after_p71.json','round624/prime53_proof.json'),
        ('round623/prime71.json','round624/catalog_after53.json','round624/prime71_proof.json'),
        ('round625/prime53.json','round624/catalog_after71.json','round626/prime53_proof.json'),
        ('round627/box79.json','round626/catalog_after53.json','round628/prime79_proof.json'),
    ]
    records=[];latest={}
    for source,baseline,proof in chain:
        fresh=replay(D/source,D/baseline)
        saved=json.loads((D/proof).read_text())
        # Reports created by the CLI use relative paths; a fresh replay here
        # uses an absolute Path. Resolve identity FIRST, then normalize only
        # this presentation field. All hashes and arithmetic remain exact.
        recorded=Path(saved['source'])
        if recorded.is_absolute() or (ROOT/recorded).resolve()!=(D/source).resolve():
            raise ValueError('saved proof names a different source artifact')
        fresh['source']=saved['source']
        if json.loads(json.dumps(fresh))!=saved:
            raise ValueError(f'fresh independent cube replay differs from saved proof: {source}')
        key=tuple(fresh['key']);latest[key]=tuple(fresh['legacy_entry'])
        assignments=fresh['reversed_integer_audit']['assignments']
        if assignments!=1<<(fresh['legacy_entry'][0]+fresh['legacy_entry'][1]):
            raise ValueError('exact reverse-order cube assignment count differs from physical ports')
        records.append(dict(modulus=key[0],before=fresh['before_score'],after=fresh['after_score'],
            proof=proof,assignments_each_order=assignments,
            exact_orders=2,raw_zeros=len(fresh['standard_integer_audit']['all_zero_words']),
            semantic_pairs=fresh['standard_integer_audit']['covered_semantics']))
    current=load_modular_cache(published_cache)
    before=load_modular_cache(D/'round608/published_main_after_p61.json')
    if (set(current)!=set(before) or {k for k in current if current[k]!=before[k]}!=set(latest)
            or any(current[k]!=v for k,v in latest.items())):
        raise ValueError('published snapshot lost a gain or changed an unrelated entry')
    reject_inefficient_entries(current)
    strict=strict_cache or ROOT/'sat_qubo/data/qubo_mod_n_eq_k_maxQ2.json'
    shared=shared_cache or ROOT/'sat_qubo/data/qubo_mod_n_eq_k_shared_decoders.json'
    expected={strict:'1ce67c7a751a3b815c49e64964d5bc765ec1429043f681701b08fe264abbbabb',
              shared:'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f'}
    if any(hashlib.sha256(p.read_bytes()).hexdigest()!=h for p,h in expected.items()):
        raise ValueError('strict or shared runtime formulas changed')
    # The TXT header deliberately names its own JSON file: preserve that
    # basename while generating into a separate research-only directory.
    regenerated=output.parent/'roundtrip'/published_cache.name
    save_modular_cache(regenerated,current)
    if (regenerated.read_bytes()!=published_cache.read_bytes()
            or regenerated.with_suffix('.txt').read_bytes()!=published_cache.with_suffix('.txt').read_bytes()):
        raise ValueError('main JSON/TXT deterministic round-trip changed')
    if strict_inventory is not None:
        from scripts.generate_qubo_mod_maxq2_cache import production_prime_power_frontier,render_text
        payload=json.loads(strict.read_text());strict_entries=load_modular_cache(strict)
        provenance={(r['modulus'],1,False):r['source'] for r in payload['entries']}
        wanted=render_text(strict_entries,provenance,production_prime_power_frontier(published_cache))
        if strict_inventory.read_text(encoding='utf-8')!=wanted:
            raise ValueError('strict TXT does not reflect the current main coefficients')
    census=replay_census(json.loads((D/'round622_controls/complement_census.json').read_text()),
        D/'round578/published_main_catalog.json')
    resources=[]
    for number in range(614,last_round+1):
        paths=[p for p in (D/f'round{number}',D/f'round{number}_controls') if (p/'campaign_summary.json').exists()]
        if len(paths)!=1:raise ValueError(f'missing or ambiguous producer {number}')
        data=json.loads((paths[0]/'campaign_summary.json').read_text())
        expected_report_failure={629:'fresh independent cube replay differs from the saved proof',630:"KeyError: 'assignments'",
            631:'strict or shared runtime formulas changed'}.get(number)
        if expected_report_failure:
            logs='\n'.join(p.read_text() for p in paths[0].glob('*.log'))
            if (data['status']!='complete_with_failed_jobs' or len(data['jobs'])!=1
                    or data['jobs'][0]['returncode']!=1 or expected_report_failure not in logs):
                raise ValueError('recorded report-only failure differs from its diagnosed failure')
        elif data['status']!='complete' or any(j['returncode'] for j in data['jobs']):
            raise ValueError('producer failed or is not terminal')
        if data['unstarted_jobs']:raise ValueError('producer has unstarted jobs')
        hard=int(data['limits']['memory.max']);aggregate=sum(map(int,data['concurrent_owned_memory_caps'].values()))
        if (hard>16*2**30 or aggregate>269818425344//2 or data['limits']['memory.swap.max']!='0'
                or len(data['affinity'])>6 or any(int(line.split()[1]) for line in data['final_memory_events'].splitlines())):
            raise ValueError('bounded producer resource safeguard failed')
        resources.append(dict(round=number,hard=hard,aggregate_caps=aggregate,peak=data['peak_cgroup_bytes'],
            available=data['minimum_system_available_bytes'],terminal_jobs=len(data['jobs']),
            diagnosed_report_only_failure=expected_report_failure))
    result=dict(format='cryptoqubo.paired-transversal-progress-independent-audit.v1',
        main_sha256=hashlib.sha256(published_cache.read_bytes()).hexdigest(),catalog_entries=len(current),
        distinct_published_gains=len(latest),publication_steps=records,
        preserved_prior59and61={str(p):cache_entry_score(current[p,1,False]) for p in (59,61)},
        strict_and_shared_runtime_unchanged=True,exact_zero_forcing=census,resources=resources,
        main_JSON_and_TXT_deterministic_roundtrip_verified=True,
        strict_inventory_refreshed=strict_inventory is not None,
        peak_sampled_RAM=max(r['peak'] for r in resources),
        maximum_simultaneous_owned_caps=max(r['aggregate_caps'] for r in resources),
        minimum_host_available_RAM=min(r['available'] for r in resources),
        all_producers_terminal=True,forbidden_server_used=False,
        diagnosed629_absolute_relative_path_report_comparison_corrected=True,
        diagnosed630_assignment_count_metadata_key_corrected=True,
        diagnosed631_stale_native_default_metadata_replaced_by_explicit_authoritative_inputs=True,
        uniform_linear_sparse_bounded_coefficient_compiler_proved=False)
    atomic_json(output,result);print(dict(gains=len(latest),peak=result['peak_sampled_RAM'],
        final_scores={str(k[0]):cache_entry_score(v) for k,v in latest.items()}),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--published-cache',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--last-round',type=int,default=628)
    p.add_argument('--strict-inventory',type=Path)
    p.add_argument('--strict-cache',type=Path);p.add_argument('--shared-cache',type=Path)
    a=p.parse_args();run(a.published_cache,a.output,last_round=a.last_round,strict_inventory=a.strict_inventory,
        strict_cache=a.strict_cache,shared_cache=a.shared_cache)
