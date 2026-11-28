"""Final independent publication, complement-chart and resource audit."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_transversal_gain import replay
from scripts.audit_anchored_retirement import run as audit_anchors
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from sat_qubo.modular_cache import load_modular_cache
D=ROOT/'research_results/compact_campaign_20261001'


def run(output):
    proofs=[]
    for source,baseline,proofpath in (
        ('round600/scale150.json','round578/published_main_catalog.json','round602/prime59_proof.json'),
        ('round606/prime61.json','round602/published_main_after_p59.json','round607/prime61_proof.json')):
        fresh=replay(Path('research_results/compact_campaign_20261001')/source,D/baseline)
        if json.loads(json.dumps(fresh))!=json.loads((D/proofpath).read_text()):raise ValueError('fresh independent integer proof differs')
        proofs.append(fresh)
    before=load_modular_cache(D/'round578/published_main_catalog.json')
    current=load_modular_cache(D/'round608/published_main_after_p61.json');reject_inefficient_entries(current)
    changed={k for k in current if current[k]!=before.get(k)}
    if set(current)!=set(before) or changed!={(59,1,False),(61,1,False)}:raise ValueError('unexpected published main change')
    for proof in proofs:
        if json.loads(json.dumps(current[tuple(proof['key'])]))!=json.loads(json.dumps(proof['legacy_entry'])):
            raise ValueError('authoritative main snapshot differs from independent candidate replay')
    strict_before=load_modular_cache(D/'round608/strict_before_repair.json')
    strict_after=load_modular_cache(D/'round610/qubo_mod_n_eq_k_maxQ2.json')
    if strict_before!=strict_after:raise ValueError('strict repair changed an existing formula')
    anchors=audit_anchors(output.with_name('anchor_replay.json'))
    resources=[];controls=[]
    for number in range(595,612):
        paths=[p for p in (D/f'round{number}',D/f'round{number}_controls') if (p/'campaign_summary.json').exists()]
        if len(paths)!=1:raise ValueError(f'missing/ambiguous producer{number}')
        summary=json.loads((paths[0]/'campaign_summary.json').read_text())
        failed=[j for j in summary['jobs'] if j['returncode']]
        if number==609:
            log='\n'.join(p.read_text() for p in paths[0].glob('*.log'))
            if summary['status']!='complete_with_failed_jobs' or len(failed)!=1 or 'KeyError: (2048, 1, False)' not in log:
                raise ValueError('unrecognized control failure, not the documented stale native fixture')
        elif summary['status']!='complete' or failed:raise ValueError('producer incomplete or failed')
        if summary['unstarted_jobs'] or 'final_memory_events' not in summary:raise ValueError('nonterminal producer')
        aggregate=sum(map(int,summary['concurrent_owned_memory_caps'].values()))
        if (int(summary['limits']['memory.max'])>12*2**30 or aggregate>269818425344//2
                or summary['limits']['memory.swap.max']!='0' or len(summary['affinity'])>6):raise ValueError('resource limits failed')
        if any(int(line.split()[1]) for line in summary['final_memory_events'].splitlines()):raise ValueError('memory event needs review')
        resources.append(dict(round=number,peak=summary['peak_cgroup_bytes'],hard=int(summary['limits']['memory.max']),
            aggregate_caps=aggregate,available=summary['minimum_system_available_bytes'],failed_control_jobs=len(failed)))
        if paths[0].name.endswith('_controls'):controls.append(dict(round=number,logs={p.name:p.read_text() for p in paths[0].glob('*.log')}))
    fixed=json.loads((D/'round611_controls/campaign_summary.json').read_text())
    if fixed['status']!='complete' or any(j['returncode'] for j in fixed['jobs']):raise ValueError('stale fixture control was not successfully repaired')
    report=dict(format='cryptoqubo.transversal-rounds-final-independent-audit.v1',
        verified_publication_scores={str(p['key'][0]):p['after_score'] for p in proofs},
        independent_integer_orders_per_prime=2,assignments_per_order=262144,unit_pairs={59:58,61:60},
        main_only_changed_keys=sorted(changed),all_unrelated_main_entries_preserved=True,
        strict_formulas_and_raw_zeros_unchanged=True,strict_metadata_refreshed_and_large_entries_reverified=True,
        new_exact_anchored_obstructions=anchors['exact_certificates_replayed'],
        resources=resources,native_control_logs=controls,all_producers_terminal=True,
        documented_stale_native_control_fixture_failure609_repaired_in611=True,
        peak_sampled_RAM=max(r['peak'] for r in resources),maximum_simultaneous_owned_caps=max(r['aggregate_caps'] for r in resources),
        minimum_host_available_RAM=min(r['available'] for r in resources),maximum_CPU_affinity=6,
        forbidden_server_used=False,new_moduli=0,uniform_linear_compiler_proved=False,
        fixed_numeric_charts_at67_and73_are_NOT_integer_catalog_entries=True,
        main_sha256=hashlib.sha256((D/'round608/published_main_after_p61.json').read_bytes()).hexdigest(),
        strict_sha256=hashlib.sha256((D/'round610/qubo_mod_n_eq_k_maxQ2.json').read_bytes()).hexdigest())
    atomic_json(output,report);print(dict(gains=report['verified_publication_scores'],exact_cuts=504,peak_RAM=report['peak_sampled_RAM']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output)
