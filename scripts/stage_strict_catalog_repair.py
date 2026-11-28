"""Reverify a strict-catalog regeneration in research output before replacing it."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.generate_qubo_mod_maxq2_cache import generate,DEFAULT_OUTPUT,production_prime_power_frontier,render_text,_atomic_write
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE


def refresh_strict_inventory():
    """Refresh current production maxQ values without changing strict formulas."""
    payload=json.loads(DEFAULT_OUTPUT.read_text());entries=load_modular_cache(DEFAULT_OUTPUT)
    frontier=production_prime_power_frontier()
    if payload['coverage_ledger']['production_prime_power_k1_relations']!=sorted(frontier):
        raise ValueError('strict coverage metadata needs full regeneration for changed production moduli')
    provenance={(r['modulus'],1,False):r['source'] for r in payload['entries']}
    _atomic_write(DEFAULT_OUTPUT.with_suffix('.txt'),render_text(entries,provenance,frontier))


def run(main,reference,output,report):
    before=load_modular_cache(reference)
    payload=generate(output,active_cache=main,provenance_reference=reference)
    after=load_modular_cache(output)
    if after!=before:raise ValueError('staged regeneration changed a strict formula; explicit review required')
    changed=set(payload['coverage_ledger']['production_prime_power_k1_relations'])-set(json.loads(reference.read_text())['coverage_ledger']['production_prime_power_k1_relations'])
    result=dict(format='cryptoqubo.strict-regenerator-repair.v1',all_existing_entries_independently_reverified=True,
        all_strict_formulas_and_raw_zeros_unchanged=True,strict_entries=len(after),
        metadata_new_production_moduli=sorted(changed),
        retained1024_variables=sum(after[1024,1,False][:2]),retained2048_variables=sum(after[2048,1,False][:2]),
        before_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),after_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        main_snapshot_sha256=hashlib.sha256(main.read_bytes()).hexdigest(),
        source='explicit registered counted source/core/high-orbit/COPY/offset replay, not trusted proof flags',
        public_catalog_mutated=False)
    atomic_json(report,result);print(result,flush=True);return result


def publish(staged,report,archive,promotion):
    proof=json.loads(report.read_text());main_sha=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest()
    if (proof['main_snapshot_sha256']!=main_sha or proof['before_sha256']!=hashlib.sha256(DEFAULT_OUTPUT.read_bytes()).hexdigest()
            or proof['after_sha256']!=hashlib.sha256(staged.read_bytes()).hexdigest()):
        raise ValueError('current catalogs or staged proof changed after independent native verification')
    before=load_modular_cache(DEFAULT_OUTPUT);after=load_modular_cache(staged)
    if before!=after:raise ValueError('metadata refresh would change a strict formula or raw-zero list')
    payload=json.loads(staged.read_text());frontier=production_prime_power_frontier()
    if payload['coverage_ledger']['production_prime_power_k1_relations']!=sorted(frontier):raise ValueError('staged production coverage is stale')
    provenance={(r['modulus'],1,False):r['source'] for r in payload['entries']}
    expected=render_text(after,provenance,frontier).encode('utf-8')
    if staged.with_suffix('.txt').read_bytes()!=expected:raise ValueError('staged TXT disagrees with regenerated current inventory')
    archive.mkdir(parents=True,exist_ok=True)
    for target in (DEFAULT_OUTPUT,DEFAULT_OUTPUT.with_suffix('.txt')):
        backup=archive/target.name
        if backup.exists() and backup.read_bytes()!=target.read_bytes():raise ValueError('different archive snapshot already exists')
        backup.write_bytes(target.read_bytes())
    DEFAULT_OUTPUT.write_bytes(staged.read_bytes());DEFAULT_OUTPUT.with_suffix('.txt').write_bytes(expected)
    result=dict(proof,public_catalog_mutated=True,all_strict_formulas_and_raw_zeros_unchanged=True,
        refreshed_metadata_and_inventory_only=True,main_catalog_unchanged=hashlib.sha256(DEFAULT_MODULAR_CACHE.read_bytes()).hexdigest()==main_sha)
    atomic_json(promotion,result);print(dict(strict_entries=len(after),logical_changes=0,metadata_refreshed=True),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--main',type=Path);p.add_argument('--reference',type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--report',type=Path,required=True)
    p.add_argument('--publish',action='store_true');p.add_argument('--archive',type=Path);p.add_argument('--promotion',type=Path)
    a=p.parse_args()
    if a.publish:
        if not a.archive or not a.promotion:p.error('publication needs explicit archive and promotion report paths')
        publish(a.output,a.report,a.archive,a.promotion)
    else:
        if not a.main or not a.reference:p.error('staging needs main and reference snapshots')
        run(a.main,a.reference,a.output,a.report)
