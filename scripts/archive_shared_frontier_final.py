"""Archive final shared-frontier data, compatibility tests and carry evidence."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run():
    base=ROOT/'research_results/compact_campaign_20261001'; output=base/'round1418'
    archive=output/'final_shared_frontier.zip'; receipt=output/'final_archive_receipt.json'
    if archive.exists()or receipt.exists():
        raise ValueError('immutable final evidence already exists')
    files=[]
    for n in(1417,1418):
        state=subprocess.check_output(['systemctl','--user','show',f'cryptoqubo-compact-20261027-r{n}.service',
                                        '-p','ActiveState','--value'],text=True).strip()
        if state not in('inactive','failed'):
            raise ValueError('final campaign not terminal')
        d=json.loads((base/f'round{n}/campaign_summary.json').read_bytes())
        if n==1418 and(d['status']!='complete'or any(j['returncode']for j in d['jobs'])):
            raise ValueError('final corrected compatibility checks did not pass')
        files.extend(p for p in(base/f'round{n}').rglob('*')if p.is_file())
        files.append(base/f'round{n}_manifest.json')
    files.extend(ROOT/name for name in(
        'sat_qubo/shared_inverse_leaf.py','sat_qubo/dyadic_valuation_leaf.py',
        'scripts/generate_dyadic_valuation_catalog.py','scripts/probe_shared_Q2_next_carry.py',
        'scripts/archive_shared_frontier_final.py','scripts/regenerate_shared_inverse_leaf_catalog.py',
        'tests/test_shared_coefficient_cap_frontier.py','tests/test_dyadic_valuation_leaf.py',
        'tests/test_shared_catalog_regeneration.py','tests/test_antipodal_witness_neighborhood.py',
        'tests/test_partial_alias_gauges.py','tests/test_lazy_grouped_zero_semantics.py',
        'tests/test_carry_cell_phase_search.py'))
    files.extend(ROOT/'sat_qubo/data'/name for name in(
        'qubo_mod_n_eq_k_shared_decoders.json','qubo_mod_n_eq_k_shared_decoders.txt',
        'qubo_mod_n_eq_k_shared_maxQ2.json','qubo_mod_n_eq_k_shared_maxQ2.txt',
        'qubo_mod_n_eq_k_valuation_recipes.json','qubo_mod_n_eq_k_valuation_recipes.txt'))
    rows=[dict(path=p.resolve().relative_to(ROOT).as_posix(),bytes=p.stat().st_size,
               sha256=hashlib.sha256(p.read_bytes()).hexdigest())for p in sorted(set(files))]
    with zipfile.ZipFile(archive,'x',compression=zipfile.ZIP_DEFLATED)as z:
        for r in rows:
            z.write(ROOT/r['path'],r['path'])
        z.writestr('MANIFEST.json',json.dumps(dict(files=rows),indent=2))
    data=dict(archive=archive.name,files=len(rows),bytes=archive.stat().st_size,
              sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
              corrected_final_round_complete=True,earlier_missing_test_deployment_log_preserved=True)
    atomic_json(receipt,data);print(json.dumps(data),flush=True)


if __name__=='__main__':
    run()
