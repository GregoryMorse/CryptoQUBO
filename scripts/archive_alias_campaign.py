"""Archive terminal alias campaigns; retain the original reporting failures."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys
import zipfile
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run():
    base = ROOT / 'research_results/compact_campaign_20261001'
    output = base / 'round1416'; output.mkdir(exist_ok=True)
    archive = output / 'evidence1412_1415.zip'; receipt = output / 'archive_receipt.json'
    if archive.exists() or receipt.exists():
        raise ValueError('immutable archive already exists')
    files = []
    for n in range(1412, 1416):
        state = subprocess.check_output(['systemctl', '--user', 'show',
            f'cryptoqubo-compact-20261027-r{n}.service', '-p', 'ActiveState', '--value'], text=True).strip()
        if state not in ('inactive', 'failed'):
            raise ValueError('campaign is not terminal')
        summary = json.loads((base / f'round{n}/campaign_summary.json').read_bytes())
        if n != 1412 and (summary['status'] != 'complete' or any(j['returncode'] for j in summary['jobs'])):
            raise ValueError('positive campaign did not finish successfully')
        files.extend(p for p in (base / f'round{n}').rglob('*') if p.is_file())
        files.append(base / f'round{n}_manifest.json')
    files.extend(ROOT / name for name in (
        'compiler/antipodal_witness_neighborhood.py', 'compiler/partial_alias_gauges.py',
        'scripts/probe_prime_witness_neighborhoods.py', 'scripts/probe_partial_shared_aliases.py',
        'scripts/audit_partial_alias_candidate.py', 'scripts/probe_alias_copy_interfaces.py',
        'scripts/archive_alias_campaign.py', 'tests/test_antipodal_witness_neighborhood.py',
        'tests/test_partial_alias_gauges.py', 'sat_qubo/shared_inverse_leaf.py', 'sat_qubo/modular_cache.py',
        'scripts/run_bounded_research_campaign.py', 'scripts/research_server_preflight.py',
        'research_results/compact_campaign_20261001/round1413_strict_source.json',
        'research_results/compact_campaign_20261001/round1403/catalog_after_literal_gauges.json'))
    records = [dict(path=p.resolve().relative_to(ROOT).as_posix(), bytes=p.stat().st_size,
                    sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(set(files))]
    with zipfile.ZipFile(archive, 'x', compression=zipfile.ZIP_DEFLATED) as z:
        for r in records:
            z.write(ROOT / r['path'], r['path'])
        z.writestr('MANIFEST.json', json.dumps(dict(files=records), indent=2))
    report = dict(archive=archive.name, bytes=archive.stat().st_size,
                  sha256=hashlib.sha256(archive.read_bytes()).hexdigest(), files=len(records),
                  all_campaigns_terminal=True, positive_rounds1413_1415_successful=True,
                  round1412_failed_final_JSON_reporting_preserved=True,
                  source_files_are_final_repaired_versions=True)
    atomic_json(receipt, report); print(json.dumps(report), flush=True)


if __name__ == '__main__':
    run()
