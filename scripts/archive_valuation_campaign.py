"""Content-addressed archive of terminal rounds1408..1410 and their sources."""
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
    output = base / 'round1411'
    output.mkdir(exist_ok=True)
    archive = output / 'evidence1408_1410.zip'
    receipt = output / 'archive_receipt.json'
    if archive.exists() or receipt.exists():
        raise ValueError('immutable evidence output already exists')
    files = []
    for n in (1408, 1409, 1410):
        status = subprocess.check_output(['systemctl', '--user', 'show',
            f'cryptoqubo-compact-20261027-r{n}.service', '-p', 'ActiveState', '--value'], text=True).strip()
        if status not in ('inactive', 'failed'):
            raise ValueError('research unit is not terminal')
        summary = json.loads((base / f'round{n}/campaign_summary.json').read_bytes())
        if summary['status'] != 'complete' or any(j['returncode'] for j in summary['jobs']):
            raise ValueError('campaign has an incomplete or failed job')
        files.extend(p for p in (base / f'round{n}').rglob('*') if p.is_file())
        files.append(base / f'round{n}_manifest.json')
    files.extend(ROOT / p for p in (
        'sat_qubo/dyadic_valuation_leaf.py', 'sat_qubo/shared_inverse_leaf.py',
        'sat_qubo/modular_cache.py', 'sat_qubo/modular_qubo.py',
        'scripts/probe_warm_prime_existential_polish.py', 'scripts/exactify_fixed_modular_candidate.py',
        'scripts/generate_dyadic_valuation_catalog.py', 'scripts/replay_valuation_catalog.py',
        'scripts/polish_streaming_fixed_leaf.py', 'scripts/verify_affine_streaming_leaf.py',
        'scripts/run_bounded_research_campaign.py', 'scripts/research_server_preflight.py',
        'scripts/archive_valuation_campaign.py', 'tests/test_dyadic_valuation_leaf.py',
        'tests/test_lazy_grouped_zero_semantics.py', 'tests/test_carry_cell_phase_search.py',
        'research_results/compact_campaign_20261001/round1409_shared_source.json',
        'research_results/compact_campaign_20261001/round1403/catalog_after_literal_gauges.json'))
    records = []
    for path in sorted(set(files)):
        name = path.resolve().relative_to(ROOT).as_posix()
        raw = path.read_bytes()
        records.append(dict(path=name, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
    with zipfile.ZipFile(archive, 'x', compression=zipfile.ZIP_DEFLATED) as z:
        for item in records:
            z.write(ROOT / item['path'], item['path'])
        z.writestr('MANIFEST.json', json.dumps(dict(format='cryptoqubo.evidence-files.v1', files=records), indent=2))
    report = dict(archive=archive.name, bytes=archive.stat().st_size,
                  sha256=hashlib.sha256(archive.read_bytes()).hexdigest(), files=len(records),
                  all_three_campaigns_terminal_and_successful=True,
                  license_files_never_included=True)
    atomic_json(receipt, report)
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    run()
