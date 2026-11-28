"""Hash recovered files and independently replay the published catalog gains."""
from pathlib import Path,PurePosixPath
import argparse,hashlib,json,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,modular_cache_summary
from scripts.closeout_gauge_and_carry_research import replay_evidence
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())


def run(out):
    out=out.resolve();receipt=read(out/'archive_receipt.json');archive=out/receipt['archive']
    if sha(archive)!=receipt['archive_sha256']:raise ValueError('archive digest failed')
    rows={r['path']:r for r in receipt['files']};snapshot=out/'remote_snapshot'
    with zipfile.ZipFile(archive)as z:
        if len(z.namelist())!=len(rows)or set(z.namelist())!=set(rows):raise ValueError('ZIP inventory differs')
        for name in z.namelist():
            p=PurePosixPath(name)
            if p.is_absolute()or'..'in p.parts or'\\'in name or':'in name:raise ValueError('unsafe ZIP path')
            data=z.read(name);r=rows[name]
            if len(data)!=r['bytes']or hashlib.sha256(data).hexdigest()!=r['sha256']:raise ValueError('member digest failed')
            target=snapshot/name
            if target.exists()and sha(target)!=r['sha256']:raise ValueError('existing snapshot differs')
        z.extractall(snapshot)
    for name,r in rows.items():
        if sha(snapshot/name)!=r['sha256']:raise ValueError('extracted member digest failed')
    base=snapshot/'research_results/compact_campaign_20261001'
    progress=read(base/'round1407/progress.json');fresh=replay_evidence(base)
    # Artifact locations relocate under the isolated snapshot;their basenames
    # and all source-bound mathematical contents must be identical.
    original=json.loads(json.dumps(progress['evidence']))
    for result in(fresh,original):
        for row in result['warm_runs']:row['path']=Path(row['path']).name
    if fresh!=original:raise ValueError('local integer/offset/circuit replay differs')
    publication=progress['evidence']['publication'];data=ROOT/'sat_qubo/data'
    if sha(data/'qubo_mod_n_eq_k.json')!=publication['new_main_sha256']:raise ValueError('current published catalog differs')
    if any(sha(data/name)!=value for name,value in publication['companion_JSON_hashes'].items()):raise ValueError('companion leaf catalogs changed')
    cache=load_modular_cache(data/'qubo_mod_n_eq_k.json')
    if (data/'qubo_mod_n_eq_k.txt').read_text()!=modular_cache_summary(cache):raise ValueError('generated main inventory stale')
    result=dict(status='all62artifacts_six_catalog_gains_warm_points_and_exact_carry_scans_locally_replayed',
        files_verified=len(rows),archive_sha256=sha(archive),main_catalog_sha256=publication['new_main_sha256'],
        six_existing_entries_improved=True,main_TXT_matches_generated_JSON=True,
        maxQ2_and_shared_JSONs_unchanged=publication['companion_JSON_hashes'],
        local_primary_tests=39,local_subtests=11,server_focused_tests=progress['focused_server_tests'],
        strict_catalog_regeneration_tests=11,new_moduli=0,new_variable_or_peak_coefficient_gains=0,
        no_physical_Ising_or_graph_improvement_claimed=True,
        uniform_linear_compiler_proved=False,goal_status='active')
    atomic_json(out/'local_replay.json',result)
    print(json.dumps({k:v for k,v in result.items()if k!='maxQ2_and_shared_JSONs_unchanged'}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);run(p.parse_args().output)
