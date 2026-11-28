"""Hash every recovered artifact and replay exact certificates locally."""
from pathlib import Path,PurePosixPath
from xml.etree import ElementTree
import argparse,hashlib,json,sys,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.count_face_quotient import verify_certificate,certify_free_orbit_validity
from scripts.audit_square_decoder_boundaries import run as square_audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def read(path):return json.loads(path.read_bytes())


def run(out):
    out=out.resolve();receipt=read(out/'archive_receipt.json');archive=out/receipt['archive']
    if sha(archive)!=receipt['archive_sha256']:raise ValueError('archive checksum failed')
    destination=out/'remote_snapshot';destination.mkdir(exist_ok=True)
    inventory={row['path']:row for row in receipt['files']}
    with zipfile.ZipFile(archive)as z:
        if len(z.namelist())!=len(inventory)or set(z.namelist())!=set(inventory):
            raise ValueError('ZIP inventory differs from exact receipt')
        # Check *all* paths/data before extracting any archive member.
        for name in z.namelist():
            parts=PurePosixPath(name)
            if parts.is_absolute()or'..'in parts.parts or'\\'in name or':'in name:
                raise ValueError('unsafe ZIP path')
            blob=z.read(name);row=inventory[name]
            if len(blob)!=row['bytes']or hashlib.sha256(blob).hexdigest()!=row['sha256']:
                raise ValueError('member checksum failed')
            target=destination/name
            target.resolve().relative_to(destination)
            if target.exists()and sha(target)!=row['sha256']:
                raise ValueError('existing snapshot member differs;will not overwrite')
        z.extractall(destination)
    for name,row in inventory.items():
        if sha(destination/name)!=row['sha256']:raise ValueError('extracted member checksum failed')
    base=destination/'research_results/compact_campaign_20261001'
    progress=read(base/'round1384_1392_progress.json')
    if sha(base/'round1384_1392_progress.json')!=receipt['progress_sha256']:
        raise ValueError('progress digest differs')
    counts=[]
    for row in progress['retained_state_count_family_exact_boundaries']:
        p=destination/row['path'];d=read(p)
        if sha(p)!=row['sha256']or sha(destination/d['source'])!=d['source_sha256']:
            raise ValueError('count proof/source binding changed')
        verdict=verify_certificate(d['exact_certificate'],d['decoder'],d['prefix_bits'],
            d['source_selected_zero_words'],d['maximum_count'])
        if verdict!=d['independent_scalar_replay']:raise ValueError('count integer moment replay differs')
        counts.append(dict(axis=row['retained_axis'],verdict=verdict,
            free_modes=certify_free_orbit_validity(d['decoder'],d['prefix_bits']+d['maximum_count'].bit_length())))
    square_path=out/'local_square_audit.json'
    if not square_path.exists():
        square_audit(base/'round1367/catalog_after_metric_prime_gains.json',base,square_path)
    audit=read(square_path)
    if audit['reports']!=progress['independent_square_audit']['reports']:
        raise ValueError('local independent source-cube/convolution replay differs')
    suites=list(ElementTree.parse(base/'round1390/regression.xml').getroot().iter('testsuite'))
    if any(int(s.attrib.get(k,0))for s in suites for k in('failures','errors','skipped')):
        raise ValueError('archived licensed regression failed')
    expected={'qubo_mod_n_eq_k.json':progress['main_catalog_sha256'],
        'qubo_mod_n_eq_k_maxQ2.json':'1b2dd637174143bea68fa736da8696f2d9a4fbc656bef25232c9b4bd92e2a792',
        'qubo_mod_n_eq_k_shared_decoders.json':'c17e8bdca1f0f839ade94344eef9c77c7b6f8b566dff5efc8b46400c5483387f'}
    actual={name:sha(ROOT/'sat_qubo/data'/name)for name in expected}
    if actual!=expected:raise ValueError('production catalog changed unexpectedly')
    result=dict(status='all90recovered_artifacts_and_exact_boundaries_locally_replayed',
        archive_sha256=sha(archive),files_verified=len(inventory),exact_count_certificates=counts,
        independently_convolved_square_certificates=sum(r['exact_polynomial_certificates']for r in audit['reports']),
        independent_source_cube_assignments=sum(audit['source_full_cube_assignments'].values()),
        licensed_server_regression_tests=sum(int(s.attrib['tests'])for s in suites),
        production_catalogs_unchanged=actual,new_modular_QUBO_entries=0,
        uniform_linear_compiler_proved=False,goal_status='active',
        implementation_sha256=sha(Path(__file__)))
    atomic_json(out/'local_replay.json',result)
    print(json.dumps({k:v for k,v in result.items()if k not in('exact_count_certificates','production_catalogs_unchanged')}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output)
