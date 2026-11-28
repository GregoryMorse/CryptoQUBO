"""Archive already verified records;preserve the failed path-conversion stub."""
from pathlib import Path
import argparse,json,os,sys,tarfile,zipfile
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def relative_archive_name(path,root):
    return path.resolve().relative_to(root.resolve()).as_posix()


def run(base,output):
    base=base.resolve();output=output.resolve();output.mkdir(exist_ok=True)
    progress=base/'round1155_1193_progress.json';report=json.loads(progress.read_text())
    if report['production_catalog_improvements']or report['uniform_linear_sparse_maxQ2_compiler_proved']:
        raise ValueError('archive scope unexpectedly changed')
    old_summary=json.loads((base/'round1194/campaign_summary.json').read_text())
    if old_summary['jobs'][0]['returncode']!=1:raise ValueError('expected observed archive-path failure')
    sources=output/'collective_relation_sources.zip';compact=output/'reports1155_1193.zip';archive=base/'evidence1155_1193_v2.tar.gz'
    if any(p.exists()for p in(sources,compact,archive)):raise ValueError('immutable archive already exists')
    with zipfile.ZipFile(sources,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for folder in('scripts','compiler','sat_qubo','tests'):
            for p in sorted((ROOT/folder).glob('*.py')):z.write(p,relative_archive_name(p,ROOT))
        for p in(ROOT/'compiler/data/six_coordinate_facets.npz',ROOT/'compiler/data/six_coordinate_relation_cells.json'):
            z.write(p,relative_archive_name(p,ROOT))
    paths=[base/f'round{n}'for n in range(1155,1195)if(base/f'round{n}').exists()]
    paths += [p for n in range(1155,1196)if(p:=base/f'round{n}_manifest.json').exists()]
    paths += [progress,base/'round1192_regression.xml',base/'round1057/triangle88.npz',base/'round975/roots.json',base/'round1153/native.json',base/'round1147/kernel.json']
    files=sorted({f for p in paths for f in([p]if p.is_file()else p.rglob('*'))if f.is_file()})
    with zipfile.ZipFile(compact,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=1)as z:
        for p in files:
            if p.suffix in('.json','.log','.xml','.npz'):z.write(p,relative_archive_name(p,ROOT))
    total=sum(p.stat().st_size for p in files)
    if os.statvfs(base).f_bavail*os.statvfs(base).f_frsize<total+(1<<30):raise ValueError('insufficient archive disk headroom')
    with tarfile.open(archive,'w:gz',compresslevel=1)as tar:
        for p in paths:tar.add(p,arcname=relative_archive_name(p,ROOT))
        for p in(sources,compact):tar.add(p,arcname=relative_archive_name(p,ROOT))
    receipt=dict(evidence_archive=archive.name,evidence_sha256=file_sha256(archive),evidence_bytes=archive.stat().st_size,
        source_bundle_sha256=file_sha256(sources),source_bundle_bytes=sources.stat().st_size,
        compact_reports_sha256=file_sha256(compact),compact_reports_bytes=compact.stat().st_size,
        progress_sha256=file_sha256(progress),originals_and_failed_42_byte_archive_stub_preserved=True,
        path_conversion_failure_repaired_without_rerunning_research=True)
    atomic_json(output/'archive_receipt.json',receipt);print(receipt,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('base','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.base,a.output)
