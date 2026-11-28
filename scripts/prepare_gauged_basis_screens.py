"""Prepare finite LP-first screens for product-gauged decoder geometries."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,manifest):
    data=json.loads(source.read_text())
    if (data['format']!='cryptoqubo.common-half-root-basis-census.v1'or not data['all_matching_geometries_materialized']
            or len(data['cases'])>2000):raise ValueError('bounded complete gauge-improved census required')
    output=manifest.parent/manifest.stem.removesuffix('_manifest');jobs=[]
    for i,r in enumerate(data['cases']):
        jobs.append(dict(name=f'gauged_basis_case{i}',threads=1,args=[
            'scripts/probe_reduced_phase_one_rechart.py','--source',source.as_posix(),'--case-index',str(i),
            '--seconds','35','--full-cube','--numeric-only','--coefficient-screen','2','--lp-method','1',
            '--output',(output/f'case{i}.json').as_posix()]))
    result=dict(output_directory=output.as_posix(),jobs=jobs,source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        numeric_floor_is_NOT_exact_infeasibility=True,public_catalog_mutated=False)
    atomic_json(manifest,result);print(dict(jobs=len(jobs)),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--manifest',type=Path,required=True);a=p.parse_args();run(a.source,a.manifest)
