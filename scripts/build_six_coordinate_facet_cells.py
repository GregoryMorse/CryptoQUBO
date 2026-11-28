"""Expand published small facet orbits and independently cube-check them."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.small_cut_facets import cut_orbit,cut_to_quadratic
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def run(source,output):
    started=time.monotonic();data=json.loads(source.read_text());catalog={};counts=[]
    for representative in data['representatives']:
        orbit=cut_orbit(representative['coefficients'],representative['rhs'],7)
        for vector in orbit:
            q=cut_to_quadratic(vector[:-1],vector[-1],7)
            if q in catalog:raise ValueError('published orbit representatives overlap')
            catalog[q]=representative['class']
        counts.append(dict(family=representative['class'],size=len(orbit)))
    if len(catalog)!=data['published_total_facets']:raise ValueError('orbit expansion does not match published count')
    items=sorted(catalog.items());Q=np.asarray([q for q,_ in items],dtype=np.int16);families=np.asarray([i for _,i in items],dtype=np.uint8)
    _,F=features(range(64),6);F=F.astype(np.int64);zero_masks=np.zeros(len(items),dtype=np.uint64);hist={}
    for start in range(0,len(items),1024):
        stop=min(start+1024,len(items));energies=F@Q[start:stop].astype(np.int64).T
        if np.min(energies)<0 or np.any(np.min(energies,axis=0)!=0):raise ValueError('invalid/non-tight global quadratic cell')
        for row in range(64):zero_masks[start:stop]|=(energies[row]==0).astype(np.uint64)<<np.uint64(row)
    for mask in zero_masks:
        count=int(mask).bit_count();hist[count]=hist.get(count,0)+1
    output.parent.mkdir(parents=True,exist_ok=True);np.savez_compressed(output,coefficients=Q,zero_masks=zero_masks,families=families)
    report=dict(format='cryptoqubo.six-coordinate-published-facet-cells.v1',status='all_emitted_cells_verified_on_full_Boolean_cube',
        source=data['source'],source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        artifact_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),cells=len(items),published_orbit_sizes=counts,
        full_cube_assignments_checked=64*len(items),coefficient_order='linear6,pairs15,constant',
        maximum_primitive_coefficient=int(np.max(np.abs(Q))),zero_set_size_histogram=hist,
        arity=6,completeness_attributed_to_published_SMAPO_enumeration_not_independently_proved=True,
        arbitrary_integer_affine_substitution_NOT_authorized=True,public_modular_catalog_mutated=False,seconds=time.monotonic()-started)
    atomic_json(output.with_suffix('.json'),report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,default=Path('compiler/data/smapo_cut7_orbit_representatives.json'))
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.output)
