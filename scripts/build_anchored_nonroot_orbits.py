"""Reduce the verified full six-coordinate facet bank modulo free-input order."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.anchored_relation_cells import canonical_anchored_cell
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def run(cache,technology,output):
    started=time.monotonic();meta=json.loads(technology.read_text());digest=hashlib.sha256(cache.read_bytes()).hexdigest()
    if output.exists()or digest!=meta['full_cache_sha256']:raise ValueError('fresh verified full-facet cache required')
    with np.load(cache,allow_pickle=False)as f:Q=f['coefficients'];families=f['families']
    allowed={v['family']for v in meta['entries']if v['proved_outside_adjacent_root_sum_cone']};orbits={};incidences=0
    for index in np.flatnonzero(np.isin(families,list(allowed))&(Q[:,-1]>0)):
        q=tuple(map(int,Q[index]))
        for anchor in range(6):
            if q[anchor]+q[-1]:continue
            key,order=canonical_anchored_cell(q,anchor);incidences+=1
            if key not in orbits:orbits[key]=dict(coefficients=list(key),anchor_slot=0,family=int(families[index]),source_facet_index=int(index),
                source_anchor=anchor,source_to_canonical_permutation=list(order),ordered_facet_anchor_incidence_count=0)
            orbits[key]['ordered_facet_anchor_incidence_count']+=1
    entries=sorted(orbits.values(),key=lambda v:(max(map(abs,v['coefficients'])),sum(x!=0 for x in v['coefficients']),v['family'],v['coefficients']))
    cube=features(np.arange(64,dtype=np.uint64),6)[1].astype(np.int64)
    for entry in entries:
        q=np.asarray(entry['coefficients'],dtype=np.int64)
        if np.min(cube@q)<0 or q[-1]<=0 or q[0]+q[-1]!=0:raise ValueError('canonical technology cell fails exact anchored full-cube audit')
    report=dict(format='cryptoqubo.anchored-nonroot-six-cell-orbits.v1',status='all_selected_published_nonroot_facet_anchor_incidences_accounted',
                full_cache_sha256=digest,technology_sha256=hashlib.sha256(technology.read_bytes()).hexdigest(),families=sorted(allowed),
                ordered_facet_anchor_incidences=incidences,canonical_anchored_orbits=len(entries),entries=entries,
                equivalence='Permutation of five non-anchor coordinates only;all literal switches/origins already present in the source116764-cell cache.',
                embedding_search_NOT_performed=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report['status'],'incidences',incidences,'orbits',len(entries),'seconds',report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,default=Path('compiler/data/six_coordinate_facets.npz'))
    p.add_argument('--technology',type=Path,default=Path('compiler/data/six_coordinate_relation_cells.json'));p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.cache,a.technology,a.output)
