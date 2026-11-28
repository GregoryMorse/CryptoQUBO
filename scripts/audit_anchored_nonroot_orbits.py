"""Independently account for every source facet/anchor via full5!orbits.

This audit does not reuse the producer's unary-group canonicalization.
It proves completeness relative to the literal saved facet bank,not the
published enumeration theorem itself or a uniform arithmetic construction.
"""
from pathlib import Path
from itertools import combinations,permutations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def transform(q,order):
    pairs={ij:6+k for k,ij in enumerate(combinations(range(6),2))}
    return(*(q[i]for i in order),*(q[pairs[tuple(sorted((order[i],order[j])))]]for i,j in combinations(range(6),2)),q[-1])


def run(cache,technology,orbits,output):
    started=time.monotonic();saved=json.loads(orbits.read_text());meta=json.loads(technology.read_text())
    if(saved['full_cache_sha256']!=hashlib.sha256(cache.read_bytes()).hexdigest()or saved['technology_sha256']!=hashlib.sha256(technology.read_bytes()).hexdigest()
            or saved['full_cache_sha256']!=meta['full_cache_sha256']):raise ValueError('facet-bank proof source differs')
    with np.load(cache,allow_pickle=False)as f:Q=f['coefficients'];families=f['families']
    allowed={v['family']for v in meta['entries']if v['proved_outside_adjacent_root_sum_cone']};lookup={};counts=[0]*len(saved['entries'])
    for index,entry in enumerate(saved['entries']):
        q=tuple(entry['coefficients']);source=tuple(map(int,Q[entry['source_facet_index']]))
        if(transform(source,entry['source_to_canonical_permutation'])!=q or entry['source_to_canonical_permutation'][0]!=entry['source_anchor']
                or int(families[entry['source_facet_index']])!=entry['family']or entry['family']not in allowed):raise ValueError('orbit representative source permutation differs')
        images=[transform(q,(0,*order))for order in permutations(range(1,6))]
        if min(images)!=q or q[-1]<=0 or q[0]+q[-1]:raise ValueError('anchored orbit is not canonical/eligible')
        for image in images:
            if image in lookup and lookup[image]!=index:raise ValueError('two claimed canonical orbits overlap')
            lookup[image]=index
        for word in range(64):
            bits=[word>>i&1 for i in range(6)];energy=q[-1]+sum(a*b for a,b in zip(q,bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
            if energy<0:raise ValueError('literal orbit representative is not globally nonnegative')
    total=0
    for index in np.flatnonzero(np.isin(families,list(allowed))&(Q[:,-1]>0)):
        q=tuple(map(int,Q[index]))
        for anchor in range(6):
            if q[anchor]+q[-1]:continue
            image=transform(q,(anchor,*[i for i in range(6)if i!=anchor]));where=lookup.get(image)
            if where is None:raise ValueError('eligible source facet/anchor missing from saved quotient')
            counts[where]+=1;total+=1
    if total!=saved['ordered_facet_anchor_incidences']or counts!=[e['ordered_facet_anchor_incidence_count']for e in saved['entries']]:raise ValueError('full orbit accounting differs')
    report=dict(status='full_saved_nonroot_facet_anchor_quotient_independently_verified',orbit_catalog_sha256=hashlib.sha256(orbits.read_bytes()).hexdigest(),
                all_source_ordered_facet_anchor_incidences=total,distinct_anchored_orbits=len(counts),families=sorted(allowed),
                complete_relative_to_literal_source_bank=True,global_facet_completeness_theorem_NOT_independently_proved=True,
                embedding_feasibility_NOT_proved=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,default=Path('compiler/data/six_coordinate_facets.npz'))
    p.add_argument('--technology',type=Path,default=Path('compiler/data/six_coordinate_relation_cells.json'));p.add_argument('--orbits',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.cache,a.technology,a.orbits,a.output)
