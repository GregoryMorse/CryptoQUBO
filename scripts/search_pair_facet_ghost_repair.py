"""Pair existing-port relation cells using exact semantic bitmask joins.

Every compatible facet separately retains some correct base-zero witness in
each unit fiber. A pair must retain the SAME witness per fiber and jointly
exclude all wrong base zeros. This is NOT two independent feasibility tests.
All arithmetic-valid base zeros, not just the original source zeros, are used.
"""
from pathlib import Path
from itertools import combinations
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.existential_literal_restriction import admissible_literals,restrict_literal
from compiler.partial_alias_gauges import best_capped_gauge
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,verify_shared_leaf,metrics,inverse_leaf_fingerprint,shared_leaf_rank
from scripts.probe_popcount_cell_decomposition import enumerate_cells
from scripts.repair_midpoint_ghosts_with_any_cell import projected_masks,embed
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def run(modulus,base_arity,output,seconds=60,maximum_profiles=512):
    if output.exists()or modulus not in(81,243):raise ValueError('fresh bounded81/243 pair repair required')
    began=time.monotonic();deadline=began+seconds;source=compile_shared_inverse_leaf(modulus);n=source['variables']
    bits,F=features(range(1<<n),n);F=F.astype(np.int64)
    base=enumerate_cells(bits,np.asarray(source['verification']['all_zero_words']),sizes=tuple([2,*range(3,base_arity+1,2)]))
    q0=sum((np.asarray(c['coefficients'],dtype=np.int64)for c in base),np.zeros(F.shape[1],dtype=np.int64));energy=F@q0
    if np.any(energy<0):raise ValueError('negative primitive base')
    x=(source['left_offset']+bits.astype(np.int64)@np.asarray(source['left_weights']))%modulus
    y=(source['right_offset']+bits.astype(np.int64)@np.asarray(source['right_weights']))%modulus
    valid=x*y%modulus==1;care=np.flatnonzero((energy==0)&valid).astype(np.uint64)
    ghost=np.flatnonzero((energy==0)&~valid).astype(np.uint64)
    if not len(ghost):raise ValueError('residual ghosts required')
    groups=[np.flatnonzero(x[care.astype(int)]==a)for a in range(modulus)if a%3]
    if any(not len(g)for g in groups):raise ValueError('base omitted an arithmetic fiber')
    groupbits=[sum(1<<int(j)for j in g)for g in groups];allghost=(1<<len(ghost))-1
    catalog=FiniteRelationCellCatalog();profiles=[];seen=set();records=[];best=None;hits=[];covered=0;complete=True
    def accept(selected):
        nonlocal best
        for cell in selected:
            _,small=features(range(1<<cell['arity']),cell['arity'])
            if np.any(small.astype(np.int64)@np.asarray(cell['coefficients'])<0):raise ValueError('invalid facet primitive')
        q=q0+sum((embed(c['coefficients'],c['ports'],n)for c in selected),np.zeros(F.shape[1],dtype=np.int64))
        candidate=dict(source,coefficients=list(map(int,q)))
        if 'aliases'in candidate:candidate['decoder_source_aliases']=candidate.pop('aliases')
        candidate.update(source_polynomial_restriction_claimed=False,
            coefficient_source_fingerprint=inverse_leaf_fingerprint(source),
            construction_type='positive_midpoint_base_plus_joint_ANY_facet_pair')
        candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
        hit=dict(cells=selected,candidate=candidate);hits.append(hit)
        if best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
        for _ in range(2):
            children=[]
            for literal in admissible_literals(candidate,candidate['verification'])[:4]:
                child=restrict_literal(candidate,literal)
                if child['auxiliary_bits']:continue
                child['verification']=verify_shared_leaf(child)
                gauged=best_capped_gauge(child,cap=64)['candidate']
                if gauged is not None:child=gauged;child['verification']=verify_shared_leaf(child)
                child['metrics']=metrics(child);children.append(child)
            if not children:break
            candidate=min(children,key=shared_leaf_rank);hit.setdefault('retired_children',[]).append(candidate)
            if shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
    for arity in range(3,7):
        Q,Z=catalog.cells(arity);record=dict(arity=arity,windows=0,legal_facets=0,new_profiles=0);records.append(record)
        for ports in combinations(range(n),arity):
            if time.monotonic()>=deadline or len(profiles)>=maximum_profiles or len(hits)>=16:complete=False;break
            record['windows']+=1;codes=projected_masks(care,ports);gc=projected_masks(ghost,ports)
            masks=[sum(1<<int(c)for c in set(map(int,codes[g])))for g in groups]
            forced=0
            for mask in masks:
                if mask.bit_count()==1:forced|=mask
            gm=sum(1<<int(c)for c in set(map(int,gc)))
            indices=np.flatnonzero(((Z&np.uint64(forced))==np.uint64(forced))&((Z&np.uint64(gm))!=np.uint64(gm)))
            for mask in masks:
                if not len(indices):break
                indices=indices[(Z[indices]&np.uint64(mask))!=0]
            record['legal_facets']+=len(indices)
            for index in indices:
                z=int(Z[index]);allowed=sum(1<<j for j,c in enumerate(codes)if z>>int(c)&1)
                killed=sum(1<<j for j,c in enumerate(gc)if not z>>int(c)&1)
                key=allowed,killed
                if key in seen:continue
                seen.add(key);record['new_profiles']+=1;covered|=killed
                cell=dict(arity=arity,ports=ports,facet_index=int(index),coefficients=list(map(int,Q[int(index)])),
                    allowed_correct_base_word_mask=str(allowed),excluded_ghost_word_mask=str(killed))
                if killed==allghost:accept([cell])
                else:
                    for prior in profiles:
                        if killed|int(prior['excluded_ghost_word_mask'])!=allghost:continue
                        intersection=allowed&int(prior['allowed_correct_base_word_mask'])
                        if all(intersection&g for g in groupbits):accept([prior,cell]);break
                profiles.append(cell)
                if len(profiles)>=maximum_profiles or len(hits)>=16:break
        if not complete:break
    result=dict(format='cryptoqubo.joint-ANY-pair-facet-ghost-repair.v1',
        status='verified_joint_repair_found'if hits else'bounded_pair_family_no_verified_repair',
        modulus=modulus,source=source,source_fingerprint=inverse_leaf_fingerprint(source),
        base_arity=base_arity,base_cells=base,base_coefficients=list(map(int,q0)),
        correct_base_words=list(map(int,care)),false_base_words=list(map(int,ghost)),
        semantic_groups=len(groups),records=records,profiles=profiles,hits=hits,best_certificate=best,
        ghost_words_excluded_by_union_of_legal_cells=covered.bit_count(),all_requested_windows_complete=complete,
        scope='one or two published-facet cells on at most six existing ports; bounded behavioral portfolio and fixed midpoint base',
        global_infeasibility_proved=False,uniform_compiler_proved=False,production_catalog_mutated=False,
        seconds=time.monotonic()-began)
    atomic_json(output,result)
    print(modulus,base_arity,'ghosts',len(ghost),'profiles',len(profiles),'union',covered.bit_count(),
        'hits',len(hits),'best',None if best is None else shared_leaf_rank(best),records,result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--base-arity',type=int,required=True);p.add_argument('--seconds',type=float,default=60)
    p.add_argument('--maximum-profiles',type=int,default=512);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.modulus,a.base_arity,a.output,a.seconds,a.maximum_profiles)
