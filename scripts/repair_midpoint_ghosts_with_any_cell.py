"""Close residual arithmetic ghosts with one existing-port facet relation.

Cell legality is existential per decoded unit pair, NOT vanishing on every
old zero. All base midpoint cells are nonnegative. A candidate must remove
every residual false zero while retaining at least one old zero per pair.
Facet masks only propose candidates; complete integer cube audits prove them.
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
from sat_qubo.modular_cache import _zero_auxiliary_vector
from scripts.probe_popcount_cell_decomposition import enumerate_cells
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def projected_masks(words,ports):
    codes=np.zeros(len(words),dtype=np.uint64)
    for j,i in enumerate(ports):codes|=((words>>i)&1)<<j
    return codes


def embed(q,ports,n):
    k=len(ports);linear=[0]*n;pairs={};at=k
    for i,c in zip(ports,q[:k]):linear[i]=int(c)
    for i,j in combinations(ports,2):pairs[i,j]=int(q[at]);at+=1
    return np.asarray(_zero_auxiliary_vector(int(q[-1]),linear,pairs),dtype=np.int64)


def run(modulus,base_arity,max_arity,output,seconds=60,maximum_hits=24):
    if output.exists()or modulus not in(81,243)or not 3<=base_arity<=7 or not 3<=max_arity<=6:
        raise ValueError('fresh bounded81/243 ghost repair required')
    began=time.monotonic();deadline=began+seconds;leaf=compile_shared_inverse_leaf(modulus);n=leaf['variables']
    oldzero=np.asarray(leaf['verification']['all_zero_words'],dtype=np.uint64)
    bits,F=features(range(1<<n),n);F=F.astype(np.int64)
    sizes=tuple([2]+list(range(3,base_arity+1,2)))
    cells=enumerate_cells(bits,oldzero.astype(int),sizes=sizes)
    baseq=sum((np.asarray(c['coefficients'],dtype=np.int64)for c in cells),np.zeros(F.shape[1],dtype=np.int64))
    E=F@baseq
    if np.any(E<0)or np.any(E[oldzero.astype(int)]):raise ValueError('base primitive positivity failed')
    x=(leaf['left_offset']+bits.astype(np.int64)@np.asarray(leaf['left_weights']))%modulus
    y=(leaf['right_offset']+bits.astype(np.int64)@np.asarray(leaf['right_weights']))%modulus
    ghost=np.flatnonzero((E==0)&(x*y%modulus!=1)).astype(np.uint64)
    if not len(ghost):raise ValueError('this experiment requires an actual residual arithmetic obstruction')
    care=np.flatnonzero((E==0)&(x*y%modulus==1)).astype(np.uint64)
    groups=[np.flatnonzero(x[care.astype(int)]==a)for a in range(modulus)if a%3]
    if any(not len(g)for g in groups):raise ValueError('source lacks a unit pair')
    catalog=FiniteRelationCellCatalog();records=[];hits=[];best=None;complete=True;tested=0
    for arity in range(3,max_arity+1):
        Q,Z=catalog.cells(arity);count=dict(arity=arity,windows=0,forced_projection_rejects=0,
            facet_masks_tested=0,existential_candidates=0);records.append(count)
        for ports in combinations(range(n),arity):
            if time.monotonic()>=deadline or len(hits)>=maximum_hits:complete=False;break
            count['windows']+=1;tested+=1
            codes=projected_masks(care,ports);gc=projected_masks(ghost,ports)
            ghostmask=sum(1<<int(c)for c in set(map(int,gc)))
            masks=[sum(1<<int(c)for c in set(map(int,codes[g])))for g in groups]
            forced=0
            for mask in masks:
                if mask.bit_count()==1:forced|=mask
            if forced&ghostmask:
                count['forced_projection_rejects']+=1;continue
            count['facet_masks_tested']+=len(Z)
            indices=np.flatnonzero(((Z&np.uint64(forced))==np.uint64(forced))&((Z&np.uint64(ghostmask))==0))
            for mask in masks:
                if not len(indices):break
                indices=indices[(Z[indices]&np.uint64(mask))!=0]
            for index in indices:
                count['existential_candidates']+=1
                q=Q[int(index)];_,smallF=features(range(1<<arity),arity)
                ce=smallF.astype(np.int64)@q.astype(np.int64)
                if np.any(ce<0):raise ValueError('catalog cell failed independent full local-cube positivity')
                if any(ce[int(c)]<=0 for c in gc):raise ValueError('proposed cell left a ghost')
                if any(not np.any(ce[codes[g].astype(int)]==0)for g in groups):raise ValueError('cell lost an inverse fiber')
                candidate=dict(leaf,coefficients=list(map(int,baseq+embed(q,ports,n))))
                if 'aliases'in candidate:candidate['decoder_source_aliases']=candidate.pop('aliases')
                candidate.update(source_polynomial_restriction_claimed=False,
                    coefficient_source_fingerprint=inverse_leaf_fingerprint(leaf),
                    construction_type='positive_midpoint_base_plus_ANY_semantic_facet_ghost_repair')
                candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
                record=dict(ports=ports,arity=arity,facet_index=int(index),cell_coefficients=list(map(int,q)),
                    original_source_zero_words=len(oldzero),base_correct_words=len(care),
                    retained_base_correct_words=int((ce[codes.astype(int)]==0).sum()),
                    all_residual_false_words_excluded=len(ghost),candidate=candidate)
                hits.append(record)
                if best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
                for _ in range(2):
                    choices=admissible_literals(candidate,candidate['verification'])
                    if not choices:break
                    children=[]
                    for literal in choices[:4]:
                        c=restrict_literal(candidate,literal)
                        if c['auxiliary_bits']:continue
                        c['verification']=verify_shared_leaf(c)
                        gauge=best_capped_gauge(c,cap=64)['candidate']
                        if gauge is not None:c=gauge;c['verification']=verify_shared_leaf(c)
                        c['metrics']=metrics(c);children.append(c)
                    if not children:break
                    candidate=min(children,key=shared_leaf_rank)
                    record.setdefault('retired_children',[]).append(candidate)
                    if shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
                if len(hits)>=maximum_hits:break
        if not complete:break
    result=dict(format='cryptoqubo.ANY-semantic-local-facet-ghost-repair.v1',
        status='verified_repair_found'if hits else'bounded_single_cell_family_no_repair_found',
        modulus=modulus,source=leaf,source_fingerprint=inverse_leaf_fingerprint(leaf),
        base_arity=base_arity,base_cells=cells,base_coefficients=list(map(int,baseq)),
        residual_false_words=list(map(int,ghost)),groups=len(groups),records=records,hits=hits,
        correct_base_zero_words=list(map(int,care)),all_correct_base_representatives_allowed=True,
        best_certificate=best,all_requested_windows_complete=complete,tested_windows=tested,
        catalog_sha256=catalog.metadata['full_cache_sha256'],
        old_zero_face_may_be_discarded=True,global_infeasibility_proved=False,
        scope='one published-facet cell on at most six existing literal ports, against this fixed midpoint base and old semantic fibers',
        production_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-began)
    atomic_json(output,result)
    print(modulus,len(ghost),len(hits),None if best is None else shared_leaf_rank(best),records,result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,required=True)
    p.add_argument('--base-arity',type=int,required=True);p.add_argument('--max-arity',type=int,default=6)
    p.add_argument('--seconds',type=float,default=60);p.add_argument('--maximum-hits',type=int,default=24)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    run(a.modulus,a.base_arity,a.max_arity,a.output,a.seconds,a.maximum_hits)
