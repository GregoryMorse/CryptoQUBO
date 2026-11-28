"""Joint high-trit labelability and local-cell feasibility, with no QUBO MILP.

Conditional H-trit transports preserve the full arithmetic predicate and the
source energy, but can change which raw aliases share a semantic fiber. Scan
one/two-port affine phases simultaneously against each six-port repair cell.
Every positive receives an independent complete-cube audit before use.
"""
from pathlib import Path
from itertools import combinations,product
import argparse
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.existential_literal_restriction import admissible_literals,restrict_literal
from compiler.partial_alias_gauges import best_capped_gauge
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,metrics,shared_leaf_rank,
    inverse_leaf_fingerprint,transport_free_ternary_high)
from scripts.probe_popcount_cell_decomposition import enumerate_cells
from scripts.repair_midpoint_ghosts_with_any_cell import projected_masks,embed
from scripts.polish_streaming_fixed_leaf import features,atomic_json


def run(output,seconds=70,maximum_support=2):
    if output.exists()or maximum_support not in(1,2):raise ValueError('fresh bounded high-phase scan required')
    began=time.monotonic();deadline=began+seconds;source=compile_shared_inverse_leaf(243);n=source['variables'];H=81
    control=transport_free_ternary_high(source,[0]*n)
    high=control['ternary_high_transport']['energy_free_high_ports'];low=[i for i in range(n)if i not in high]
    B,F=features(range(1<<n),n);F=F.astype(np.int64)
    library=enumerate_cells(B,np.asarray(source['verification']['all_zero_words']),sizes=(2,3,5,7))
    base=sum((np.asarray(c['coefficients'],dtype=np.int64)for c in library),np.zeros(F.shape[1],dtype=np.int64))
    E=F@base
    X=(source['left_offset']+B.astype(np.int64)@np.asarray(source['left_weights']))%243
    Y=(source['right_offset']+B.astype(np.int64)@np.asarray(source['right_weights']))%243
    valid=X*Y%243==1;care=np.flatnonzero((E==0)&valid).astype(np.uint64)
    ghost=np.flatnonzero((E==0)&~valid).astype(np.uint64)
    lowgroups=[np.flatnonzero(X[care.astype(int)]%H==a)for a in range(H)if a%3]
    if any(not len(g)for g in lowgroups):raise ValueError('low semantic orbit omitted')
    phases=[];redundant=0
    for support in range(1,maximum_support+1):
        for ports in combinations(low,support):
            for values in product((1,2),repeat=support):
                delta=np.zeros(n,dtype=np.int64);delta[list(ports)]=values
                phase=B[care.astype(int)].astype(np.int64)@delta%3
                if all(np.all(phase[g]==phase[g[0]])for g in lowgroups):redundant+=1;continue
                L=(np.asarray(source['left_weights'])+H*delta)%243
                R=(np.asarray(source['right_weights'])-H*delta)%243
                if np.any((L==0)&(R==0)):continue
                phases.append(delta)
    if not phases:raise ValueError('no fiber-changing conditional high phases available')
    D=np.asarray(phases,dtype=np.int64)
    labels=(X[care.astype(int)][None,:]+H*(D@B[care.astype(int)].astype(np.int64).T))%243
    catalog=FiniteRelationCellCatalog();records=[];hits=[];best=None;complete=True
    for arity in range(3,7):
        Q,Z=catalog.cells(arity);record=dict(arity=arity,windows=0,candidate_facets=0,chart_tests=0);records.append(record)
        for ports in combinations(range(n),arity):
            if time.monotonic()>=deadline or len(hits)>=8:complete=False;break
            record['windows']+=1;codes=projected_masks(care,ports);gc=projected_masks(ghost,ports)
            masks=[sum(1<<int(c)for c in set(map(int,codes[g])))for g in lowgroups]
            forced=0
            for mask in masks:
                if mask.bit_count()==1:forced|=mask
            gm=sum(1<<int(c)for c in set(map(int,gc)))
            if forced&gm:continue
            indices=np.flatnonzero(((Z&np.uint64(forced))==np.uint64(forced))&((Z&np.uint64(gm))==0))
            for mask in masks:
                if not len(indices):break
                indices=indices[(Z[indices]&np.uint64(mask))!=0]
            record['candidate_facets']+=len(indices)
            for index in indices:
                if time.monotonic()>=deadline:complete=False;break
                z=int(Z[index]);allowed=np.asarray([j for j,c in enumerate(codes)if z>>int(c)&1],dtype=int)
                if len(allowed)<162:continue
                coverage=np.zeros((len(phases),243),dtype=bool)
                coverage[np.arange(len(phases))[:,None],labels[:,allowed]]=True
                good=np.flatnonzero(coverage.sum(axis=1)==162);record['chart_tests']+=len(phases)
                for chart in good[:2]:
                    transported=transport_free_ternary_high(source,list(map(int,phases[int(chart)])))
                    q=Q[int(index)];_,small=features(range(1<<arity),arity)
                    if np.any(small.astype(np.int64)@q.astype(np.int64)<0):raise ValueError('facet positivity failure')
                    candidate=dict(transported,coefficients=list(map(int,base+embed(q,ports,n))))
                    candidate.update(source_polynomial_restriction_claimed=False,
                        construction_type='conditional_ternary_high_phase_and_ANY_single_facet_ghost_repair')
                    candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
                    hit=dict(ports=ports,arity=arity,facet_index=int(index),cell_coefficients=list(map(int,q)),
                        delta=list(map(int,phases[int(chart)])),candidate=candidate);hits.append(hit)
                    if best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
                    for _ in range(2):
                        children=[]
                        for literal in admissible_literals(candidate,candidate['verification'])[:4]:
                            c=restrict_literal(candidate,literal)
                            if c['auxiliary_bits']:continue
                            c['verification']=verify_shared_leaf(c);g=best_capped_gauge(c,cap=64)['candidate']
                            if g is not None:c=g;c['verification']=verify_shared_leaf(c)
                            c['metrics']=metrics(c);children.append(c)
                        if not children:break
                        candidate=min(children,key=shared_leaf_rank);hit.setdefault('retired_children',[]).append(candidate)
                        if shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
                    if len(hits)>=8:break
                if len(hits)>=8:break
            if not complete or len(hits)>=8:complete=False;break
        if not complete:break
    result=dict(format='cryptoqubo.joint-ternary-high-phase-local-cell-scan.v1',
        status='verified_high_phase_local_repair_found'if hits else'bounded_high_phase_single_cell_family_no_repair',
        source=source,source_fingerprint=inverse_leaf_fingerprint(source),
        source_free_high_ports=high,maximum_phase_support=maximum_support,
        fiber_changing_phase_count=len(phases),fiber_preserving_phases_pruned=redundant,
        correct_base_words=list(map(int,care)),false_base_words=list(map(int,ghost)),base_cells=library,
        records=records,hits=hits,best_certificate=best,all_requested_windows_complete=complete,
        global_infeasibility_proved=False,uniform_separator_compiler_proved=False,
        production_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result)
    print(result['status'],'charts',len(phases),'hits',len(hits),'best',None if best is None else shared_leaf_rank(best),records,result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=70);p.add_argument('--maximum-support',type=int,choices=(1,2),default=2)
    a=p.parse_args();run(a.output,a.seconds,a.maximum_support)
