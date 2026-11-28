"""LP-first resynthesis of arithmetic-preserving signed-NAE coordinate charts.

Only dense cubes at most15 variables are allowed here. Required zeros are
tried as ALL mapped source zeros, then one per unit pair. Negative decisions
concern only these fixed transversals, not unrestricted ANY feasibility.
All positive integer QUBOs receive independent vector and scalar cube audits.
"""
from pathlib import Path
import argparse
import copy
import hashlib
import json
import math
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,metrics,
    shared_leaf_rank,verify_shared_leaf)
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.probe_exact_signed_trit_two_state_cell import recover_farkas
from scripts.audit_partial_alias_candidate import gray_audit
from compiler.partial_alias_gauges import best_capped_gauge


def canonical_chart(proposal):
    return _canonical_chart(proposal,maximum_variables=15)


def canonical_medium_chart(proposal):
    return _canonical_chart(proposal,maximum_variables=17)


def canonical_lineage_chart(proposal):
    """Explicit20-port arithmetic intermediate, never a claimed QUBO leaf."""
    chart=_canonical_chart(proposal,maximum_variables=20)
    chart['arithmetic_only_NOT_a_QUBO']=True
    return chart


def _canonical_chart(proposal,*,maximum_variables):
    """Free input NOTs/ordering; also transform the proposed zero words."""
    n=proposal['proposed_variables'];m=proposal['modulus']
    if maximum_variables not in (15,17,20) or not 0<n<=maximum_variables:
        raise ValueError('explicit bounded dense chart profile required')
    if type(m)is not int or m<2:raise ValueError('integer modulus at least2 required')
    if any(type(w)is not int or not 0<=w<1<<n for w in proposal['mapped_source_zero_words']):
        raise ValueError('bounded integer source zero words required')
    L=list(map(int,proposal['left_weights']));R=list(map(int,proposal['right_weights']))
    if len(L)!=n or len(R)!=n or any(not a and not b for a,b in zip(L,R)):
        raise ValueError('one non-hidden decoder column per physical variable required')
    flips=[int(((-a)%m,(-b)%m)<(a,b))for a,b in zip(L,R)]
    lo=(proposal['left_offset']+sum(a*f for a,f in zip(L,flips)))%m
    ro=(proposal['right_offset']+sum(b*f for b,f in zip(R,flips)))%m
    L=[((1-2*f)*a)%m for a,f in zip(L,flips)]
    R=[((1-2*f)*b)%m for b,f in zip(R,flips)]
    order=sorted(range(n),key=lambda i:(L[i],R[i],i))
    mask=sum(f<<i for i,f in enumerate(flips))
    care=sorted({sum(((w^mask)>>i&1)<<j for j,i in enumerate(order))
        for w in proposal['mapped_source_zero_words']})
    chart=dict(modulus=m,target=1,variables=n,auxiliary_bits=0,left_offset=lo,
        right_offset=ro,left_weights=tuple(L[i]for i in order),right_weights=tuple(R[i]for i in order),
        mapped_source_zero_words=care,source_coordinate_proposal=copy.deepcopy(proposal),
        coordinate_canonicalization=dict(complement_mask_before_permutation=mask,new_to_old=order),
        source_variables=sum(bool(a)for a in L)+sum(bool(b)for b in R),
        source_variable_count_meaning='equivalent affine disjoint COPY realization; both offsets retained',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        construction_type=proposal.get('construction_type',
            'signed_NAE_equal_decoder_column_projection_and_new_quadratic_separator'),
        source_polynomial_restriction_claimed=False,uniform_linear_recurrence_proved=False,
        global_minimality_proved=False,global_coefficient_minimality_proved=False)
    bits,_=features(care,n)
    X=(lo+bits.astype(np.int64)@np.asarray(chart['left_weights']))%m
    Y=(ro+bits.astype(np.int64)@np.asarray(chart['right_weights']))%m
    if np.any(X*Y%m!=1):raise ValueError('proposed required zero has an invalid arithmetic label')
    expected={(a,pow(a,-1,m))for a in range(m)if math.gcd(a,m)==1}
    if set(zip(map(int,X),map(int,Y)))!=expected:raise ValueError('proposed mapped zeros do not cover all unit inverse pairs')
    return chart


def chart_key(chart):
    fields=('modulus','variables','left_offset','right_offset','left_weights','right_weights','mapped_source_zero_words')
    return hashlib.sha256(json.dumps({k:chart[k]for k in fields},sort_keys=True).encode()).hexdigest()


def cube(chart):
    return _cube(chart,maximum_variables=16)


def medium_cube(chart):
    return _cube(chart,maximum_variables=17)


def _cube(chart,*,maximum_variables):
    if maximum_variables not in (16,17) or not 0<chart['variables']<=maximum_variables:
        raise ValueError(f'dense full-cube oracle limited to{maximum_variables} variables (bounded profile)')
    bits,F=features(range(1<<chart['variables']),chart['variables']);m=chart['modulus']
    if F.nbytes>32*2**20:raise ValueError('dense small-chart matrix exceeds declared32MiB limit')
    X=(chart['left_offset']+bits.astype(np.int64)@np.asarray(chart['left_weights']))%m
    Y=(chart['right_offset']+bits.astype(np.int64)@np.asarray(chart['right_weights']))%m
    return bits,F,X,X*Y%m==1


def integer_candidate(chart,coefficients):
    if any(type(v)is not int for v in coefficients):raise ValueError('exact integer polynomial required')
    candidate=dict(chart,coefficients=tuple(map(int,coefficients)))
    candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
    return candidate


def chart_for_new_separator(chart):
    """Keep a seed cell network as ancestry, not as a new energy identity."""
    chart=copy.deepcopy(chart)
    if 'relation_cell_network'in chart:
        chart['source_relation_cell_network_before_new_separator']=chart.pop('relation_cell_network')
        chart['source_relation_cell_normalization_before_new_separator']=chart.pop('relation_cell_integer_normalization',1)
        chart['source_relation_cell_network_is_NOT_a_current_polynomial_claim']=True
    return chart


def lex_stage_resolved(status,lower_bound,verified_incumbent):
    """Numerical allocation gate, NOT a portable global optimality proof."""
    return status==2 and math.isfinite(lower_bound)and math.ceil(lower_bound-1e-7)>=verified_incumbent


def solve_chart(chart,env,deadline,care_sections=None,seed=None,secondary=False,maxQ_seconds=1,
                feasibility_seconds=1):
    return _solve_chart(chart,env,deadline,care_sections,seed,secondary,maxQ_seconds,
                        feasibility_seconds,cube_function=cube,soft_memory_gib=.75)


def solve_medium_chart(chart,env,deadline,care_sections=None,seed=None,secondary=False,maxQ_seconds=1,
                       feasibility_seconds=8):
    return _solve_chart(chart,env,deadline,care_sections,seed,secondary,maxQ_seconds,
                        feasibility_seconds,cube_function=medium_cube,soft_memory_gib=1.5)


def _solve_chart(chart,env,deadline,care_sections,seed,secondary,maxQ_seconds,
                 feasibility_seconds,*,cube_function,soft_memory_gib):
    import gurobipy as gp
    if not .05<=maxQ_seconds<=40:raise ValueError('bounded maxQ polish allocation required')
    if not .05<=feasibility_seconds<=8:raise ValueError('bounded initial feasibility allocation required')
    if soft_memory_gib not in (.75,1.5):raise ValueError('explicit bounded solver memory profile required')
    chart=chart_for_new_separator(chart)
    bits,F,X,valid=cube_function(chart);thresholds=(~valid).astype(np.int64)
    all_care=chart['mapped_source_zero_words'];by_unit={}
    for w in all_care:
        a=int(X[w])
        if a not in by_unit or(w.bit_count(),w)<(by_unit[a].bit_count(),by_unit[a]):by_unit[a]=w
    transversals=(list(care_sections)if care_sections is not None else
        [('all_mapped_source_zeros',all_care),('one_mapped_source_zero_per_unit',sorted(by_unit.values()))])
    seen=set();records=[];best=None
    if seed is not None:
        best=integer_candidate(chart,tuple(seed['coefficients']))
        if np.any(F[all_care].astype(np.int64)@np.asarray(best['coefficients'],dtype=np.int64)):
            raise ValueError('verified seed does not preserve this fixed zero face')
    for label,care in transversals:
        if tuple(care)in seen:continue
        seen.add(tuple(care));remaining=deadline-time.monotonic()
        if remaining<.05:break
        with gp.Model('small_NAE_projection_unbounded_feasibility',env=env)as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=soft_memory_gib;model.Params.Method=1
            model.Params.InfUnbdInfo=1;model.Params.DualReductions=0;model.Params.FeasibilityTol=1e-9
            model.Params.IntFeasTol=1e-9;model.Params.TimeLimit=min(feasibility_seconds,remaining)
            q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
            inequalities=model.addMConstr(F.astype(float),q,'>',thresholds.astype(float))
            equalities=model.addMConstr(F[care].astype(float),q,'=',np.zeros(len(care)))
            model.setObjective(0);model.optimize()
            row=dict(transversal=label,care_words=care,feasibility_status=int(model.Status),
                feasibility_runtime=float(model.Runtime),coefficient_cap_before_feasibility=False)
            row['initial_feasibility_budget_seconds']=feasibility_seconds
            row['solver_soft_memory_gib']=soft_memory_gib
            row['soft_memory_stop_is_NOT_infeasibility']=int(model.Status)==17
            def consider(point):
                nonlocal best
                values=np.asarray(point,dtype=np.int64);energy=F.astype(np.int64)@values
                if np.any(energy<thresholds)or np.any(energy[care]):return
                try:candidate=integer_candidate(chart,point)
                except ValueError:return
                candidate['separator_required_zero_words_before_final_complement']=list(care)
                if best is None or shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
            if model.SolCount:
                for point in common_denominator_candidates(q.X,F[care],maximum=10**7,denominator_limit=512):
                    consider(point)
                    if best is not None:break
            elif model.Status==gp.GRB.INFEASIBLE:
                row['exact_farkas']=recover_farkas(inequalities.FarkasDual,equalities.FarkasDual,F,thresholds,care)
                if seed is not None and row['exact_farkas']is not None:
                    raise AssertionError('exact negative contradicts independently verified seed')
            row['integer_feasibility_certificate_recovered']=best is not None
            if best is not None:
                row['initial_score']=metrics(best);polish=[]
                cap=metrics(best)['maxQ'];T=model.addVar(lb=0,ub=cap)
                model.addConstr(q<=T);model.addConstr(q>=-T);model.setObjective(T)
                resolved_maxQ=False
                for integer in(False,True):
                    remaining=deadline-time.monotonic()
                    if remaining<.05:break
                    q.VType=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS
                    T.VType=gp.GRB.INTEGER if integer else gp.GRB.CONTINUOUS
                    T.UB=metrics(best)['maxQ']
                    if integer:q.Start=np.asarray(best['coefficients']);T.Start=metrics(best)['maxQ']
                    if integer and maxQ_seconds>1:model.Params.MIPFocus=1
                    model.Params.TimeLimit=min(maxQ_seconds if integer else 1,remaining);model.optimize()
                    p=dict(integer=integer,status=int(model.Status),runtime=float(model.Runtime),solutions=int(model.SolCount))
                    if model.SolCount:
                        p['objective']=float(T.X)
                        if integer:consider(tuple(map(int,np.rint(q.X))))
                        else:
                            for point in common_denominator_candidates(q.X,F[care],maximum=10**7,denominator_limit=256):
                                consider(point)
                                if metrics(best)['maxQ']<=math.ceil(float(T.X)-1e-7):break
                    polish.append(p)
                    if integer:
                        p['numeric_lower_bound']=float(model.ObjBound)
                        resolved_maxQ=lex_stage_resolved(int(model.Status),float(model.ObjBound),metrics(best)['maxQ'])
                row['polish_after_feasibility']=polish
                row['numeric_maxQ_resolved_at_verified_incumbent']=resolved_maxQ
                if secondary and not resolved_maxQ:row['secondary_postponed_until_maxQ_resolved']=True
                if secondary and resolved_maxQ and deadline-time.monotonic()>.05:
                    q.VType=gp.GRB.INTEGER;T.VType=gp.GRB.INTEGER
                    cap=metrics(best)['maxQ'];T.UB=cap
                    active=model.addMVar(F.shape[1],vtype=gp.GRB.BINARY)
                    model.addConstr(q<=cap*active);model.addConstr(q>=-cap*active)
                    stages=[]
                    for name in('nnz','L1'):
                        remaining=deadline-time.monotonic()
                        if remaining<.05:break
                        T.UB=metrics(best)['maxQ'];q.Start=np.asarray(best['coefficients']);T.Start=metrics(best)['maxQ']
                        active.Start=np.asarray(best['coefficients'])!=0
                        if name=='nnz':model.setObjective(active.sum())
                        else:
                            model.addConstr(active.sum()<=metrics(best)['nnz'])
                            absolute=model.addMVar(F.shape[1],lb=0)
                            model.addConstr(absolute>=q);model.addConstr(absolute>=-q)
                            absolute.Start=np.abs(np.asarray(best['coefficients']))
                            model.setObjective(absolute.sum())
                        model.Params.TimeLimit=min(2,remaining);model.optimize()
                        stage=dict(objective=name,status=int(model.Status),runtime=float(model.Runtime),solutions=int(model.SolCount))
                        if model.SolCount:
                            stage['numeric_objective']=float(model.ObjVal)
                            consider(tuple(map(int,np.rint(q.X))))
                        stages.append(stage)
                        if name=='nnz'and not lex_stage_resolved(int(model.Status),float(model.ObjBound),metrics(best)['nnz']):
                            row['L1_postponed_until_nnz_resolved']=True;break
                    row['secondary_lexicographic_polish_after_maxQ']=stages
            records.append(row)
            if best is not None:break
    if best is not None:
        if any(best['coefficients']):
            gauge=best_capped_gauge(best,cap=64)
            if gauge['candidate']is not None:
                candidate=gauge['candidate'];candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
                if shared_leaf_rank(candidate)<shared_leaf_rank(best):best=candidate
        scalar=gray_audit(best)
        if scalar['all_zero_words']!=best['verification']['all_zero_words']:
            raise ValueError('independent scalar/vector cube oracles disagree')
        best['independent_scalar_audit']=scalar
    return dict(status='verified_smaller_chart'if best else'no_verified_separator_for_tried_fixed_transversals',
        modulus=chart['modulus'],variables=chart['variables'],chart=chart,records=records,candidate=best,
        unrestricted_ANY_infeasibility_NOT_claimed=True)


def run(source,output,seconds=80):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable small-NAE chart campaign required')
    r=json.loads(source.read_bytes())
    if r['source_catalog_sha256']!=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest():
        raise ValueError('proposal parent catalog changed before resynthesis')
    parents=[]
    for path in(SHARED_CATALOG,SHARED_MAXQ2_CATALOG):
        p=json.loads(path.read_bytes());parents.extend(p['entries']);parents.extend(p.get('coefficient_frontier_variants',[]))
    for parent in r.get('verified_candidate_parent_portfolio',[]):
        if not 2<=parent['variables']<=20 or parent['auxiliary_bits']:
            raise ValueError('bounded zero-hidden-auxiliary portfolio parent required')
        verify_shared_leaf(parent)
        parents.append(parent)
    identities={inverse_leaf_fingerprint(p)for p in parents};charts={};skipped=[]
    for proposal in r['proposals']:
        if proposal['source_fingerprint']not in identities:raise ValueError('proposal parent fingerprint no longer present')
        if proposal['proposed_variables']>15:skipped.append(proposal['modulus']);continue
        chart=canonical_chart(proposal);charts.setdefault(chart_key(chart),chart)
    began=time.monotonic();deadline=began+seconds;records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for key,chart in charts.items():
            if deadline-time.monotonic()<.05:break
            result=solve_chart(chart,env,deadline);result['chart_id']=key;records.append(result)
            atomic_json(output,dict(status='running',records=records,seconds=time.monotonic()-began))
            print(chart['modulus'],chart['variables'],result['status'],None if result['candidate']is None else metrics(result['candidate']),flush=True)
    atomic_json(output,dict(status='finite_small_NAE_chart_resynthesis_complete',records=records,
        unique_small_charts=len(charts),small_charts_tested=len(records),skipped_large_proposals=len(skipped),
        production_catalog_mutated=False,unrestricted_ANY_infeasibility_NOT_claimed=True,
        seconds=time.monotonic()-began))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=80)
    a=p.parse_args();run(a.source,a.output,a.seconds)
