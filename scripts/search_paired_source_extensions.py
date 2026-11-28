"""Verified-feasible two-coordinate graph lifts, then LP-first coefficient trim.

The sum of two strict single-graph energies exposes their intersection.
Thus every pair starts with a full-cube verified unbounded integer QUBO;
only THEN do we test continuous/integer coefficient objectives. Negative
numeric outcomes are not proofs about semantic or unrestricted ANY leaves.
"""
from pathlib import Path
from itertools import combinations
from math import comb
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_source_coordinate_extensions import replay as replay_source
from scripts.propose_minimum_support_dictionary import source_dictionary
from scripts.search_prime_field_span_master import exact_candidate_chart,readout_variants
from compiler.finite_field_support import selected_readouts
from scripts.probe_small_NAE_merge_charts import integer_candidate,chart_key
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.audit_partial_alias_candidate import gray_audit
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf,metrics,shared_leaf_rank


def pullback_single_graph(row,ordered_union):
    """Canonical single-graph energy -> common normalized dictionary bits."""
    point=row['feasibility']['candidate'];chart=row['chart']
    if point is None or not row['feasibility'].get('exact_source_code_required'):
        raise ValueError('verified strict single-graph energy required')
    if point['verification']['all_zero_words']!=chart['mapped_source_zero_words']:
        raise ValueError('single graph has accidental extra zeros')
    S=row['selected_support'];gauge=chart['coordinate_canonicalization']
    order=gauge['new_to_old'];mask=gauge['complement_mask_before_permutation']
    position={j:i for i,j in enumerate(ordered_union)}
    aliases=[]
    for old in order:
        base=(mask>>old)&1
        aliases.append((position[S[old]],base,1-2*base))
    return restrict_coefficients(point['coefficients'],aliases,len(ordered_union))


def to_canonical_coefficients(raw,chart):
    gauge=chart['coordinate_canonicalization'];order=gauge['new_to_old']
    mask=gauge['complement_mask_before_permutation'];inverse={old:new for new,old in enumerate(order)}
    return restrict_coefficients(raw,[(inverse[i],(mask>>i)&1,1-2*((mask>>i)&1))
        for i in range(chart['variables'])],chart['variables'])


def pair_chart(parent,data,ordered,W,care):
    # Free NOTs are not free in the raw QUBO coefficient norm. Keep the
    # normalization in which the integer LP actually obtained maxQ<=2.
    bits,C,truth,T,scales,_=data;p=parent['modulus'];n=len(ordered)
    offsets=(T[0]-C[0,ordered]@W)%p
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    proposal=dict(modulus=p,proposed_variables=n,source_fingerprint=inverse_leaf_fingerprint(parent),
        selected_dictionary_indices=ordered,exact_modular_readout_coefficients=W.tolist(),
        source_preserving_fixed_code_class=True,construction_type='intersection_of_verified_source_graph_lifts')
    return dict(modulus=p,target=1,variables=n,auxiliary_bits=0,
        left_offset=int(offsets[0]),right_offset=int(offsets[1]),
        left_weights=W[:,0].tolist(),right_weights=W[:,1].tolist(),
        mapped_source_zero_words=care,source_coordinate_proposal=proposal,
        source_variables=int(np.count_nonzero(W)),
        source_variable_count_meaning='equivalent affine disjoint COPY realization; both offsets retained',
        interface='two_overlapping_linear_residue_decoders',legacy_disjoint_radix_entry=False,
        coordinate_normalization='raw_verified_coefficient_frame_no_free_NOT_assumption',
        global_minimality_proved=False,global_coefficient_minimality_proved=False,
        uniform_linear_recurrence_proved=False)


def replay(report,source_loader=None):
    ref=report['source'];raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('single-graph source changed')
    source=json.loads(raw);replay_source(source,source_loader=source_loader)
    parent=source['source_parent']
    from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
    if inverse_leaf_fingerprint(parent)!=inverse_leaf_fingerprint(report['source_parent']):
        raise ValueError('paired source parent changed')
    data=source_dictionary(parent);bits,C,truth,T,scales,_=data;n=parent['variables'];p=parent['modulus']
    truth=truth.astype(np.int64)
    extras={r['extension_dictionary_index']:r for r in source['records']if r['feasibility']['candidate']is not None}
    first=next(iter(extras.values()));original=sorted(set(first['selected_support'])-{first['extension_dictionary_index']})
    arity=report.get('extension_arity',2)
    if arity not in (1,2):raise ValueError('one/two graph extension arity required')
    _,F=features(range(1<<(n+arity)),n+arity);F=F.astype(np.int64);seen=set();positives=0
    words=truth[:,original]@(1<<np.arange(n,dtype=np.int64))
    for row in report['records']:
        pair=tuple(row['extension_dictionary_indices'])
        if len(pair)!=arity or list(pair)!=sorted(set(pair))or pair in seen or any(j not in extras for j in pair):
            raise ValueError('unknown or repeated coordinate pair')
        seen.add(pair);ordered=[*original,*pair]
        seed=tuple(map(int,np.asarray([pullback_single_graph(extras[j],ordered)for j in pair],dtype=np.int64).sum(axis=0)))
        care=sorted(map(int,words+sum(truth[:,j]<<(n+i)for i,j in enumerate(pair))))
        energy=F@np.asarray(seed,dtype=np.int64)
        if np.any(energy<0)or np.flatnonzero(energy==0).tolist()!=care:
            raise ValueError('paired constructive feasibility failed exact replay')
        if not row['full_cube_feasible_seed_verified']or max(map(abs,seed))!=row['constructed_integer_seed_maxQ']:
            raise ValueError('paired seed claim changed')
        point=row.get('candidate')
        if point is not None:
            S=row['selected_support'];W=np.asarray(row['selected_readout_weights'],dtype=np.int64)
            if S!=ordered or W.shape!=(len(S),2)or np.any(C[1:,S]@W%p!=T[1:]):
                raise ValueError('paired exact readout changed')
            chart=pair_chart(parent,data,S,W,care)
            if chart_key(chart)!=chart_key(row['chart'])or chart_key(point)!=chart_key(chart):
                raise ValueError('paired positive chart provenance changed')
            audit=verify_shared_leaf(point)
            if max(map(abs,point['coefficients']))>2 or audit['all_zero_words']!=chart['mapped_source_zero_words']:
                raise ValueError('paired positive is not a strict maxQ2 graph')
            if gray_audit(point)['all_zero_words']!=audit['all_zero_words']:
                raise ValueError('paired positive failed independent integer replay')
            positives+=1
    return dict(constructed_unbounded_integer_pair_seeds_replayed=len(seen),
        strict_maxQ2_positive_pairs_replayed=positives,semantic_or_ANY_negative_claim=False)


def run(source,output,*,seconds=240,maximum_pairs=4096,integer_seconds=.5,arity=2):
    import gurobipy as gp
    if output.exists()or not 1<=seconds<=600 or not 1<=maximum_pairs<=4096:
        raise ValueError('fresh bounded pair-extension report required')
    if not .05<=integer_seconds<=3:raise ValueError('short bounded integer allocation required')
    if arity not in (1,2):raise ValueError('one/two graph extension arity required')
    raw_source=source.read_bytes();old=json.loads(raw_source);source_audit=replay_source(old)
    parent=old['source_parent'];p=parent['modulus'];n=parent['variables'];data=source_dictionary(parent)
    if not 1<=n<=11:raise ValueError('paired dense graph guard: source at most11 variables')
    bits,C,truth,T,scales,_=data;truth=truth.astype(np.int64)
    rows=[r for r in old['records']if r['feasibility']['candidate']is not None]
    extras={r['extension_dictionary_index']:r for r in rows};keys=sorted(extras)
    original=sorted(set(rows[0]['selected_support'])-{rows[0]['extension_dictionary_index']})if rows else[]
    for row in rows:
        if sorted(set(row['selected_support'])-{row['extension_dictionary_index']})!=original:
            raise ValueError('single graphs do not share exactly the same original code')
    if len(original)!=n:raise ValueError('expected all original source coordinates')
    size=n+arity;_,F=features(range(1<<size),size);F64=F.astype(np.int64);Fd=F.astype(float)
    original_words=truth[:,original]@(1<<np.arange(n,dtype=np.int64))
    records=[];positives=[];started=time.monotonic()
    def report(status):
        return dict(format='cryptoqubo.paired-source-extensions.v1',status=status,
            source=dict(path=source.resolve().relative_to(ROOT).as_posix(),sha256=hashlib.sha256(raw_source).hexdigest()),
            source_parent=parent,source_replay=source_audit,records=records,
            extension_arity=arity,available_pairs=comb(len(keys),arity),tested_pairs=len(records),
            all_pairs_tested=len(records)==comb(len(keys),arity),
            strict_graph_feasibility_verified_before_coefficient_bound=True,
            numeric_negative_NOT_an_exact_bound=True,semantic_or_ANY_infeasibility_NOT_claimed=True,
            verified_candidate_parent_portfolio=[parent],public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False,seconds=time.monotonic()-started)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model('feasible_pair_then_coefficient_trim',env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=.8;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
        q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);cap=model.addVar(lb=0)
        model.addConstr(q<=cap);model.addConstr(q>=-cap)
        inequalities=model.addMConstr(Fd,q,'>',np.ones(len(F)));equalities=None
        model.setObjective(cap);model.update()
        for pair in combinations(keys,arity):
            if len(records)>=maximum_pairs or time.monotonic()-started>=seconds:break
            ordered=[*original,*pair]
            seed=tuple(map(int,np.asarray([pullback_single_graph(extras[j],ordered)for j in pair],dtype=np.int64).sum(axis=0)))
            care=sorted(map(int,original_words+sum(truth[:,j]<<(n+i)for i,j in enumerate(pair))))
            bounds=np.ones(len(F),dtype=np.int64);bounds[care]=0
            energy=F64@np.asarray(seed,dtype=np.int64)
            if np.any(energy<bounds)or np.any(energy[care]):raise AssertionError('constructed pair is not a strict feasible graph')
            if equalities is not None:model.remove(equalities)
            inequalities.RHS=bounds.astype(float)
            equalities=model.addMConstr(Fd[care],q,'=',np.zeros(len(care)))
            cap.UB=max(map(abs,seed));model.Params.TimeLimit=min(1,max(.01,seconds-(time.monotonic()-started)))
            model.optimize()
            row=dict(extension_dictionary_indices=list(pair),constructed_integer_seed_maxQ=max(map(abs,seed)),
                full_cube_feasible_seed_verified=True,numeric_LP_status=int(model.Status),
                numeric_LP_objective=float(model.ObjVal)if model.SolCount else None,candidate=None)
            if model.SolCount and model.ObjVal<=2+1e-7:
                model.update()
                with model.copy()as mip:
                    mq=mip.getVars()[:F.shape[1]];mt=mip.getVars()[F.shape[1]]
                    for v in mq:v.VType=gp.GRB.INTEGER
                    mt.VType=gp.GRB.INTEGER;mt.UB=2
                    mip.Params.TimeLimit=integer_seconds;mip.Params.MIPFocus=1;mip.optimize()
                    row.update(numeric_integer_status=int(mip.Status),numeric_integer_solutions=int(mip.SolCount))
                    if mip.SolCount:
                        Z=np.rint([v.X for v in mq]).astype(np.int64);e=F64@Z
                        if np.any(e<bounds)or np.any(e[care])or max(abs(Z))>2:
                            raise ValueError('integer paired graph failed exact energy recovery')
                        solution=selected_readouts(C[1:],T[1:],ordered,p)
                        W=next(readout_variants(solution,p,maximum=32,seed=20261028+sum(j*4096**i for i,j in enumerate(pair))),None)
                        if W is None:raise ValueError('nonhidden paired readout unavailable')
                        chart=pair_chart(parent,data,ordered,W,care)
                        point=integer_candidate(chart,tuple(map(int,Z)))
                        if gray_audit(point)['all_zero_words']!=point['verification']['all_zero_words']:
                            raise ValueError('paired integer independent audits disagree')
                        row.update(chart=chart,selected_support=ordered,
                            selected_readout_weights=W.tolist(),candidate=point)
                        positives.append(point)
            records.append(row)
            if len(records)%50==0 or row['candidate']is not None:
                atomic_json(output,report('running'))
                print(p,len(records),'of',comb(len(keys),arity),'Q2 positives',len(positives),flush=True)
    result=report('finite_paired_source_extensions_complete');atomic_json(output,result)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=240);p.add_argument('--maximum-pairs',type=int,default=4096)
    p.add_argument('--integer-seconds',type=float,default=.5)
    p.add_argument('--arity',type=int,choices=(1,2),default=2)
    a=p.parse_args();run(a.source,a.output,seconds=a.seconds,maximum_pairs=a.maximum_pairs,
        integer_seconds=a.integer_seconds,arity=a.arity)
