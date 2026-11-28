#!/usr/bin/env python3
"""Complete finite three-state parity-preserving recoding family.

All Boolean maps on the old terminal3bits preserving their parity are
included, up to output permutations and even output complementations.
Nine earlier parent meanings remain fixed in the initial LP. This is NOT
a complete radix search or an all-width theorem. Fixed-field real LP first;
integer parent-domain repair, alias restriction, genuine full-cube polish
and full unit-pair verification precede any proposed catalog improvement.
"""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_functional_two_state_parity import finite_case
from scripts.search_free_parent_semantic_cell import (
    dyadic_case,energy_grid,split_geometry,exact_audit,selected_words,
    force_only_semantically_implied_majorities,LazyCone,recover,
)
from sat_qubo.dyadic_terminal_fold_qubo import folded_bits,LEFT,RIGHT
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf,metrics
from sat_qubo.dyadic_unit_shear import activate_low_prefix_carriers
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def canonical_relabelings():
    # bit0=0 fixes the even-complement gauge. Sorted truth codes remove S3.
    triples=[]
    for a in range(0,256,2):
        for b in range(a,256,2):
            c=150^a^b  #150 is the LSB-first three-input parity truth table.
            if c>=b:triples.append((a,b,c))
    # Duplicate states have a possible one-variable saving; test them first.
    triples.sort(key=lambda t:(len(set(t)),t))
    assert len(triples)==2795
    return triples


def functional_geometry():
    old=finite_case('xor');parents=old['parents'];d=17;n=20
    half=np.asarray([folded_bits(tuple(row[:8]))[17:20] for row in parents],dtype=np.int64)
    codes=half@np.asarray((1,2,4));labels=half.sum(axis=1)%2
    base=parents@np.asarray([1<<i for i in range(d)],dtype=np.int64)
    words=np.concatenate([base|(code<<d) for code in range(8)]).astype(np.uint64)
    _,matrix=features(words,n)
    threshold=(np.repeat([code.bit_count()%2 for code in range(8)],len(base))!=np.tile(labels,8)).astype(np.int64)
    c,linear,pairs=_zero_auxiliary_terms(old['domain'],19)
    domain=tuple(_zero_auxiliary_vector(c,[*linear,0],pairs))
    semantic=dyadic_case('original');domain_energy=energy_grid(semantic,np.asarray(domain))
    if np.any(domain_energy<0) or np.sum(domain_energy==0)!=len(words):
        raise AssertionError('earlier-parent domain changed')
    return dict(n=n,d=d,parents=parents,base=base,codes=codes,labels=labels,
        words=words,matrix=matrix,threshold=threshold,domain=domain,
        domain_energy=domain_energy,semantic=semantic)


def chosen_field(case,triple):
    output=np.column_stack([((code>>case['codes'])&1) for code in triple])
    if np.any(output.sum(axis=1)%2!=case['labels']):raise AssertionError('parity changed')
    codes=output@np.asarray((1,2,4));words=case['base']|(codes<<17)
    _,matrix=features(words.astype(np.uint64),20)
    return output,words,matrix


def repair_parents(case,bare):
    energy=energy_grid(case['semantic'],np.asarray(bare,dtype=np.int64))
    domain=case['domain_energy'];outside=domain>0
    weight=max(0,int(np.max((domain[outside]-energy[outside])//domain[outside])))
    q=tuple(int(a)+weight*b for a,b in zip(bare,case['domain']))
    return q,exact_audit(case['semantic'],q)


def quotient_selected(case,output,q):
    """Metadata proposes aliases only; final full-cube oracle certifies them."""
    raw=np.arange(2048,dtype=np.int64)
    state=np.column_stack((case['parents'][:,8:],output))[raw&255]
    bits=np.column_stack((((raw[:,None]>>np.arange(11))&1),state))
    x=(1+bits@np.asarray(LEFT))%4096;y=1+bits[:,:11]@np.asarray(RIGHT)
    if np.any(x*y%4096!=1) or len(set(map(int,y)))!=2048:
        raise AssertionError('relabeled field misses unit pairs')
    mask=(1<<len(bits))-1;groups={};aliases=[]
    for i in range(23):
        signature=int.from_bytes(np.packbits(bits[:,i],bitorder='little').tobytes(),'little')
        if signature in (0,mask):aliases.append((None,int(signature!=0),0));continue
        key=min(signature,signature^mask)
        if key not in groups:groups[key]=len(groups)
        complement=int(signature!=key);aliases.append((groups[key],complement,1-2*complement))
    n=len(groups)
    if any(aliases[i][0]!=i for i in range(11)):raise AssertionError('raw controller collapsed')
    c,linear,pairs=_zero_auxiliary_terms(q,20);nodes=(*range(8),*range(11,23))
    full_linear=[0]*23
    for i,v in enumerate(linear):full_linear[nodes[i]]=v
    full_pairs={(nodes[i],nodes[j]):v for (i,j),v in pairs.items()}
    full=tuple(_zero_auxiliary_vector(c,full_linear,full_pairs))
    decoders=[]
    for weights in (LEFT,(*RIGHT,*([0]*12))):
        offset=1;new=[0]*n
        for weight,(index,base,sign) in zip(weights,aliases):
            offset+=int(weight)*base
            if index is not None:new[index]+=int(weight)*sign
        decoders.append((offset%4096,tuple(v%4096 for v in new)))
    leaf=dict(modulus=4096,target=1,variables=n,source_variables=23,
        source_is_shared_resynthesized_cell=True,aliases=aliases,
        parent_relabeling_source_variables=23,auxiliary_bits=sum(not a and not b for a,b in zip(decoders[0][1],decoders[1][1])),
        left_offset=decoders[0][0],left_weights=decoders[0][1],right_offset=decoders[1][0],right_weights=decoders[1][1],
        coefficients=restrict_coefficients(full,aliases,n),interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
        construction_type='finite_terminal_relabeling_then_selected_alias_restriction')
    # Remove the three completely free high-controller coordinates only in
    # the local oracle. They remain in the reported physical leaf count.
    local_nodes=(*range(8),*range(11,n));lc,ll,lp=_zero_auxiliary_terms(leaf['coefficients'],n)
    if any(ll[i] or any(v for pair,v in lp.items() if i in pair) for i in (8,9,10)):
        raise AssertionError('high controller entered cell polynomial')
    inverse={at:i for i,at in enumerate(local_nodes)}
    local_q=tuple(_zero_auxiliary_vector(lc,[ll[i] for i in local_nodes],
        {(inverse[i],inverse[j]):v for (i,j),v in lp.items() if v}))
    prefix=((np.arange(256)[:,None]>>np.arange(8))&1)
    states=((np.arange(1<<(n-11))[:,None]>>np.arange(n-11))&1)
    left=(leaf['left_offset']+(prefix@np.asarray(leaf['left_weights'][:8]))[:,None]+
        (states@np.asarray(leaf['left_weights'][11:]))[None,:])%4096
    right=(leaf['right_offset']+(prefix@np.asarray(leaf['right_weights'][:8]))[:,None]+
        (states@np.asarray(leaf['right_weights'][11:]))[None,:])%4096
    # New raw variables can be complemented. Recover their selected rows
    # and states from the complete old witness field, not guessed indices.
    new_bits=np.zeros((2048,n),dtype=np.int64)
    for old,(index,base,sign) in enumerate(aliases):
        if index is not None:new_bits[:,index]=(bits[:,old]-base)*sign
    new_raw=new_bits[:,:8]@np.asarray([1<<i for i in range(8)])
    new_codes=new_bits[:,11:]@np.asarray([1<<i for i in range(n-11)])
    initial=np.full(256,-1,dtype=np.int64)
    for rawcode,code in zip(new_raw,new_codes):
        if initial[rawcode] not in (-1,code):raise AssertionError('carrier depends on high bits')
        initial[rawcode]=code
    oracle=split_geometry(8,n-11,left*right%4096==1,initial)
    oracle['known_coefficients']=local_q
    exact_audit(oracle,local_q)
    return leaf,oracle,local_nodes


def polish_quotient(leaf,oracle,nodes,env,seconds):
    oracle.update(soft_memory_gib=2,lp_time_slice=1)
    force_only_semantically_implied_majorities(oracle)
    telemetry=dict(LPs=0,full_cube_oracles=0,separated_rows=0)
    cone=LazyCone(oracle,env,telemetry)
    cone.add(selected_words(oracle,oracle['initial']))
    cone.add(np.linspace(0,(1<<oracle['n'])-1,2048,dtype=np.uint64))
    try:
        recovered=recover(oracle,cone,oracle['initial'],np.asarray(oracle['known_coefficients'],dtype=float),time.monotonic()+seconds)
    finally:cone.model.dispose()
    if recovered is not None:
        q,audit=recovered;c,ll,lp=_zero_auxiliary_terms(q,oracle['n']);linear=[0]*leaf['variables']
        for i,v in enumerate(ll):linear[nodes[i]]=v
        leaf=dict(leaf,coefficients=tuple(_zero_auxiliary_vector(c,linear,{(nodes[i],nodes[j]):v for (i,j),v in lp.items()})),cell_audit=audit)
    return leaf,telemetry


def run(output,seconds=120,part=0,parts=1,refine_seconds=6,control=False):
    import gurobipy as gp
    geometry=functional_geometry();fields=canonical_relabelings();started=time.monotonic();deadline=started+seconds
    baseline=geometry['semantic']['known_coefficients']
    score=lambda n,q:(n,max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)))
    best_score=score(23,baseline)
    report=dict(format='cryptoqubo.dyadic-terminal-relabeling.v1',status='unknown',control=control,
        family_count=len(fields),part=part,parts=parts,attempted=0,feasible_fields=0,
        integer_fields=0,status_histogram={},trace=[],best_score=best_score,
        public_catalog_mutated=False,uniform_linear_leaf_family_proved=False)
    assigned=[(i,t) for i,t in enumerate(fields) if i%parts==part]
    if control:assigned=[(-1,(170,204,240))]
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('terminal_relabeling_domain_LP',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1
            model.Params.FeasibilityTol=1e-9
            q=model.addMVar(211,lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            model.addConstr(q<=radius);model.addConstr(q>=-radius)
            model.addMConstr(geometry['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,geometry['threshold'].astype(float))
            chosen=None
            for index,triple in assigned:
                if time.monotonic()>=deadline:break
                field,words,zeros=chosen_field(geometry,triple)
                if chosen is not None:model.remove(chosen)
                chosen=model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(256))
                model.setObjective(0);model.Params.TimeLimit=max(.01,min(.5,deadline-time.monotonic()))
                model.optimize();status=int(model.Status);report['attempted']+=1
                hist=report['status_histogram'];hist[str(status)]=hist.get(str(status),0)+1
                if status!=gp.GRB.OPTIMAL:
                    if status==gp.GRB.MEM_LIMIT:break
                    continue
                report['feasible_fields']+=1;values=q.X
                model.setObjective(radius);model.Params.TimeLimit=max(.01,min(.5,deadline-time.monotonic()))
                model.optimize()
                if model.SolCount:values=q.X
                bare=None
                if control:bare=baseline
                else:
                    for candidate in common_denominator_candidates(values,zeros,maximum=10**5,denominator_limit=128):
                        if np.all(geometry['matrix']@np.asarray(candidate)>=geometry['threshold']):bare=candidate;break
                if bare is None:continue
                report['integer_fields']+=1;repaired,audit=repair_parents(geometry,bare)
                leaf,oracle,nodes=quotient_selected(geometry,field,repaired)
                leaf,telemetry=polish_quotient(leaf,oracle,nodes,env,min(refine_seconds,max(.01,deadline-time.monotonic())))
                proposal_score=score(leaf['variables'],leaf['coefficients'])
                item=dict(index=index,truth_codes=triple,score=proposal_score,polish=telemetry)
                report['trace'].append(item)
                if proposal_score<best_score or control:
                    leaf['verification']=verify_shared_leaf(leaf)
                    if leaf['auxiliary_bits']:
                        indices=tuple(i for i,(a,b) in enumerate(zip(leaf['left_weights'],leaf['right_weights'])) if not a and not b)
                        leaf=activate_low_prefix_carriers(leaf,indices)
                    leaf['metrics']=metrics(leaf)
                    if leaf['auxiliary_bits']:raise AssertionError('unreported genuine auxiliary')
                    report['best_certificate']=leaf;report['winning_truth_codes']=triple
                    report['status']='verified_control' if control else 'verified_improvement'
                    best_score=proposal_score;report['best_score']=best_score
                    atomic_json(output,report)
                if report['attempted']%25==0:atomic_json(output,report)
    report.update(seconds=time.monotonic()-started,assigned_fields=len(assigned),
        assigned_family_completed=report['attempted']==len(assigned),numeric_exclusions_not_exact_UNSAT=True)
    atomic_json(output,report)
    print({k:report[k] for k in ('status','attempted','feasible_fields','integer_fields','best_score','seconds')},flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120);p.add_argument('--part',type=int,default=0)
    p.add_argument('--parts',type=int,default=1);p.add_argument('--refine-seconds',type=float,default=6)
    p.add_argument('--control',action='store_true');a=p.parse_args()
    if not 0<=a.part<a.parts or a.seconds<=0 or a.refine_seconds<=0:p.error('positive bounded budgets and valid partition required')
    run(a.output,a.seconds,a.part,a.parts,a.refine_seconds,a.control)
