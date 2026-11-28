#!/usr/bin/env python3
"""Jointly encode the quarter carry plus three half states with three bits.

The source group contributes1024*(D+2*parity(M9,M10,F)) modulo4096.
Choose ANY valid three-bit representation, grouped by all16 old group values.
This reduces the selector master to16 small categorical choices, rather than
256 independent raw choices or a one-by-one enumeration of65536 truth fields.
Earlier8majority parents remain fixed for initial real-coefficient feasibility;
full-cube integer repair/polish and ALL2048unit pairs are mandatory afterward.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_free_parent_semantic_cell import (
    dyadic_case,split_geometry,energy_grid,exact_audit,selected_words,
    force_only_semantically_implied_majorities,LazyCone,recover,
)
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,RIGHT,folded_bits,PARENT_GATES
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics


LAYOUTS={'quarter_quarter_half':(1,1,2),'three_quarters':(1,1,1),'control':(1,2,2,2)}


def quarter_geometry(layout='quarter_quarter_half',offset=0,granularity='signature',context_nodes=()):
    if layout not in LAYOUTS or offset not in range(4):raise ValueError('supported layout and quarter offset required')
    if granularity not in ('signature','raw','context'):raise ValueError('supported selector granularity required')
    if (len(set(context_nodes))!=len(context_nodes) or any(node not in range(16) for node in context_nodes)
            or len(context_nodes)>3):raise ValueError('at most three distinct existing context signals required')
    if granularity=='context' and not context_nodes:raise ValueError('context mode requires existing signals')
    if layout=='control' and offset:raise ValueError('source control uses offset0')
    raw=((np.arange(256)[:,None]>>np.arange(8))&1).astype(np.int64)
    old=np.asarray([folded_bits(tuple(row)) for row in raw])
    parents=old[:,:16];group=old[:,16:20]@np.asarray((1,2,4,8))
    if set(map(int,group))!=set(range(16)):raise AssertionError('missing group signature')
    labels=np.asarray([((g&1)+2*((g>>1).bit_count()%2)-offset)%4 for g in range(16)])
    weights=LAYOUTS[layout];outputs=len(weights);n=16+outputs
    options={}
    for g in range(16):
        if layout=='control':
            swapped=(g&9)|(((g>>1)&1)<<2)|(((g>>2)&1)<<1)
            options[g]=tuple(dict.fromkeys((g,swapped)))
        else:
            options[g]=tuple(code for code in range(1<<outputs)
                if sum(w*((code>>i)&1) for i,w in enumerate(weights))%4==labels[g])
        if not options[g]:raise AssertionError('group lacks output representation')
    base=parents@np.asarray([1<<i for i in range(16)])
    words=np.concatenate([base|(code<<16) for code in range(1<<outputs)]).astype(np.uint64)
    _,matrix=features(words,n)
    decoded=np.asarray([sum(w*((code>>i)&1) for i,w in enumerate(weights))%4 for code in range(1<<outputs)])
    threshold=(np.repeat(decoded,256)!=np.tile(labels[group],1<<outputs)).astype(np.int64)
    left=(*LEFT[:11],*LEFT[11:19],*(1024*w for w in weights))
    right=(*RIGHT,*([0]*(8+outputs)));left_offset=1+offset*1024
    state_width=8+outputs;states=((np.arange(1<<state_width)[:,None]>>np.arange(state_width))&1)
    x=(left_offset+(raw@np.asarray(left[:8]))[:,None]+(states@np.asarray(left[11:]))[None,:])%4096
    y=1+raw@np.asarray(right[:8])
    initial_codes=np.asarray([options[int(g)][0] for g in group])
    initial=(parents[:,8:]@np.asarray([1<<i for i in range(8)]))+(initial_codes<<8)
    semantic=split_geometry(8,state_width,x*y[:,None]%4096==1,initial)
    linear=[0]*n;pairs={}
    for j,nodes in enumerate(PARENT_GATES[:8]):
        at=8+j;linear[at]+=3
        for i in range(3):
            for k in range(i+1,3):
                key=tuple(sorted((nodes[i],nodes[k])));pairs[key]=pairs.get(key,0)+1
            key=tuple(sorted((nodes[i],at)));pairs[key]=pairs.get(key,0)-2
    domain=tuple(_zero_auxiliary_vector(0,linear,pairs));p=energy_grid(semantic,np.asarray(domain))
    if np.any(p<0) or np.sum(p==0)!=len(words):raise AssertionError('eight-parent domain changed')
    code_states=np.arange(1<<outputs)
    parent_codes=parents[:,8:]@np.asarray([1<<i for i in range(8)])
    expected=semantic['threshold'][np.arange(256)[None,:],parent_codes[None,:]+(code_states[:,None]<<8)].ravel()
    if not np.array_equal(expected,threshold):raise AssertionError('weighted labels differ from inverse semantics')
    if granularity=='signature':selector_keys=group
    elif granularity=='raw':selector_keys=np.arange(256)
    else:
        selector_keys=group.copy()
        for j,node in enumerate(context_nodes):selector_keys|=parents[:,node]<<(4+j)
    signatures=dict(zip(map(int,selector_keys),map(int,group)))
    selector_options={key:options[g] for key,g in signatures.items()}
    return dict(layout=layout,offset=offset,granularity=granularity,context_nodes=context_nodes,
        n=n,outputs=outputs,parents=parents,group=group,
        options=selector_options,selector_keys=selector_keys,selector_signatures=signatures,
        labels=labels,base=base,words=words,matrix=matrix,threshold=threshold,
        semantic=semantic,domain=domain,domain_energy=p,left=left,right=right,left_offset=left_offset)


def selected_chart(case,selection):
    codes=np.asarray([case['options'][int(g)][selection[int(g)]] for g in case['selector_keys']])
    words=case['base']|(codes<<case.get('base_width',16));_,matrix=features(words.astype(np.uint64),case['n'])
    return codes,words,matrix


def normalize_chart(case,selection,values,env,seconds=5):
    import gurobipy as gp
    codes,words,zeros=selected_chart(case,selection)
    with gp.Model('normalize_quarter_chart_after_feasibility',env=env) as model:
        model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1
        model.Params.TimeLimit=seconds;model.Params.FeasibilityTol=1e-9
        q=model.addMVar(case['matrix'].shape[1],lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
        model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius)
        model.addMConstr(case['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
        model.addMConstr(zeros.astype(float),q,gp.GRB.EQUAL,np.zeros(256));model.optimize()
        if model.SolCount:values=q.X
    candidates=[]
    if case['layout']=='control':
        source=dyadic_case('original')['known_coefficients']
        if not np.any(zeros@np.asarray(source)) and np.all(case['matrix']@np.asarray(source)>=case['threshold']):candidates.append(source)
    candidates.extend(common_denominator_candidates(values,zeros,maximum=10**6,denominator_limit=256))
    for candidate in candidates:
        if np.any(case['matrix']@np.asarray(candidate)<case['threshold']):continue
        e=energy_grid(case['semantic'],np.asarray(candidate));p=case['domain_energy'];outside=p>0
        weight=max(0,int(np.max((p[outside]-e[outside])//p[outside])))
        repaired=tuple(int(a)+weight*b for a,b in zip(candidate,case['domain']))
        audit=exact_audit(case['semantic'],repaired)
        parent_count=case.get('parent_count',8)
        oracle=case['semantic'];oracle['initial']=(case['parents'][:,8:]@np.asarray([1<<i for i in range(parent_count)]))+(codes<<parent_count)
        oracle['known_coefficients']=repaired
        return repaired,audit,oracle
    return None


def polish_and_embed(case,q,audit,oracle,env,seconds=8):
    oracle.update(soft_memory_gib=2,lp_time_slice=1)
    force_only_semantically_implied_majorities(oracle)
    telemetry=dict(LPs=0,full_cube_oracles=0,separated_rows=0)
    cone=LazyCone(oracle,env,telemetry)
    cone.add(selected_words(oracle,oracle['initial']))
    cone.add(np.linspace(0,(1<<oracle['n'])-1,2048,dtype=np.uint64))
    try:point=recover(oracle,cone,oracle['initial'],np.asarray(q,dtype=float),time.monotonic()+seconds)
    finally:cone.model.dispose()
    if point is not None:q,audit=point
    n=case['n']+3;nodes=(*range(8),*range(11,n));c,ll,lp=_zero_auxiliary_terms(q,case['n'])
    linear=[0]*n
    for i,v in enumerate(ll):linear[nodes[i]]=v
    leaf=dict(modulus=4096,target=1,variables=n,auxiliary_bits=0,left_offset=case['left_offset'],right_offset=1,
        left_weights=tuple(map(int,case['left'])),right_weights=tuple(map(int,case['right'])),
        coefficients=tuple(_zero_auxiliary_vector(c,linear,{(nodes[i],nodes[j]):v for (i,j),v in lp.items()})),
        cell_coefficients=q,cell_audit=audit,construction_type='joint_quarter_and_half_state_window',
        source_variables=23,parent_group=tuple(range(case.get('parent_count',8),12)),quarter_offset=case['offset'],
        offset_step=case.get('offset_step',1024),replacement_digit_weights=case.get('digit_weights',LAYOUTS.get(case['layout'])),
        interface='two_overlapping_linear_residue_decoders',
        legacy_disjoint_radix_entry=False,uniform_linear_recurrence_proved=False,
        retained_parent_meanings=case.get('parent_count',8),
        selected_chart_retains_eight_parent_meanings=case.get('parent_count',8)==8)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf,telemetry


def run(output,layout='quarter_quarter_half',offset=0,seconds=45,seed=0,granularity='signature',context_nodes=(),case_override=None):
    import gurobipy as gp
    case=quarter_geometry(layout,offset,granularity,context_nodes) if case_override is None else case_override
    layout=case['layout'];offset=case['offset'];started=time.monotonic()
    report=dict(format='cryptoqubo.dyadic-quarter-window.v1',status='unknown',layout=layout,offset=offset,
        physical_variables=case['n']+3,public_catalog_mutated=False,uniform_linear_leaf_family_proved=False,
        selector_groups=len(case['options']),selector_granularity=case['granularity'],context_nodes=context_nodes,
        retained_parent_meanings=case.get('parent_count',8),offset_step=case.get('offset_step',1024),
        full_group_signatures_seen=len(set(map(int,case['group']))),continuous_coefficients_unbounded=True)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('grouped_ANY_quarter_window',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.TimeLimit=seconds
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.Seed=seed;model.Params.MIPFocus=1
            q=model.addMVar(case['matrix'].shape[1],lb=-gp.GRB.INFINITY);variables=q.tolist();choice={}
            model.addMConstr(case['matrix'].astype(float),q,gp.GRB.GREATER_EQUAL,case['threshold'].astype(float))
            for g,options in case['options'].items():
                if len(options)>1:
                    choice[g]=model.addVars(len(options),vtype=gp.GRB.BINARY)
                    model.addConstr(gp.quicksum(choice[g].values())==1)
                    preferred=0
                    if layout=='quarter_quarter_half':
                        signature=case['selector_signatures'][g]
                        a=int((signature>>1).bit_count()>=2);t=int(case['labels'][signature]);d=t&1;h=t>>1
                        code=a+2*(a^d)+4*(h^(a*(1-d)));preferred=options.index(code)
                    for j in range(len(options)):
                        choice[g][j].Start=int(j==preferred);choice[g][j].VarHintVal=int(j==preferred)
            # Exact output-permutation gauge, not a heuristic restriction.
            if 'permutation_gauge_key' in case:canonical=case['permutation_gauge_key']
            elif layout=='control':canonical=next(g for g,v in case['options'].items() if len(v)>1)
            else:canonical=next(g for g in case['options'] if case['labels'][case['selector_signatures'][g]]==1)
            if canonical is not None:
                for j,v in choice[canonical].items():v.LB=v.UB=int(j==0)
            for row,g in enumerate(map(int,case['selector_keys'])):
                for j,code in enumerate(case['options'][g]):
                    feature=case['matrix'][code*256+row];nz=np.flatnonzero(feature)
                    expression=gp.LinExpr(feature[nz].astype(float).tolist(),[variables[i] for i in nz])
                    if g in choice:model.addGenConstrIndicator(choice[g][j],1,expression,gp.GRB.EQUAL,0)
                    else:model.addConstr(expression==0)
            if layout=='control':q.Start=dyadic_case('original')['known_coefficients']
            model.setObjective(0);model.optimize()
            report.update(numeric_status=int(model.Status),solutions=int(model.SolCount),nodes=float(model.NodeCount),
                binary_selector_variables=sum(len(v) for v in choice.values()),feasibility_seconds=time.monotonic()-started)
            if model.SolCount:
                selection={g:(next(j for j,v in choice[g].items() if v.X>.5) if g in choice else 0) for g in case['options']}
                values=q.X;report['chosen_group_codes']={str(g):case['options'][g][selection[g]] for g in case['options']}
                report['functional_continuous_coefficients']=values.tolist()
            else:selection=None
        if selection is not None:
            point=normalize_chart(case,selection,values,env)
            if point is not None:
                leaf,telemetry=polish_and_embed(case,*point,env)
                report.update(status='verified_control' if layout=='control' else 'verified_sat',best_certificate=leaf,polish=telemetry)
            else:report['status']='integer_recovery_unknown'
    report.update(seconds=time.monotonic()-started,numerical_infeasibility_not_exact_UNSAT=True)
    atomic_json(output,report)
    print(dict(status=report['status'],layout=layout,offset=offset,seconds=report['seconds'],
        numeric_status=report['numeric_status'],metrics=report.get('best_certificate',{}).get('metrics')),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--layout',choices=LAYOUTS,default='quarter_quarter_half');p.add_argument('--offset',type=int,choices=range(4),default=0)
    p.add_argument('--seconds',type=float,default=45);p.add_argument('--seed',type=int,default=0)
    p.add_argument('--granularity',choices=('signature','raw'),default='signature')
    p.add_argument('--context-nodes',type=int,nargs='*',default=())
    # Context is selected explicitly so a requested signal cannot be ignored.
    a=p.parse_args();granularity='context' if a.context_nodes else a.granularity
    run(a.output,a.layout,a.offset,a.seconds,a.seed,granularity,tuple(a.context_nodes))
