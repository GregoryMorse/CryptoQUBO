#!/usr/bin/env python3
"""Whole residual-state radix recoding, with no prescribed majority chart.

For r<=12 the affine singleton inverse approximation is exact modulo64.
The residual is encoded by mixed64-adic digits, not the old12state meanings.
Every raw prefix selects ANY valid representation jointly with a real quadratic
separator. Only intrinsically forced signed-majority fields may be factored;
their domain penalty vanishes on ALL valid representations, so this reduction
is equivalent to unrestricted feasibility for the specified decoder alphabet.
Full integer local and physical audits are mandatory before reporting SAT.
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
from scripts.search_free_parent_semantic_cell import (
    split_geometry,energy_grid,exact_audit,selected_words,LazyCone,recover,
)
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,PARENT_GATES
from sat_qubo.shared_inverse_leaf import restrict_coefficients,verify_shared_leaf,metrics
from sat_qubo.modular_cache import _zero_auxiliary_vector,_zero_auxiliary_terms


BASE=(39,6,4,24,48,32)


def signed_majority_polynomial(n,inputs,output,mask=0):
    linear=[0]*n;linear[output]=3;pairs={}
    for i,j in itertools.combinations(inputs,2):pairs[i,j]=1
    for i in inputs:pairs[i,output]=-2
    q=_zero_auxiliary_vector(0,linear,pairs)
    flips={i:(mask>>j)&1 for j,i in enumerate(inputs)}
    return restrict_coefficients(q,tuple((i,flips.get(i,0),1-2*flips.get(i,0)) for i in range(n)),n)


def factor_only_intrinsic_signed_majorities(case):
    domain=np.zeros(case['coefficient_count'],dtype=np.int64);gates=[]
    for bit in range(case['s']):
        one=np.any(case['valid']&(case['state_bits'][:,bit]!=0)[None,:],axis=1)
        zero=np.any(case['valid']&(case['state_bits'][:,bit]==0)[None,:],axis=1)
        if not np.all(one^zero):continue
        found=False
        for inputs in itertools.combinations(range(case['p']),3):
            for mask in range(8):
                truth=np.sum(case['raw_bits'][:,inputs]^np.asarray([(mask>>j)&1 for j in range(3)]),axis=1)>=2
                if not np.array_equal(one,truth):continue
                domain+=np.asarray(signed_majority_polynomial(case['n'],inputs,case['p']+bit,mask))
                gates.append(dict(state_bit=bit,raw_inputs=inputs,input_complement_mask=mask))
                found=True;break
            if found:break
    values=energy_grid(case,domain)
    if np.any(values<0) or np.any(values[case['valid']]):raise AssertionError('intrinsic factor excluded valid codes')
    case.update(domain_coefficients=tuple(map(int,domain)),domain_energy=values,
        active_domain=values==0,semantic_forced_majorities=gates)
    return case


def aggregate_case(r=12,extras=(52,16),offset=0):
    if r not in range(7,13) or len(extras)>3:raise ValueError('bounded r7to12 and at most3extra digits required')
    period=1<<(r-6)
    weights=tuple(w%period for w in BASE[:r-6])+tuple(w%period for w in extras)
    case=residual_radix_case(r,weights,offset)
    case['extras']=tuple(extras)
    return factor_only_intrinsic_signed_majorities(case)


def residual_radix_case(r,weights,offset=0):
    """Arithmetic geometry for a finite, custom nonzero residual alphabet.

    This proves coverage, not quadratic exposability. Its independent cube
    guard applies before allocating any state tables.
    """
    if r not in range(7,13):raise ValueError('finite arithmetic audit limited to r7to12')
    modulus=1<<r;period=1<<(r-6);p=r-4
    if offset not in range(period):raise ValueError('residual offset outside period')
    weights=tuple(int(w)%period for w in weights)
    if any(w==0 for w in weights):raise ValueError('zero-weight hidden auxiliaries are forbidden')
    if len(weights)<r-6 or p+len(weights)>20:raise ValueError('bounded complete residual alphabet required')
    raw=((np.arange(1<<p)[:,None]>>np.arange(p))&1).astype(np.int64)
    raw_weights=tuple(pow(1+(1<<(i+1)),-1,modulus)-1 for i in range(r-1))
    y=1+raw@np.asarray([1<<(i+1) for i in range(p)])
    residual=(np.asarray([pow(int(value),-1,modulus) for value in y])-1-raw@np.asarray(raw_weights[:p]))%modulus
    if np.any(residual%64):raise AssertionError('singleton approximation is not exact modulo64')
    labels=(residual//64-offset)%period
    s=len(weights);states=((np.arange(1<<s)[:,None]>>np.arange(s))&1).astype(np.int64)
    decoded=states@np.asarray(weights)%period;valid=labels[:,None]==decoded[None,:]
    if not np.all(valid.sum(axis=1)==1<<(len(weights)-(r-6))):raise ValueError('alphabet failed uniform coverage')
    case=split_geometry(p,s,valid,valid.argmax(axis=1))
    left=(*raw_weights,*(64*w for w in weights));right=(*[1<<(i+1) for i in range(r-1)],*([0]*s))
    # Scalar audit of every unit includes the three free high lifts; no
    # derivative assumption or sampled coverage is substituted for this check.
    for word in range(1<<(r-1)):
        unit=1+sum(((word>>i)&1)*(1<<(i+1)) for i in range(r-1))
        encoded=(1+64*offset+sum(((word>>i)&1)*raw_weights[i] for i in range(r-1))
            +64*int(labels[word&((1<<p)-1)]))%modulus
        if encoded!=pow(unit,-1,modulus):raise AssertionError('free high lift identity failed')
    case.update(r=r,modulus=modulus,radix_units=weights,extras=(),offset=offset,
        left=left,right=right,left_offset=1+64*offset,right_offset=1,labels=labels,
        physical_variables=r-1+s,legacy_variables=2*(r-1)+s+2,
        coverage=dict(raw_prefixes=1<<p,unit_inverse_pairs=1<<(r-1),high_lifts=8,
            every_unit_scalar_identity_checked=True),no_old_parent_meanings_prescribed=True)
    return case


def known_small_source(case):
    """Optional independently-audited warm start, never a chart restriction."""
    if case['offset']:return None
    modulus=case['modulus'];source_weights=[LEFT[11+i]%modulus//64 for i in range(9)]
    required=[i for i,w in enumerate(source_weights) if w]
    if len(required)!=case['s']:return None
    remaining=list(range(case['s']));mapping={}
    for i in required:
        matches=[j for j in remaining if case['radix_units'][j]==source_weights[i]]
        if not matches:return None
        mapping[i]=matches[0];remaining.remove(matches[0])
    q=np.zeros(case['coefficient_count'],dtype=np.int64)
    for i in required:
        inputs=tuple(node if node<8 else case['p']+mapping[node-8] for node in PARENT_GATES[i])
        if any(node>=case['p'] and node<8 for node in PARENT_GATES[i]):return None
        q+=np.asarray(signed_majority_polynomial(case['n'],inputs,case['p']+mapping[i]))
    try:exact_audit(case,tuple(map(int,q)))
    except ValueError:return None
    return tuple(map(int,q))


def duplicated_counter_control():
    raw=((np.arange(8)[:,None]>>np.arange(3))&1);states=((np.arange(8)[:,None]>>np.arange(3))&1)
    counts=raw.sum(axis=1);decoded=states@np.asarray((1,2,2))
    case=split_geometry(3,3,counts[:,None]==decoded[None,:],counts%2+2*(counts//2))
    amplitudes=(-1,-1,-1,1,2,0);linear=[a*a for a in amplitudes];linear[-1]+=1
    q=_zero_auxiliary_vector(0,linear,{(i,j):2*amplitudes[i]*amplitudes[j] for i,j in itertools.combinations(range(6),2)})
    case['known_coefficients']=tuple(q);exact_audit(case,q)
    return case


def embed(case,q,audit):
    n=case['physical_variables'];p=case['p'];nodes=(*range(p),*range(p+3,n))
    c,l,pairs=_zero_auxiliary_terms(q,case['n']);linear=[0]*n
    for i,value in enumerate(l):linear[nodes[i]]=value
    leaf=dict(modulus=case['modulus'],target=1,variables=n,auxiliary_bits=0,
        left_offset=case['left_offset'],right_offset=1,left_weights=case['left'],right_weights=case['right'],
        coefficients=tuple(_zero_auxiliary_vector(c,linear,{(nodes[i],nodes[j]):v for (i,j),v in pairs.items()})),
        cell_coefficients=tuple(q),cell_audit=audit,legacy_disjoint_radix_entry=False,
        interface='two_overlapping_linear_residue_decoders',construction_type='whole_aggregate_inverse_radix',
        source_variables={7:7,8:9,9:12,10:15,11:19,12:23}[case['r']],
        equivalent_legacy_variables=case['legacy_variables'],coverage=case['coverage'],
        no_old_parent_meanings_prescribed=True,uniform_linear_recurrence_proved=False)
    leaf['verification']=verify_shared_leaf(leaf);leaf['metrics']=metrics(leaf)
    return leaf


def run(output,r=12,extras=(52,16),offset=0,seconds=30,control=False):
    import gurobipy as gp
    case=duplicated_counter_control() if control else aggregate_case(r,extras,offset)
    known=case.get('known_coefficients') if control else known_small_source(case)
    started=time.monotonic();deadline=started+seconds
    report=dict(format='cryptoqubo.aggregate-inverse-radix.v1',status='unknown',r=r,extras=extras,offset=offset,
        control=control,LPs=0,full_cube_oracles=0,separated_rows=0,public_catalog_mutated=False,
        no_old_parent_meanings_prescribed=True,uniform_linear_family_proved=False,
        intrinsic_majority_factors=case.get('semantic_forced_majorities',[]))
    if not control:report.update(physical_variables=case['physical_variables'],legacy_variables=case['legacy_variables'],radix_units=case['radix_units'])
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('whole_residual_ANY_representatives',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1.5;model.Params.Seed=0
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1
            q=model.addMVar(case['coefficient_count'],lb=-gp.GRB.INFINITY);variables=q.tolist()
            active=case.get('active_domain',np.ones(case['valid'].shape,dtype=bool))
            rows,states=np.nonzero(active);words=(rows+(states<<case['p'])).astype(np.uint64)
            chunk=8192
            if chunk*case['coefficient_count']*9>16*(1<<20):raise ValueError('feature chunk exceeds memory budget')
            for start in range(0,len(words),chunk):
                _,a=features(words[start:start+chunk],case['n'])
                model.addMConstr(a.astype(float),q,gp.GRB.GREATER_EQUAL,
                    case['threshold'][rows[start:start+chunk],states[start:start+chunk]].astype(float))
            choice={};options={};preferred=case['initial'].copy()
            if known is not None:
                e=energy_grid(case,np.asarray(known));preferred=np.where(case['valid'],e,np.inf).argmin(axis=1)
                q.Start=known
            for row in range(len(case['raw_bits'])):
                options[row]=tuple(map(int,np.flatnonzero(case['valid'][row])))
                if len(options[row])>1:
                    choice[row]=model.addVars(len(options[row]),vtype=gp.GRB.BINARY)
                    model.addConstr(gp.quicksum(choice[row].values())==1)
                    for j,code in enumerate(options[row]):choice[row][j].Start=int(code==preferred[row])
                for j,code in enumerate(options[row]):
                    _,a=features(np.asarray([row+(code<<case['p'])],dtype=np.uint64),case['n']);nz=np.flatnonzero(a[0])
                    expression=gp.LinExpr(a[0,nz].astype(float).tolist(),[variables[i] for i in nz])
                    if row in choice:model.addGenConstrIndicator(choice[row][j],1,expression,gp.GRB.EQUAL,0)
                    else:model.addConstr(expression==0)
            model.setObjective(0);model.Params.TimeLimit=max(.1,deadline-time.monotonic());model.optimize()
            report.update(numeric_status=int(model.Status),solutions=int(model.SolCount),nodes=float(model.NodeCount),
                active_domain_rows=len(words),valid_representation_count=int(case['valid'].sum()),
                binary_selectors=sum(len(v) for v in choice.values()),master_memory_gib=float(model.MaxMemUsed))
            if known is not None and model.Status==gp.GRB.INFEASIBLE:raise AssertionError('master excluded audited warm source')
            if model.SolCount:
                selection=np.asarray([options[row][next(j for j,v in choice[row].items() if v.X>.5)]
                    if row in choice else options[row][0] for row in options])
                values=q.X;report.update(selected_codes=selection.tolist(),continuous_coefficients=values.tolist())
            else:selection=None
        if selection is not None:
            case.update(initial=selection,soft_memory_gib=2,lp_time_slice=1)
            # Only use a warm source for recovery if it respects the chosen
            # zero equations; otherwise an unrelated point could mask a bug.
            chosen=selected_words(case,selection);_,zero=features(chosen,case['n'])
            if known is not None and not np.any(zero@np.asarray(known)):case['known_coefficients']=known
            elif 'known_coefficients' in case:del case['known_coefficients']
            cone=LazyCone(case,env,report);cone.add(chosen);cone.add(words)
            try:point=recover(case,cone,selection,values,time.monotonic()+12)
            finally:cone.model.dispose()
            if point is not None:
                integer,audit=point;report.update(cell_coefficients=integer,cell_audit=audit)
                if control:report['status']='verified_control'
                else:report.update(status='verified_sat',best_certificate=embed(case,integer,audit))
            else:report['status']='integer_recovery_unknown'
    report.update(seconds=time.monotonic()-started,numerical_infeasibility_not_exact_UNSAT=True)
    atomic_json(output,report)
    print(dict(status=report['status'],r=r,extras=extras,numeric_status=report['numeric_status'],
        seconds=report['seconds'],metrics=report.get('best_certificate',{}).get('metrics')),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--r',type=int,default=12);p.add_argument('--extras',type=int,nargs='*',default=(52,16))
    p.add_argument('--offset',type=int,default=0);p.add_argument('--seconds',type=float,default=30)
    p.add_argument('--control',action='store_true');a=p.parse_args()
    run(a.output,a.r,tuple(a.extras),a.offset,a.seconds,a.control)
