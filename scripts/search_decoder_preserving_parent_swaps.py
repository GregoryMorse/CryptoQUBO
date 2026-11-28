#!/usr/bin/env python3
"""Change earlier repeated-weight state charts before adding a high carry.

A controlled exchange of two equal-weight coordinates preserves their decoded
sum exactly, but changes their Boolean functions. Release both gate meanings;
only untouched parent gates define the nonnegative conditional domain. All
allowed domain words get semantic inequalities, not just sampled parent rows.
Unbounded LP feasibility precedes integer recovery and complete cube audits.
"""
from __future__ import annotations
import argparse
from collections import Counter
import itertools
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_aggregate_inverse_radix import residual_radix_case,signed_majority_polynomial,embed,known_small_source
from scripts.search_free_parent_semantic_cell import energy_grid,LazyCone,recover
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,PARENT_GATES


def duplicate_pairs(parent):
    return tuple((a,b) for a,b in itertools.combinations(range(parent['s']),2)
                 if parent['radix_units'][a]==parent['radix_units'][b])


def untouched_domain(parent,mutable):
    p,k=parent['p']+1,parent['s'];n=p+k+1
    required=[i for i,w in enumerate(LEFT[11:20]) if w%parent['modulus']]
    mapping={i:j for j,i in enumerate(required)}
    q=np.zeros(n*(n+1)//2+1,dtype=np.int64);retained=[];released=[]
    for source,column in mapping.items():
        inputs=tuple(node if node<8 else p+mapping[node-8] for node in PARENT_GATES[source])
        if column in mutable or any(node>=p and node-p in mutable for node in inputs):
            released.append(column);continue
        q+=np.asarray(signed_majority_polynomial(n,inputs,p+column))
        retained.append(column)
    return tuple(map(int,q)),tuple(retained),tuple(released)


def frame(parent,source_audit,pair):
    if pair and pair not in duplicate_pairs(parent):raise ValueError('exchange must preserve equal decoder weights')
    period=1<<(parent['r']-6);p,k=parent['p']+1,parent['s']
    case=residual_radix_case(parent['r']+1,(*parent['radix_units'],period))
    domain,retained,released=untouched_domain(parent,pair)
    energies=energy_grid(case,np.asarray(domain))
    if np.any(energies<0):raise AssertionError('remaining parent domain is not nonnegative')
    rows,codes=np.nonzero(energies==0);words=(rows+(codes<<p)).astype(np.uint64)
    _,matrix=features(words,case['n'])
    if matrix.size*8>16*(1<<20):raise ValueError('active domain feature matrix exceeds 16MiB')
    lookup=np.full(1<<case['n'],-1,dtype=np.int32);lookup[words]=np.arange(len(words))
    parents=np.full(1<<parent['p'],-1,dtype=np.int64)
    for word in source_audit['zero_words']:
        raw=word&((1<<parent['p'])-1)
        if parents[raw]!=-1:raise ValueError('this finite seed assumes one known source zero per raw prefix')
        parents[raw]=word>>parent['p']
    if np.any(parents<0):raise AssertionError('source chart omits prefixes')
    raw=np.arange(1<<p,dtype=np.int64);old_codes=parents[raw&((1<<parent['p'])-1)]
    return dict(case=case,parent=parent,pair=pair,period=period,domain_coefficients=domain,
        domain_energy=energies,retained=retained,released=released,words=words,
        rows=rows,codes=codes,matrix=matrix.astype(float),lookup=lookup,
        raw=raw,old_codes=old_codes,candidate_count=1<<k)


def trigger_masks(f,mode):
    new=(f['raw']>>f['parent']['p'])&1
    if not f['pair']:return [('identity_control',np.zeros(len(new),dtype=bool))]
    masks=[('new_raw',new.astype(bool))]
    if mode=='xor_raw':
        masks.extend((f'new_xor_raw{i}',(new^((f['raw']>>i)&1)).astype(bool)) for i in range(f['parent']['p']))
    elif mode!='new_raw':raise ValueError('bounded trigger modes required')
    return masks


def exchanged_codes(f,trigger):
    old=f['old_codes'];changed=old.copy()
    if f['pair']:
        a,b=f['pair'];different=((old>>a)^(old>>b))&1;swap=different&trigger
        changed^=(swap<<a)|(swap<<b)
        weights=np.asarray(f['parent']['radix_units'])
        if not np.array_equal(f['parent']['state_bits'][old]@weights,
                              f['parent']['state_bits'][changed]@weights):
            raise AssertionError('controlled exchange changed the integer decoder sum')
    return changed


def candidate(f,codes,mask):
    parent=f['parent'];period=f['period'];k=parent['s'];p=f['case']['p']
    weights=tuple(w+period*((mask>>i)&1) for i,w in enumerate(parent['radix_units']))+(period,)
    # Only scalar arithmetic is needed for LP labels. Build the complete
    # semantic split cube after a feasible point, not once per LP candidate.
    residual=(f['case']['labels']-parent['state_bits'][codes]@np.asarray(weights[:-1]))%(2*period)
    if not np.all((residual==0)|(residual==period)):raise AssertionError('changed parent chart does not admit a high carry')
    selection=codes+((residual//period)<<k)
    chosen=f['raw'].astype(np.uint64)+(selection.astype(np.uint64)<<p)
    selected_rows=f['lookup'][chosen]
    if np.any(selected_rows<0):raise AssertionError('remaining gates excluded a chosen exchanged zero')
    decoded=f['case']['state_bits'][f['codes']]@np.asarray(weights)%(2*period)
    rhs=(decoded!=f['case']['labels'][f['rows']]).astype(float)
    if np.any(rhs[selected_rows]):raise AssertionError('chosen exchanged zero decodes incorrectly')
    return weights,selection,selected_rows,rhs


def semantic_case(f,weights,selection):
    case=residual_radix_case(f['parent']['r']+1,weights)
    if not np.all(case['valid'][np.arange(len(selection)),selection]):raise AssertionError('arithmetic seed coverage failed')
    case.update(initial=selection,domain_coefficients=f['domain_coefficients'],
        domain_energy=f['domain_energy'],active_domain=f['domain_energy']==0,
        soft_memory_gib=1.5,lp_time_slice=1,no_old_parent_meanings_prescribed=False)
    return case


def run(output,parent_r=10,pair=(2,4),mode='xor_raw',seconds=100):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    parent,q,audit=parent_seed(parent_r);f=frame(parent,audit,pair)
    triggers=trigger_masks(f,mode)
    report=dict(format='cryptoqubo.decoder-preserving-parent-exchange.v1',status='running',
        parent_r=parent_r,child_r=parent_r+1,mutable_pair=pair,mode=mode,
        released_state_coordinates=f['released'],retained_state_coordinates=f['retained'],
        active_semantic_rows=len(f['words']),candidate_count=len(triggers)*f['candidate_count'],
        tested=0,trace=[],certificates=[],LPs=0,full_cube_oracles=0,separated_rows=0,
        target_legacy_variables=2*parent_r+parent['s']+3,
        both_mutable_gate_meanings_released=True,public_catalog_mutated=False,
        numerical_negatives_not_exact_UNSAT=True,uniform_linear_family_proved=False)
    atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('exchanged_early_parent_state_chart',env=env) as model:
            model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1.5
            model.Params.FeasibilityTol=1e-9
            variables=model.addMVar(f['matrix'].shape[1],lb=-gp.GRB.INFINITY)
            lower=model.addMConstr(f['matrix'],variables,gp.GRB.GREATER_EQUAL,np.zeros(len(f['words'])))
            upper=model.addMConstr(f['matrix'],variables,gp.GRB.LESS_EQUAL,np.full(len(f['words']),gp.GRB.INFINITY))
            model.setObjective(0)
            for name,trigger in triggers:
                codes=exchanged_codes(f,trigger)
                for mask in range(f['candidate_count']):
                    if time.monotonic()>=deadline:break
                    begin=time.monotonic();weights,selection,zeros,rhs=candidate(f,codes,mask)
                    lower.RHS=rhs
                    ceiling=np.full(len(rhs),gp.GRB.INFINITY);ceiling[zeros]=0;upper.RHS=ceiling
                    model.Params.TimeLimit=max(.01,min(2.,deadline-time.monotonic()));model.optimize()
                    report['LPs']+=1;report['tested']+=1
                    row=dict(trigger=name,lift_mask=mask,numeric_status=int(model.Status),seconds=time.monotonic()-begin)
                    if model.SolCount:
                        case=semantic_case(f,weights,selection);values=variables.X.copy()
                        known=known_small_source(case)
                        if known is not None and not np.any(f['matrix'][zeros]@np.asarray(known)):
                            case['known_coefficients']=known
                        cone=LazyCone(case,env,report);cone.add(f['words'])
                        try:point=recover(case,cone,selection,values,min(deadline,time.monotonic()+10))
                        finally:cone.model.dispose()
                        if point is not None:
                            integer,child_audit=point
                            child_audit.update(all_old_parent_meanings_released=False,
                                mutable_pair_released=pair,untouched_parent_states_retained=f['retained'])
                            leaf=embed(case,integer,child_audit)
                            leaf.update(construction_type='decoder_preserving_controlled_parent_exchange',
                                parent_r=parent_r,parent_lift_mask=mask,exchanged_state_pair=pair,
                                exchange_trigger=name,no_old_parent_meanings_prescribed=False)
                            report['certificates'].append(leaf);row.update(status='verified_sat',metrics=leaf['metrics'])
                        else:row['status']='integer_recovery_unknown'
                    else:row['status']='numeric_infeasible_exchanged_chart' if model.Status==gp.GRB.INFEASIBLE else 'unknown'
                    report['trace'].append(row)
                    if mask%32==0 or row['status']=='verified_sat':atomic_json(output,report)
                if time.monotonic()>=deadline:break
    report.update(status='complete' if report['tested']==report['candidate_count'] else 'partial',
        seconds=time.monotonic()-started,outcomes=dict(Counter(r['status'] for r in report['trace'])),
        scope='specified controlled equal-weight exchanges, unbounded LP with untouched parents retained; not all radix charts')
    atomic_json(output,report)
    print(dict(status=report['status'],parent_r=parent_r,pair=pair,tested=report['tested'],
        outcomes=report['outcomes'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--parent-r',type=int,default=10);p.add_argument('--pair',type=int,nargs='*',default=(2,4))
    p.add_argument('--mode',choices=('new_raw','xor_raw'),default='xor_raw');p.add_argument('--seconds',type=float,default=100)
    a=p.parse_args()
    if len(a.pair) not in (0,2):raise ValueError('zero or two exchanged state indices required')
    run(a.output,a.parent_r,tuple(a.pair),a.mode,a.seconds)
