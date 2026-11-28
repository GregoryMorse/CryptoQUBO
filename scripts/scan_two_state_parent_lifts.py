#!/usr/bin/env python3
"""Seed a two-half-state radix lift with a verified small AND/majority gate.

For U fixed by a zero-auxiliary technology cell, V=H xor U is determined
arithmetically. Unbounded LP tests the conditional separator; integer domain
repair and complete physical-cube audits are required for a reported leaf.
This is a finite parent-chart grammar, not an exhaustive search of all leaves.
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
from scripts.scan_affine_parent_state_lifts import parent_seed,lift_frame
from scripts.search_aggregate_inverse_radix import residual_radix_case,known_small_source,signed_majority_polynomial,embed
from scripts.search_free_parent_semantic_cell import energy_grid,LazyCone,recover
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import restrict_coefficients


def gate_polynomial(n,inputs,output,mask):
    if len(inputs)==3:return signed_majority_polynomial(n,inputs,output,mask)
    if len(inputs)!=2:raise ValueError('only independently verified AND2/majority3 cells')
    a,b=inputs;linear=[0]*n;linear[output]=3
    q=_zero_auxiliary_vector(0,linear,{tuple(sorted((a,b))):1,
        tuple(sorted((a,output))):-2,tuple(sorted((b,output))):-2})
    flips={i:(mask>>j)&1 for j,i in enumerate(inputs)}
    return restrict_coefficients(q,tuple((i,flips.get(i,0),1-2*flips.get(i,0)) for i in range(n)),n)


def two_state_frame(parent,q,audit):
    one=lift_frame(parent,q,audit);p,k=one['p'],parent['s'];n=p+k+2
    base=one['words'][::2];raw=one['raw'];codes=one['codes']
    words=np.repeat(base,2)+np.tile(np.asarray((0,1<<(n-1)),dtype=np.uint64),len(base))
    _,a=features(base,n)
    parent_q=restrict_coefficients(q,tuple((i if i<parent['p'] else i+1,0,1)
                                        for i in range(parent['n'])),n)
    return dict(n=n,p=p,k=k,raw=raw,codes=codes,base=base,words=words,
                input_bits=a[:,:p+k].astype(np.int64),parent_domain=tuple(parent_q),
                candidate_count=1<<k)


def technology_seeds(frame,mode):
    raw=tuple(range(frame['p']));new=raw[-1]
    preferred=(0,1,new)
    triples=[preferred]+[t for t in itertools.combinations(raw,3) if t!=preferred]
    if mode=='common_pair':triples=[preferred];pairs=[]
    elif mode=='new_raw':
        triples=[t for t in triples if new in t];pairs=[(i,new) for i in raw[:-1]]
    elif mode=='all_raw':pairs=list(itertools.combinations(raw,2))
    else:raise ValueError('known bounded technology-seed mode required')
    seen=set()
    for inputs in [*triples,*pairs]:
        for mask in range(1<<len(inputs)):
            bits=frame['input_bits'][:,inputs]^np.asarray([(mask>>j)&1 for j in range(len(inputs))])
            truth=bits.sum(axis=1)>=2 if len(inputs)==3 else np.all(bits,axis=1)
            # U,V can both be complemented without changing T(U+V) modulo2T.
            key=min(truth.tobytes(),(~truth).tobytes())
            if key in seen:continue
            seen.add(key)
            yield dict(inputs=inputs,mask=mask,truth=truth)


def conditional_words(frame,seed):
    return frame['words']+(np.repeat(seed['truth'].astype(np.uint64),2)<<(frame['n']-2))


def high_carry_tables(parent,frame):
    period=1<<(parent['r']-6)
    child=residual_radix_case(parent['r']+1,(*parent['radix_units'],period,period))
    old_bits=parent['state_bits'][frame['codes']]
    labels=child['labels'][frame['raw']]
    tables=[]
    for mask in range(frame['candidate_count']):
        lifted=np.asarray([w+period*((mask>>i)&1) for i,w in enumerate(parent['radix_units'])])
        difference=(labels-old_bits@lifted)%(2*period)
        if not np.all((difference==0)|(difference==period)):raise AssertionError('high carry is not Boolean')
        tables.append(difference==period)
    return tables


def candidate_case(parent,frame,seed,mask,carry):
    period=1<<(parent['r']-6)
    weights=tuple(w+period*((mask>>i)&1) for i,w in enumerate(parent['radix_units']))+(period,period)
    case=residual_radix_case(parent['r']+1,weights)
    words=conditional_words(frame,seed)
    correct=np.repeat(carry^seed['truth'],2)==np.tile((False,True),len(carry))
    selected=words[correct];initial=case['initial'].copy()
    for word in selected:
        row=int(word)&((1<<case['p'])-1);code=int(word)>>case['p']
        if not case['valid'][row,code]:raise AssertionError('technology lift creates a false zero')
        initial[row]=code
    domain=np.asarray(frame['parent_domain'])+np.asarray(gate_polynomial(
        case['n'],seed['inputs'],case['n']-2,seed['mask']))
    values=energy_grid(case,domain)
    if np.any(values<0) or int((values==0).sum())!=len(words):
        raise AssertionError('technology domain does not match every conditional word')
    case.update(initial=initial,domain_coefficients=tuple(map(int,domain)),domain_energy=values,
        active_domain=values==0,soft_memory_gib=1.5,lp_time_slice=1,
        no_old_parent_meanings_prescribed=False)
    return case,words,correct


def run(output,parent_r=10,mode='all_raw',seconds=120,polish_seconds=8):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    parent,q,audit=parent_seed(parent_r);frame=two_state_frame(parent,q,audit)
    seeds=list(technology_seeds(frame,mode));carries=high_carry_tables(parent,frame)
    report=dict(format='cryptoqubo.technology-two-state-parent-lifts.v1',status='running',
        parent_r=parent_r,child_r=parent_r+1,mode=mode,tested=0,
        candidate_count=len(seeds)*frame['candidate_count'],technology_seeds=len(seeds),
        target_legacy_variables=2*parent_r+parent['s']+4,trace=[],certificates=[],
        LPs=0,full_cube_oracles=0,separated_rows=0,
        public_catalog_mutated=False,uniform_linear_family_proved=False,
        numerical_infeasibility_not_exact_UNSAT=True)
    atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for gate_index,seed in enumerate(seeds):
            if time.monotonic()>=deadline:break
            words=conditional_words(frame,seed);_,matrix=features(words,frame['n'])
            if matrix.size*8>16*(1<<20):raise ValueError('conditional matrix exceeds memory budget')
            with gp.Model('technology_seeded_parent_high_carry',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1.5
                model.Params.FeasibilityTol=1e-9
                variables=model.addMVar(matrix.shape[1],lb=-gp.GRB.INFINITY)
                lower=model.addMConstr(matrix.astype(float),variables,gp.GRB.GREATER_EQUAL,np.zeros(len(words)))
                upper=model.addMConstr(matrix.astype(float),variables,gp.GRB.LESS_EQUAL,np.full(len(words),gp.GRB.INFINITY))
                model.setObjective(0)
                for mask,carry in enumerate(carries):
                    if time.monotonic()>=deadline:break
                    correct=np.repeat(carry^seed['truth'],2)==np.tile((False,True),len(carry))
                    lower.RHS=(~correct).astype(float);upper.RHS=np.where(correct,0.,gp.GRB.INFINITY)
                    model.Params.TimeLimit=max(.01,min(2.,deadline-time.monotonic()))
                    model.optimize();report['LPs']+=1;report['tested']+=1
                    row=dict(gate_index=gate_index,inputs=seed['inputs'],mask=seed['mask'],
                        lift_mask=mask,numeric_status=int(model.Status))
                    if model.SolCount:
                        case,conditional,checked=candidate_case(parent,frame,seed,mask,carry)
                        if not np.array_equal(correct,checked):raise AssertionError('master and arithmetic disagree')
                        known=known_small_source(case)
                        if known is not None and not np.any(matrix[correct]@np.asarray(known)):
                            case['known_coefficients']=known
                        cone=LazyCone(case,env,report);cone.add(conditional)
                        try:point=recover(case,cone,case['initial'],variables.X.copy(),
                                          min(deadline,time.monotonic()+polish_seconds))
                        finally:cone.model.dispose()
                        if point is not None:
                            integer,child_audit=point
                            child_audit.update(all_old_parent_meanings_released=False,
                                parent_chart_and_first_technology_output_seeded=True)
                            leaf=embed(case,integer,child_audit)
                            leaf.update(no_old_parent_meanings_prescribed=False,
                                construction_type='technology_seeded_two_half_state_parent_lift',
                                parent_r=parent_r,parent_lift_mask=mask,
                                first_state_technology_cell=dict(inputs=seed['inputs'],mask=seed['mask']))
                            report['certificates'].append(leaf)
                            row.update(status='verified_sat',metrics=leaf['metrics'])
                        else:row['status']='integer_recovery_unknown'
                    else:row['status']='numeric_infeasible_seeded_chart' if model.Status==gp.GRB.INFEASIBLE else 'unknown'
                    report['trace'].append(row)
                    if row['status']=='verified_sat':atomic_json(output,report)
            if gate_index%8==0:atomic_json(output,report)
    report.update(status='complete' if report['tested']==report['candidate_count'] else 'partial',
        seconds=time.monotonic()-started,outcomes=dict(Counter(r['status'] for r in report['trace'])),
        scope='fixed parent ALLzero chart, every high-bit weight lift, and specified finite technology seeds only')
    atomic_json(output,report)
    print(dict(status=report['status'],parent_r=parent_r,tested=report['tested'],
               outcomes=report['outcomes'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--parent-r',type=int,default=10);p.add_argument('--mode',choices=('common_pair','new_raw','all_raw'),default='all_raw')
    p.add_argument('--seconds',type=float,default=120);p.add_argument('--polish-seconds',type=float,default=8)
    a=p.parse_args();run(a.output,a.parent_r,a.mode,a.seconds,a.polish_seconds)
