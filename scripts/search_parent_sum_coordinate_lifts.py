#!/usr/bin/env python3
"""Recode parent carries as parity/sum coordinates before one high-bit lift.

On a valid majority cell c=Maj(a,b,d), s=a+b+d-2c is Boolean and
c=(a+b+d-s)/2. Rewrite the AFFINE INTEGER decoder with this identity,
including nested cells, rather than just substituting a new truth table.
Only untouched majority relations restrict the conditional LP. Every domain
word receives its decoded inverse inequality; selected representatives receive
zeros. Feasibility precedes coefficient recovery and full integer cube audits.
This finite candidate grammar is not an all-width construction or UNSAT proof.
"""
from __future__ import annotations
import argparse
from collections import Counter
from fractions import Fraction
import itertools
import math
from pathlib import Path
import sys
import time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_decoder_preserving_parent_swaps import untouched_domain
from scripts.search_aggregate_inverse_radix import residual_radix_case,embed,known_small_source
from scripts.search_free_parent_semantic_cell import split_geometry,energy_grid,LazyCone,recover
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,PARENT_GATES


def reconstruction(parent,mutable):
    """Exact rational map from new coordinates back to old cell coordinates."""
    mutable=tuple(mutable);p,k=parent['p']+1,parent['s'];n=p+k+1
    if len(set(mutable))!=len(mutable) or any(i not in range(k) for i in mutable):
        raise ValueError('distinct existing state coordinates required')
    required=[i for i,w in enumerate(LEFT[11:20]) if w%parent['modulus']]
    mapping={source:column for column,source in enumerate(required)}
    expressions=[{i:Fraction(1)} for i in range(n)]
    for source,column in mapping.items():
        if column not in mutable:continue
        result={p+column:Fraction(-1,2)}
        for node in PARENT_GATES[source]:
            old=node if node<8 else p+mapping[node-8]
            for variable,value in expressions[old].items():
                result[variable]=result.get(variable,Fraction(0))+value/2
        expressions[p+column]={i:v for i,v in result.items() if v}
    denominator=math.lcm(*(v.denominator for e in expressions for v in e.values()))
    if denominator>4:raise ValueError('finite one/two-cell grammar exceeded denominator4')
    matrix=np.zeros((n,n),dtype=np.int64)
    for old,e in enumerate(expressions):
        for new,value in e.items():matrix[old,new]=int(value*denominator)
    return matrix,denominator,mapping


def frame(parent,source_audit,mutable):
    mutable=tuple(mutable)
    if len(mutable)>2:raise ValueError('bounded one/two-cell recodings only')
    p,k=parent['p']+1,parent['s'];period=1<<(parent['r']-6)
    baseline=residual_radix_case(parent['r']+1,(*parent['radix_units'],period))
    matrix,denominator,mapping=reconstruction(parent,mutable)
    domain,retained,released=untouched_domain(parent,mutable)
    energies=energy_grid(baseline,np.asarray(domain))
    if np.any(energies<0):raise AssertionError('remaining domain is not nonnegative')
    rows,codes=np.nonzero(energies==0);words=(rows+(codes<<p)).astype(np.uint64)
    _,features_matrix=features(words,baseline['n'])
    if features_matrix.size*8>16*(1<<20):raise ValueError('active feature matrix exceeds16MiB')
    lookup=np.full(1<<baseline['n'],-1,dtype=np.int32);lookup[words]=np.arange(len(words))
    parents=np.full(1<<parent['p'],-1,dtype=np.int64)
    for word in source_audit['zero_words']:
        raw=word&((1<<parent['p'])-1)
        if parents[raw]!=-1:raise ValueError('one verified source representative per raw prefix required')
        parents[raw]=word>>parent['p']
    if np.any(parents<0):raise AssertionError('parent omitted a prefix')
    raw=np.arange(1<<p,dtype=np.int64);old_codes=parents[raw&((1<<parent['p'])-1)]
    old_bits=parent['state_bits'][old_codes];changed=old_codes.copy()
    for source,column in mapping.items():
        if column not in mutable:continue
        inputs=sum((((raw>>node)&1) if node<8 else old_bits[:,mapping[node-8]])
                   for node in PARENT_GATES[source])
        value=inputs-2*old_bits[:,column]
        if np.any((value<0)|(value>1)):raise AssertionError('valid majority did not give a Boolean sum')
        changed=(changed&~(1<<column))|(value<<column)
    return dict(parent=parent,baseline=baseline,period=period,mutable=mutable,
        reconstruction_matrix=matrix,reconstruction_denominator=denominator,
        domain_coefficients=domain,domain_energy=energies,retained=retained,released=released,
        words=words,rows=rows,codes=codes,matrix=features_matrix.astype(float),lookup=lookup,
        raw=raw,old_codes=old_codes,recoded_codes=changed,candidate_count=1<<k)


def candidate(f,mask):
    parent=f['parent'];base=f['baseline'];k=parent['s'];p=base['p'];m=base['modulus'];T=f['period']
    if mask not in range(1<<k):raise ValueError('lift mask outside parent alphabet')
    units=tuple(w+T*((mask>>i)&1) for i,w in enumerate(parent['radix_units']))+(T,)
    original=np.asarray((*base['left'][:p],*(64*w for w in units)),dtype=np.int64)
    numerator=original@f['reconstruction_matrix'];D=f['reconstruction_denominator']
    if np.any(numerator%D):raise AssertionError('integer decoder recoding failed')
    core=(numerator//D)%m
    if np.any(core[p:]==0):return None # never disguise a zero-weight state as a radix
    delta=(base['labels']-parent['state_bits'][f['old_codes']]@np.asarray(units[:-1]))%(2*T)
    if not np.all((delta==0)|(delta==T)):raise AssertionError('parent inverse did not lift by a Boolean carry')
    selected=f['recoded_codes']+((delta//T)<<k)
    chosen=f['raw'].astype(np.uint64)+(selected.astype(np.uint64)<<p)
    zeros=f['lookup'][chosen]
    if np.any(zeros<0):raise AssertionError('retained gates excluded the recoded chart')
    decoded=(1+(base['raw_bits'][f['rows']]@core[:p])+
        (base['state_bits'][f['codes']]@core[p:]))%m
    right=1+base['raw_bits'][f['rows']]@np.asarray(base['right'][:p])
    rhs=(decoded*right%m!=1).astype(float)
    if np.any(rhs[zeros]):raise AssertionError('recoded source representative changed inverse semantics')
    left=tuple(map(int,(*core[:p],*base['left'][p:p+3],*core[p:])))
    return left,selected,zeros,rhs


def semantic_case(f,left,selected):
    """Generic affine decoder: no64-divisibility or uniform-fiber assumption."""
    base=f['baseline'];p,s=base['p'],base['s'];m=base['modulus']
    raw=base['raw_bits'];states=base['state_bits']
    y=1+raw@np.asarray(base['right'][:p])
    labels=(np.asarray([pow(int(v),-1,m) for v in y])-1-raw@np.asarray(left[:p]))%m
    valid=labels[:,None]==(states@np.asarray(left[p+3:])%m)[None,:]
    case=split_geometry(p,s,valid,selected)
    full_raw=((np.arange(1<<(base['r']-1))[:,None]>>np.arange(base['r']-1))&1).astype(np.int64)
    indices=np.arange(len(full_raw))&((1<<p)-1)
    x=(1+full_raw@np.asarray(left[:p+3])+states[selected[indices]]@np.asarray(left[p+3:]))%m
    y=1+full_raw@np.asarray(base['right'][:p+3])
    if np.any(x*y%m!=1):raise AssertionError('three free high lifts did not preserve inverse semantics')
    case.update(r=base['r'],modulus=m,left=left,right=base['right'],left_offset=1,right_offset=1,
        physical_variables=base['physical_variables'],
        legacy_variables=sum(bool(v) for v in left)+sum(bool(v) for v in base['right'])+2,
        coverage=dict(raw_prefixes=1<<p,unit_inverse_pairs=len(full_raw),high_lifts=8,
            every_unit_scalar_identity_checked=True),
        domain_coefficients=f['domain_coefficients'],domain_energy=f['domain_energy'],
        active_domain=f['domain_energy']==0,soft_memory_gib=1.5,lp_time_slice=1,
        no_old_parent_meanings_prescribed=False)
    return case


def sets_to_try(parent,mode):
    if mode=='control':return [()]
    singles=[(i,) for i in range(parent['s'])]
    pairs=list(itertools.combinations(range(parent['s']),2))
    if mode=='single_pair':return singles+pairs
    if mode=='nested_equal':
        return singles+[pair for pair in pairs if parent['radix_units'][pair[0]]==parent['radix_units'][pair[1]] or pair==(0,8)]
    raise ValueError('bounded recoding mode required')


def run(output,parent_r=10,mode='single_pair',seconds=120,grammar=None):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    parent,_,audit=parent_seed(parent_r)
    grammar=grammar or dict(sets=sets_to_try,frame=frame,candidate=candidate,case=semantic_case,
        format='cryptoqubo.parent-sum-coordinate-lifts.v1',label='sum_recoded_states',
        construction='decoder_exact_parent_carry_to_sum_lift',
        scope='specified parent carry-to-sum recodings and binary high-weight lifts; not all radix charts')
    sets=grammar['sets'](parent,mode);label=grammar['label']
    report=dict(format=grammar['format'],status='running',
        parent_r=parent_r,child_r=parent_r+1,mode=mode,candidate_count=len(sets)*(1<<parent['s']),
        tested=0,trace=[],certificates=[],LPs=0,full_cube_oracles=0,separated_rows=0,
        public_catalog_mutated=False,numerical_negatives_not_exact_UNSAT=True,
        uniform_linear_family_proved=False,decoder_rewritten_with_exact_integer_carry_identity=True)
    atomic_json(output,report)
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for mutable in sets:
            if time.monotonic()>=deadline:break
            f=grammar['frame'](parent,audit,mutable)
            with gp.Model('sum_coordinate_inverse_chart',env=env) as model:
                model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=1.5
                model.Params.FeasibilityTol=1e-9
                q=model.addMVar(f['matrix'].shape[1],lb=-gp.GRB.INFINITY)
                lower=model.addMConstr(f['matrix'],q,gp.GRB.GREATER_EQUAL,np.zeros(len(f['words'])))
                upper=model.addMConstr(f['matrix'],q,gp.GRB.LESS_EQUAL,np.full(len(f['words']),gp.GRB.INFINITY))
                model.setObjective(0)
                for mask in range(f['candidate_count']):
                    if time.monotonic()>=deadline:break
                    begin=time.monotonic();point=grammar['candidate'](f,mask);report['tested']+=1
                    row=dict(lift_mask=mask,retained_states=f['retained'],released_states=f['released'])
                    row[label]=mutable
                    if point is None:row['status']='zero_decoder_state_rejected'
                    else:
                        left,selected,zeros,rhs=point;lower.RHS=rhs
                        ceiling=np.full(len(rhs),gp.GRB.INFINITY);ceiling[zeros]=0;upper.RHS=ceiling
                        model.Params.TimeLimit=max(.01,min(2.,deadline-time.monotonic()));model.optimize()
                        report['LPs']+=1;row['numeric_status']=int(model.Status)
                        if model.SolCount:
                            case=grammar['case'](f,left,selected);values=q.X.copy()
                            if not mutable:
                                known=known_small_source(residual_radix_case(case['r'],
                                    tuple(v//64 for v in case['left'][case['p']+3:])))
                                if known is not None and not np.any(f['matrix'][zeros]@np.asarray(known)):
                                    case['known_coefficients']=known
                            cone=LazyCone(case,env,report);cone.add(f['words'])
                            try:certificate=recover(case,cone,selected,values,min(deadline,time.monotonic()+12))
                            finally:cone.model.dispose()
                            if certificate is not None:
                                integer,child_audit=certificate
                                child_audit.update(all_old_parent_meanings_released=False,
                                    retained_parent_states=f['retained'])
                                child_audit[label]=mutable
                                leaf=embed(case,integer,child_audit)
                                leaf.update(construction_type=grammar['construction'],
                                    parent_r=parent_r,parent_lift_mask=mask,
                                    no_old_parent_meanings_prescribed=False)
                                leaf[label]=mutable
                                report['certificates'].append(leaf);row.update(status='verified_sat',metrics=leaf['metrics'])
                            else:row['status']='integer_recovery_unknown'
                        else:row['status']='numeric_infeasible_sum_chart' if model.Status==gp.GRB.INFEASIBLE else 'unknown'
                    row['seconds']=time.monotonic()-begin;report['trace'].append(row)
                    if mask%32==0 or row['status']=='verified_sat':atomic_json(output,report)
    report.update(status='complete' if report['tested']==report['candidate_count'] else 'partial',
        seconds=time.monotonic()-started,outcomes=dict(Counter(r['status'] for r in report['trace'])),
        scope=grammar['scope'])
    atomic_json(output,report)
    print(dict(status=report['status'],parent_r=parent_r,tested=report['tested'],outcomes=report['outcomes'],seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--parent-r',type=int,default=10)
    parser.add_argument('--mode',choices=('control','single_pair','nested_equal'),default='single_pair')
    parser.add_argument('--seconds',type=float,default=120);args=parser.parse_args()
    run(args.output,args.parent_r,args.mode,args.seconds)
