#!/usr/bin/env python3
"""Move a majority's parity into a RAW coordinate, retaining the carry.

If c=Maj(a,b,d) and t=a XOR b XOR d, then a=t-b-d+2c and
c=Maj(NOT t,b,d). Thus both integer residue decoders are rewritten
exactly while a zero-auxiliary signed-majority cell remains available.
Other parent gates touching the changed raw input are released. This is
not the infeasible standalone parity graph: the carry coordinate is retained.
"""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_parent_sum_coordinate_lifts import frame as identity_frame,run
from scripts.search_aggregate_inverse_radix import residual_radix_case,signed_majority_polynomial
from scripts.search_free_parent_semantic_cell import energy_grid,split_geometry
from scripts.polish_streaming_fixed_leaf import features
from sat_qubo.dyadic_terminal_fold_qubo import LEFT,PARENT_GATES


def sets_to_try(parent,mode):
    if mode=='control':return [()]
    if mode!='raw_parity':raise ValueError('raw parity grammar required')
    required=[i for i,w in enumerate(LEFT[11:20]) if w%parent['modulus']]
    return [(column,position) for column,source in enumerate(required)
        if all(i<8 for i in PARENT_GATES[source]) for position in range(3)]


def frame(parent,audit,chart):
    original=identity_frame(parent,audit,())
    if not chart:
        original.update(raw_reconstruction=np.eye(original['baseline']['n'],dtype=np.int64),
                        recoded_raw=original['raw'])
        return original
    column,position=chart;p=original['baseline']['p'];k=parent['s'];n=p+k+1
    required=[i for i,w in enumerate(LEFT[11:20]) if w%parent['modulus']]
    if column not in range(k) or position not in range(3):raise ValueError('existing raw majority cell required')
    source=required[column];inputs=PARENT_GATES[source]
    if any(i>=8 for i in inputs):raise ValueError('only raw-input cells preserve a triangular raw bijection')
    changed=inputs[position];matrix=np.eye(n,dtype=np.int64)
    matrix[changed,:]=0;matrix[changed,changed]=1;matrix[changed,p+column]=2
    for i in inputs:
        if i!=changed:matrix[changed,i]=-1
    domain=np.zeros(n*(n+1)//2+1,dtype=np.int64);retained=[];released=[]
    mapping={i:j for j,i in enumerate(required)}
    for old_source,old_column in mapping.items():
        old_inputs=PARENT_GATES[old_source]
        mapped=tuple(i if i<8 else p+mapping[i-8] for i in old_inputs)
        if old_column==column:
            domain+=np.asarray(signed_majority_polynomial(n,mapped,p+old_column,1<<position))
            retained.append(old_column)
        elif changed in old_inputs:released.append(old_column)
        else:
            domain+=np.asarray(signed_majority_polynomial(n,mapped,p+old_column))
            retained.append(old_column)
    energies=energy_grid(original['baseline'],domain)
    if np.any(energies<0):raise AssertionError('signed-majority domain is not nonnegative')
    rows,codes=np.nonzero(energies==0);words=(rows+(codes<<p)).astype(np.uint64)
    _,a=features(words,n)
    if a.size*8>64*(1<<20):raise ValueError('raw-chart dense active feature matrix exceeds64MiB')
    lookup=np.full(1<<n,-1,dtype=np.int32);lookup[words]=np.arange(len(words))
    raw=original['raw'];parity=sum((raw>>i)&1 for i in inputs)%2
    recoded=(raw&~(1<<changed))|(parity<<changed)
    if len(np.unique(recoded))!=len(raw):raise AssertionError('raw parity substitution is not bijective')
    original.update(raw_reconstruction=matrix,recoded_raw=recoded,
        domain_coefficients=tuple(map(int,domain)),domain_energy=energies,
        retained=tuple(retained),released=tuple(released),words=words,rows=rows,codes=codes,
        matrix=a.astype(float),lookup=lookup,chart=chart)
    return original


def candidate(f,mask):
    parent=f['parent'];base=f['baseline'];p=base['p'];k=parent['s'];m=base['modulus'];T=f['period']
    if mask not in range(1<<k):raise ValueError('lift mask outside parent alphabet')
    units=tuple(w+T*((mask>>i)&1) for i,w in enumerate(parent['radix_units']))+(T,)
    old_left=np.asarray((*base['left'][:p],*(64*w for w in units)),dtype=np.int64)
    old_right=np.asarray((*base['right'][:p],*([0]*(k+1))),dtype=np.int64)
    lc=old_left@f['raw_reconstruction']%m;rc=old_right@f['raw_reconstruction']%m
    if np.any((lc[p:]==0)&(rc[p:]==0)):return None
    delta=(base['labels']-parent['state_bits'][f['old_codes']]@np.asarray(units[:-1]))%(2*T)
    if not np.all((delta==0)|(delta==T)):raise AssertionError('old unit chart did not admit a Boolean high carry')
    old_selection=f['old_codes']+((delta//T)<<k)
    selection=np.empty(len(old_selection),dtype=np.int64);selection[f['recoded_raw']]=old_selection
    words=np.arange(len(selection),dtype=np.uint64)+(selection.astype(np.uint64)<<p)
    zeros=f['lookup'][words]
    if np.any(zeros<0):raise AssertionError('signed parent domain excluded chosen transformed zeros')
    x=(1+base['raw_bits'][f['rows']]@lc[:p]+base['state_bits'][f['codes']]@lc[p:])%m
    y=(1+base['raw_bits'][f['rows']]@rc[:p]+base['state_bits'][f['codes']]@rc[p:])%m
    rhs=(x*y%m!=1).astype(float)
    if np.any(rhs[zeros]):raise AssertionError('rewritten two-decoder chart lost inverse semantics')
    left=tuple(map(int,(*lc[:p],*base['left'][p:p+3],*lc[p:])))
    right=tuple(map(int,(*rc[:p],*base['right'][p:p+3],*rc[p:])))
    return (left,right),selection,zeros,rhs


def semantic_case(f,decoders,selection):
    left,right=decoders;base=f['baseline'];p=base['p'];s=base['s'];m=base['modulus']
    raw=base['raw_bits'];states=base['state_bits']
    x=(1+(raw@np.asarray(left[:p]))[:,None]+(states@np.asarray(left[p+3:]))[None,:])%m
    y=(1+(raw@np.asarray(right[:p]))[:,None]+(states@np.asarray(right[p+3:]))[None,:])%m
    case=split_geometry(p,s,x*y%m==1,selection)
    high_raw=((np.arange(1<<(base['r']-1))[:,None]>>np.arange(base['r']-1))&1).astype(np.int64)
    indices=np.arange(len(high_raw))&((1<<p)-1);selected=states[selection[indices]]
    hx=(1+high_raw@np.asarray(left[:p+3])+selected@np.asarray(left[p+3:]))%m
    hy=(1+high_raw@np.asarray(right[:p+3])+selected@np.asarray(right[p+3:]))%m
    if np.any(hx*hy%m!=1) or not np.array_equal(np.sort(hy),np.arange(1,m,2)):
        raise AssertionError('complete transformed unit coverage failed')
    case.update(r=base['r'],modulus=m,left=left,right=right,left_offset=1,right_offset=1,
        physical_variables=base['physical_variables'],
        legacy_variables=sum(bool(v) for v in left)+sum(bool(v) for v in right)+2,
        coverage=dict(raw_prefixes=1<<p,unit_inverse_pairs=len(high_raw),high_lifts=8,
            every_unit_scalar_identity_checked=True,right_decoder_requires_one_local_parity_majority_chart=bool(f.get('chart'))),
        domain_coefficients=f['domain_coefficients'],domain_energy=f['domain_energy'],
        active_domain=f['domain_energy']==0,soft_memory_gib=1.5,lp_time_slice=1,
        no_old_parent_meanings_prescribed=False)
    return case


GRAMMAR=dict(sets=sets_to_try,frame=frame,candidate=candidate,case=semantic_case,
    format='cryptoqubo.parent-raw-parity-charts.v1',label='raw_parity_chart',
    construction='decoder_exact_raw_parity_signed_majority_lift',
    scope='one raw parity chart retaining its signed-majority output, untouched gates and one high carry; numerical negatives not general UNSAT')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--parent-r',type=int,default=9)
    parser.add_argument('--mode',choices=('control','raw_parity'),default='raw_parity')
    parser.add_argument('--chart',type=int,nargs=2)
    parser.add_argument('--seconds',type=float,default=100);a=parser.parse_args()
    grammar=GRAMMAR
    if a.chart:
        if a.mode=='control':raise ValueError('control cannot select a raw chart')
        chart=tuple(a.chart)
        def selected_chart(parent,mode):
            if chart not in sets_to_try(parent,mode):raise ValueError('raw chart outside verified grammar')
            return [chart]
        grammar=dict(GRAMMAR,sets=selected_chart)
    run(a.output,a.parent_r,a.mode,a.seconds,grammar)
