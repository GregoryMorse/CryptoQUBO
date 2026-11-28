"""Compare every two-cell carry decomposition on an inherited physical chart.

Reuse the exact GF(2) quotient algorithm and AND2/Maj3 technology, but retain
all physical cell realizations rather than one representative per coset. The
old nonlinear coordinates are free context. Every candidate has a globally
nonnegative parent+two-cell polynomial. Exhaustive complement-gauge scoring
comes BEFORE selection, followed by an independent full-cube integer audit.
This finite engineering search does not establish a uniform recurrence.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
import itertools
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,Signal,_column
from scripts.probe_dyadic_joint_orbit_lift import geometry,certificate
from scripts.probe_dyadic_one_state_chart_lift import embed_parent
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,restrict_coefficients,verify_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def physical_gate_alphabet(columns,rows):
    """Keep different physical realizations even if equal on the care chart."""
    mask=(1 << rows)-1
    for size,kind in ((2,'and'),(3,'majority')):
        for indices in itertools.combinations(range(len(columns)),size):
            # Maj(all literals complemented) is its output complement, which
            # the affine constant phase and output gauge already cover.
            phases=(itertools.product((0,1),repeat=2) if size==2 else
                    ((0,*tail) for tail in itertools.product((0,1),repeat=2)))
            for phase in phases:
                values=[columns[i] ^ (mask if p else 0) for i,p in zip(indices,phase)]
                value=values[0]&values[1] if size==2 else (
                    (values[0]&values[1])|(values[0]&values[2])|(values[1]&values[2]))
                yield Signal(f'{kind}{indices}/{phase}',value,0,kind,indices,tuple(phase))


def gate_polynomial(g,gate,output):
    inputs=len(gate.inputs);width=inputs+1
    linear=[0]*inputs+[3]
    pairs={(i,width-1):-2 for i in range(inputs)}
    pairs.update({(i,j):1 for i in range(inputs) for j in range(i+1,inputs)})
    local=tuple(_zero_auxiliary_vector(0,linear,pairs))
    aliases=tuple((i,p,1-2*p) for i,p in zip(gate.inputs,gate.phases))+((output,0,1),)
    return restrict_coefficients(local,aliases,g['core'])


def best_core_gauge(q,width):
    """Score every complement gauge without materializing a feature matrix."""
    if width>14:raise ValueError('bounded14-bit gauge oracle required')
    words=np.arange(1 << width,dtype=np.uint64)
    bits=((words[:,None]>>np.arange(width,dtype=np.uint64))&1).astype(np.int64)
    c,linear,pairs=_zero_auxiliary_terms(q,width)
    matrix=np.zeros((width,width),dtype=np.int64)
    for (i,j),v in pairs.items():matrix[i,j]=matrix[j,i]=v
    transformed_linear=(1-2*bits)*(np.asarray(linear)+bits@matrix)
    energy=np.full(len(words),c,dtype=np.int64)+bits@np.asarray(linear)
    for (i,j),v in pairs.items():energy+=v*bits[:,i]*bits[:,j]
    fixed_pair_max=max(map(abs,pairs.values()),default=0)
    radius=np.maximum(np.max(np.abs(transformed_linear),axis=1),np.maximum(np.abs(energy),fixed_pair_max))
    pair_nnz=sum(v!=0 for v in pairs.values());pair_l1=sum(map(abs,pairs.values()))
    nnz=pair_nnz+np.count_nonzero(transformed_linear,axis=1)+(energy!=0)
    l1=pair_l1+np.abs(transformed_linear).sum(axis=1)+np.abs(energy)
    index=int(np.lexsort((words,l1,nnz,radius))[0])
    return int(words[index]),(int(radius[index]),int(nnz[index]),int(l1[index]))


def apply_core_gauge(leaf,mask):
    n=leaf['variables'];bits=tuple((mask>>i)&1 for i in range(n))
    result=dict(leaf)
    result['coefficients']=restrict_coefficients(leaf['coefficients'],tuple((i,b,1-2*b) for i,b in enumerate(bits)),n)
    for side in ('left','right'):
        weights=leaf[side+'_weights']
        result[side+'_offset']=(leaf[side+'_offset']+sum(w*b for w,b in zip(weights,bits)))%leaf['modulus']
        result[side+'_weights']=tuple(((1-2*b)*w)%leaf['modulus'] for w,b in zip(weights,bits))
    result['selected_complement_gauge_word']=mask
    result['pre_gauge_construction_metadata_retained']=True
    result['verification']=verify_shared_leaf(result);result['metrics']=metrics(result)
    return result


def run(parent,output,seconds=65,portfolio_output=None):
    if not 1 <= seconds <= 120:raise ValueError('finite scan budget required')
    started=time.monotonic();g=geometry(parent,2)
    if g['core']>14:raise ValueError('bounded14-bit core required')
    zeros=np.asarray(g['parent_audit']['all_zero_words'],dtype=np.uint64)
    locations=np.searchsorted(g['words'][::4],zeros)
    if not np.array_equal(g['words'][::4][locations],zeros):raise AssertionError('old zeros missing')
    affine=g['phase_matrix'][locations]
    columns=tuple(_column(affine[:,i]) for i in range(g['old']+1))
    carry=_column(g['carry'][locations]);span=BinarySpan(columns);target=span.reduce(carry)[0]
    bank={};alphabet_count=0
    for gate in physical_gate_alphabet(columns[1:],len(zeros)):
        alphabet_count+=1;rem=span.reduce(gate.column)[0]
        if rem:bank.setdefault(rem,[]).append(gate)
    source=embed_parent(g);best=None;tested=0;complete=True;rank_counts={};portfolio=[]
    for rem,firsts in bank.items():
        other=target^rem
        if rem>=other or other not in bank:continue
        for first,second in itertools.product(firsts,bank[other]):
            if time.monotonic()-started >= seconds:
                complete=False;break
            remaining,mask=span.reduce(carry^first.column^second.column)
            if remaining:raise AssertionError('bad quotient pair')
            phase=tuple((mask>>i)&1 for i in range(g['old']+1))
            q=tuple(int(a)+int(b)+int(c) for a,b,c in zip(source,
                gate_polynomial(g,first,g['old']),gate_polynomial(g,second,g['old']+1)))
            gauge,score=best_core_gauge(q,g['core']);tested+=1
            rank_counts[str(score[0])]=rank_counts.get(str(score[0]),0)+1
            if best is None or score<best[0]:best=(score,q,phase,gauge,(first,second))
            if portfolio_output is not None:
                leaf=certificate(g,phase,q)
                leaf.update(construction='exact_contextual_two_gate_parent_lift',
                    two_gate_cells=[asdict(first),asdict(second)],
                    old_parent_complete_zero_chart_retained=True,uniform_linear_recurrence_proved=False)
                leaf=apply_core_gauge(leaf,gauge)
                if tuple(metrics(leaf)[k] for k in ('maxQ','nnz','L1'))!=score:
                    raise AssertionError('portfolio gauge score disagrees with independent audit')
                descriptor=tuple(leaf[k] if not k.endswith('weights') and k!='coefficients' else tuple(leaf[k])
                    for k in ('modulus','target','variables','left_offset','left_weights','right_offset','right_weights','coefficients'))
                identifier=hashlib.sha256(json.dumps(descriptor,separators=(',',':')).encode()).hexdigest()[:20]
                portfolio.append(dict(id=identifier,score=score,certificate=leaf))
        if not complete:break
    report=dict(format='cryptoqubo.contextual-two-gate-lift.v1',
        status='verified_finite_lift' if best else 'no_two_gate_decomposition',
        parent_modulus=parent['modulus'],modulus=2*parent['modulus'],
        physical_variables=g['core']+1,states=2,auxiliary_bits=0,
        inherited_zero_words=len(zeros),physical_gate_realizations=alphabet_count,
        nonzero_gate_cosets=len(bank),pair_realizations_scored=tested,
        all_matching_pairs_scored=complete,gauged_maxQ_counts=rank_counts,
        solver_invoked=False,existing_nonlinear_states_are_free_context=True,
        quotient_algorithm_reused_not_a_new_synthesis_algorithm=True,
        scope='AND2/Maj3 direct physical cells; complete inherited old zero chart; all complement gauges',
        uniform_linear_recurrence_proved=False,global_infeasibility_proved=False,
        public_catalog_mutated=False)
    if best:
        score,q,phase,gauge,gates=best
        leaf=certificate(g,phase,q)
        leaf.update(construction='exact_contextual_two_gate_parent_lift',
            two_gate_cells=[asdict(cell) for cell in gates],
            old_parent_complete_zero_chart_retained=True,uniform_linear_recurrence_proved=False)
        leaf=apply_core_gauge(leaf,gauge)
        if tuple(metrics(leaf)[k] for k in ('maxQ','nnz','L1'))!=score:raise AssertionError('gauge score disagrees with actual audit')
        report['best_certificate']=leaf
    report['seconds']=time.monotonic()-started
    atomic_json(output,report)
    if portfolio_output is not None:
        atomic_json(portfolio_output,dict(format='cryptoqubo.contextual-parent-portfolio.v1',
            modulus=2*parent['modulus'],parent_modulus=parent['modulus'],
            physical_variables=g['core']+1,all_matching_pairs_scored=complete,
            raw_realizations=len(portfolio),entries=portfolio,
            every_certificate_full_cube_integer_verified=True,
            public_catalog_mutated=False,global_minimality_proved=False,
            scope='all physical two-cell realizations from this fixed parent and AND2/Maj3 alphabet; not all radices'))
    print({k:report[k] for k in ('status','modulus','physical_variables','pair_realizations_scored','gauged_maxQ_counts','seconds')},flush=True)
    return report


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--parent',type=int,default=256);p.add_argument('--seconds',type=float,default=65)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--portfolio-output',type=Path)
    a=p.parse_args();run(compile_shared_inverse_leaf(a.parent),a.output,a.seconds,a.portfolio_output)
