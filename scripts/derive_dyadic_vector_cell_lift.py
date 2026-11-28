"""Solver-free affine carry recognition using verified 3-input/2-output cells.

The outputs contribute their XOR through two equal high radix weights; no
XOR gadget or hidden auxiliary is added. The existing finite unbounded cell
census realizes254of256 XOR-output tables. Its two missing tables are affine
parity/XNOR and need no nonlinear state in the radix quotient. Failure of
three-coordinate recognition only rules out this inherited-zero-chart cell
architecture, not general QUBO or radix feasibility.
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
from sat_qubo.relation_cell_catalog import unbounded_vector_relation_cells
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,restrict_coefficients,verify_shared_leaf
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.probe_dyadic_joint_orbit_lift import geometry,certificate
from scripts.polish_streaming_fixed_leaf import atomic_json


def xor_table(code):
    return sum((((code>>(2*i))^(code>>(2*i+1)))&1)<<i for i in range(8))


def xor_library():
    cells=unbounded_vector_relation_cells();best={}
    for cell in cells:
        h=xor_table(cell.code)
        outputs=cell.output_words
        states=sum(len({(w>>bit)&1 for w in outputs})>1 for bit in (0,1))
        rank=(states,cell.coefficient_bound,cell.nnz,cell.l1_norm,cell.code)
        if h not in best or rank<best[h][0]:best[h]=rank,cell
    if set(range(256))-set(best)!={105,150}:
        raise AssertionError('finite XOR-output universality census changed')
    return {h:item[1] for h,item in best.items()}


def cell_polynomial(g,cell,inputs):
    c,linear,pairs=_zero_auxiliary_terms(g['parent']['coefficients'],g['old'])
    linear=list(linear)+[0]*g['states'];pairs=dict(pairs)
    folded=cell.identified_qubo((*inputs,g['old'],g['old']+1))
    active=folded['distinct_variables'];c+=folded['constant']
    for i,v in enumerate(folded['linear']):linear[active[i]]+=v
    for a,b,v in folded['quadratic']:
        edge=tuple(sorted((active[a],active[b])));pairs[edge]=pairs.get(edge,0)+v
    return tuple(_zero_auxiliary_vector(c,linear,pairs))


def remove_constant_zero_ports(leaf):
    """Fix only ports constant on ALL exact zeros; retain every unit witness."""
    removed=[];before=leaf['variables'];positions=list(range(before))
    old=leaf.get('parent_physical_variables',before)
    state_ports=set(range(old,old+leaf.get('correction_state_bits',0)))
    while True:
        audit=verify_shared_leaf(leaf);n=leaf['variables'];zeros=audit['all_zero_words']
        fixed=next(((i,(zeros[0]>>i)&1) for i in range(n)
                    if all(((w>>i)&1)==((zeros[0]>>i)&1) for w in zeros)),None)
        if fixed is None:break
        index,value=fixed
        aliases=tuple((None,value,0) if i==index else (i-(i>index),0,1) for i in range(n))
        updated=dict(leaf);updated['coefficients']=restrict_coefficients(leaf['coefficients'],aliases,n-1)
        for side in ('left','right'):
            weights=leaf[side+'_weights'];updated[side+'_offset']=(leaf[side+'_offset']+value*weights[index])%leaf['modulus']
            updated[side+'_weights']=tuple(w for i,w in enumerate(weights) if i!=index)
        updated['variables']=n-1;updated['verification']=verify_shared_leaf(updated)
        if updated['verification']['unit_pairs']!=audit['unit_pairs']:raise AssertionError('lost unit coverage')
        removed.append(dict(physical_index_at_removal=index,fixed_value=value))
        positions.pop(index)
        leaf=updated
    leaf['exact_constant_zero_ports_removed']=removed
    leaf['physical_variables_before_constant_binding']=before
    leaf['correction_state_bits_before_constant_binding']=len(state_ports)
    leaf['correction_state_bits']=len(state_ports.intersection(positions))
    leaf['old_lift_chart_metadata_is_before_constant_binding']=bool(removed)
    leaf['metrics']=metrics(leaf)
    return leaf


def derive(parent,output,seconds=75,fanin=3):
    if not 1<=seconds<=90:raise ValueError('finite solver-free scan required')
    if fanin not in (3,4,5,6):raise ValueError('three-cell or four-to-six-coordinate recognition only')
    started=time.monotonic();g=geometry(parent,2);library=xor_library() if fanin==3 else None
    zeros=np.asarray(g['parent_audit']['all_zero_words'],dtype=np.uint64)
    semantic_words=g['words'][::4]
    locations=np.searchsorted(semantic_words,zeros)
    if not np.array_equal(semantic_words[locations],zeros):raise AssertionError('old zeros excluded from semantic domain')
    phase_matrix=g['phase_matrix'][locations]
    affine=tuple(_column(phase_matrix[:,i]) for i in range(g['old']+1))
    carry=_column(g['carry'][locations]);base=BinarySpan(affine)
    remainder,mask=base.reduce(carry);best=None;windows=0;recognized=[]
    if remainder==0:
        short=geometry(parent,0);phase=tuple((mask>>i)&1 for i in range(g['old']+1))
        best=certificate(short,phase,tuple(parent['coefficients']))
    else:
        for inputs in itertools.combinations(range(g['old']),fanin):
            if time.monotonic()-started>=seconds:break
            windows+=1
            table=sum((1<<i)*phase_matrix[:,index+1] for i,index in enumerate(inputs))
            minterms=tuple(_column(table==i) for i in range(1<<fanin))
            span=BinarySpan((*affine,*minterms));remaining,provenance=span.reduce(carry)
            if remaining:continue
            h=(provenance>>(g['old']+1))&((1<<(1<<fanin))-1)
            phase=tuple((provenance>>i)&1 for i in range(g['old']+1))
            if fanin>3:
                recognized.append(dict(inputs=inputs,xor_truth_table=h,affine_phase=phase,
                                       reachable_input_patterns=sorted(set(map(int,table))),
                                       coefficient_polynomial_constructed=False))
                continue
            if h not in library:raise AssertionError('affine parity should already be eliminated')
            cell=library[h];q=cell_polynomial(g,cell,inputs)
            record=dict(inputs=inputs,xor_truth_table=h,vector_cell_code=cell.code,
                        affine_phase=phase,coefficient_score=(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q))))
            recognized.append(record)
            # No solver and no numerical fit: a sum of exact nonnegative
            # parent/cell polynomials. Full independent audit remains the gate.
            candidate=remove_constant_zero_ports(certificate(g,phase,q))
            candidate.update(construction='solver_free_three_coordinate_two_output_carry_cell',
                             carry_cell=record,old_parent_complete_zero_chart_retained=True,
                             uniform_linear_recurrence_proved=False)
            rank=lambda leaf:(leaf['variables'],metrics(leaf)['maxQ'],metrics(leaf)['nnz'],metrics(leaf)['L1'])
            if best is None or rank(candidate)<rank(best):best=candidate
    report=dict(format='cryptoqubo.dyadic-vector-cell-lift.v1',
        status=('verified_finite_lift' if best else 'recognized_coordinate_carry' if recognized
                else 'no_coordinate_recognition'),
        input_window_width=fanin,
        parent_modulus=parent['modulus'],modulus=2*parent['modulus'],
        inherited_parent_zero_words=len(zeros),candidate_input_windows=windows,
        completed_all_windows=windows==len(list(itertools.combinations(range(g['old']),fanin))) if remainder else True,
        recognized_windows=recognized,xor_output_truth_tables=len(library) if library else None,
        missing_xor_tables_affine=(105,150),solver_invoked=False,
        global_infeasibility_proved=False,uniform_recurrence_proved=False,
        scope=f'{fanin} existing physical coordinates; exact inherited parent zero chart; all affine high-bit lifts',
        public_catalog_mutated=False,seconds=time.monotonic()-started)
    if best:report['best_certificate']=best
    atomic_json(output,report)
    print(dict(status=report['status'],modulus=report['modulus'],windows=windows,
               recognized=len(recognized),variables=best['variables'] if best else None,
               metrics=metrics(best) if best else None,seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--parent',type=int,default=1024)
    p.add_argument('--fanin',type=int,choices=(3,4,5,6),default=3,
                   help='Four-to-six-coordinate modes only recognize signatures, not cell formulas')
    p.add_argument('--seconds',type=float,default=75);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();derive(compile_shared_inverse_leaf(a.parent),a.output,a.seconds,a.fanin)
