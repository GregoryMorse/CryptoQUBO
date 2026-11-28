#!/usr/bin/env python3
"""Collective order-two state rewriting modulo existing Boolean coordinates.

Equal half-modulus weights depend only on parity. Search one, two or three
new AND/majority cells, modulo the GF2 span of ALREADY exposed raw/low-state
coordinates. Those span terms are absorbed by changing radix weights, not
by adding gates or physical bits. Every identity is audited on all inputs.
This is a finite chart rewrite, never an all-width theorem.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r12_auxfree


def gf2_basis(columns):
    pivots={}
    for index,column in enumerate(columns):
        remainder=column; combination=1<<index
        while remainder:
            leading=remainder.bit_length()-1
            if leading not in pivots:
                pivots[leading]=(remainder,combination); break
            old,mask=pivots[leading]
            remainder^=old; combination^=mask
    return pivots


def reduce_column(column,pivots):
    remainder=column; combination=0
    for leading,(old,mask) in sorted(pivots.items(),reverse=True):
        if (remainder>>leading)&1:
            remainder^=old; combination^=mask
    return remainder,combination


def probe():
    started=time.monotonic()
    problem,source=direct_power_two_majority_dag_qubo_r12_auxfree()
    rows=[word for _semantic,word,_aux in source.zero_witnesses]
    columns=[sum(row[index]<<i for i,row in enumerate(rows)) for index in range(24)]
    existing=columns[:20] # eleven raw inputs, nine retained low states
    full=(1<<len(rows))-1
    pivots=gf2_basis([*existing,full])
    target=columns[20]^columns[21]^columns[22]^columns[23]
    remainder,_mask=reduce_column(target,pivots)
    # Input/output complements of a majority differ only by affine terms
    # in its input columns. They have the SAME quotient class, so no8-fold
    # redundant NPN enumeration is required here.
    dictionary={}
    for nodes in itertools.combinations(range(20),2):
        a,b=(existing[i] for i in nodes)
        column=a&b
        key,_mask=reduce_column(column,pivots)
        if key:
            dictionary.setdefault(key,(nodes,column))
    for nodes in itertools.combinations(range(20),3):
        a,b,c=(existing[i] for i in nodes)
        column=(a&b)|(a&c)|(b&c)
        key,_mask=reduce_column(column,pivots)
        if key:
            dictionary.setdefault(key,(nodes,column))
    winner=None
    if remainder==0:
        winner=()
    elif remainder in dictionary:
        winner=(dictionary[remainder],)
    else:
        keys=list(dictionary)
        for key in keys:
            other=remainder^key
            if other in dictionary:
                winner=(dictionary[key],dictionary[other]); break
        if winner is None:
            for first_index,first in enumerate(keys):
                for second in keys[first_index+1:]:
                    third=remainder^first^second
                    if third in dictionary:
                        winner=(dictionary[first],dictionary[second],dictionary[third]); break
                if winner is not None:
                    break
    report=dict(format='cryptoqubo.collective-majority-quotient-rewrite.v1',
        modulus=4096,target=1,source_affine_variables=35,
        existing_coordinates=len(existing),existing_GF2_rank=len(pivots),
        candidate_cell_quotient_classes=len(dictionary),
        all_input_rows_audited=len(rows),maximum_new_cells=3,
        original_terminal_states=4,structural_solver_used=False,
        uniform_recurrence_proved=False,optimality_claimed=False,
        scope='one fixed source chart, AND/majority cells on its20 retained coordinates plus their affine GF2 span')
    if winner is None:
        report['status']='no_rewrite_in_stated_cell_family'
    else:
        combined=target
        for _nodes,column in winner:
            combined^=column
        zero,mask=reduce_column(combined,pivots)
        if zero:
            raise AssertionError('quotient rewrite has nonzero residual')
        reconstructed=0
        for i,column in enumerate([*existing,full]):
            if (mask>>i)&1:
                reconstructed^=column
        if reconstructed != combined:
            raise AssertionError('whole truth-column identity failed')
        old_left=problem.left_basis
        left=tuple((old_left[i]+2048*((mask>>i)&1))%4096 for i in range(20))+(2048,)*len(winner)
        offset=(1+2048*((mask>>20)&1))%4096
        semantics=set()
        for row in rows:
            states=tuple(int(sum(row[i] for i in nodes)>=2) for nodes,_column in winner)
            x=(offset+sum(weight*bit for weight,bit in zip(left,(*row[:20],*states))))%4096
            y=(1+sum(weight*bit for weight,bit in zip(problem.right_basis,row[24:])))%4096
            if x*y%4096!=1:
                raise AssertionError('rewritten radix identity failed')
            semantics.add((x,y))
        if semantics!={(a,pow(a,-1,4096)) for a in range(1,4096,2)}:
            raise AssertionError('rewritten chart lost a unit pair')
        report.update(status='exact_decoder_rewrite',left_offset=offset,right_offset=1,
            left_basis=left,right_basis=problem.right_basis,
            replacement_cells=[dict(kind='and' if len(nodes)==2 else 'majority',inputs=nodes)
                               for nodes,_column in winner],
            existing_parity_weight_adjustment_mask=mask,
            new_affine_variables=31+len(winner),
            all_unit_semantics_verified=True,
            coefficient_polynomial_constructed=False,
            new_program_acyclic=True)
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    atomic_json(args.output,probe())


if __name__=='__main__':
    main()
