#!/usr/bin/env python3
"""Verified two-output cells in an order-two radix quotient rewrite.

Cell cost counts exposed outputs. No hidden auxiliary is introduced. The
finite search tries cost2 or cost3: a verified 3-input/2-output cell, optionally
one AND/majority output. Affine parity terms reuse existing coordinates.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from compiler.atom_qubo import evaluate_qubo
from scripts.probe_majority_quotient_rewrite import gf2_basis,reduce_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r12_auxfree


def anf(values):
    result=list(values)
    for bit in range(3):
        for word in range(8):
            if word&(1<<bit):
                result[word]^=result[word^(1<<bit)]
    return result


def verified_templates():
    data=json.loads((ROOT/'sat_qubo/data/qubo_zero_aux_vector_cells_unbounded.json').read_text())
    templates={}
    for record in data['records']:
        if record['status']!='sat' or not record.get('verified'):
            continue
        truth=record['output_words_lsb_first']; coefficients=record['coefficient_vector']
        a=anf([v.bit_count()%2 for v in truth])
        nonlinear=sum(a[word]<<i for i,word in enumerate((3,5,6,7)))
        if not nonlinear:
            continue
        value=(max(map(abs,coefficients)),sum(bool(v) for v in coefficients),sum(map(abs,coefficients)))
        if nonlinear in templates and templates[nonlinear][0]<=value:
            continue
        for raw in range(8):
            for outputs in range(4):
                bits=tuple((raw>>i)&1 for i in range(3))+tuple((outputs>>i)&1 for i in range(2))
                energy=evaluate_qubo(coefficients,bits)
                if energy<(0 if outputs==truth[raw] else 1) or (outputs==truth[raw] and energy):
                    raise AssertionError('technology-cell whole32-row integer audit failed')
        templates[nonlinear]=(value,record,a)
    if set(templates)!=set(range(1,16)):
        raise AssertionError('technology catalog does not cover claimed nonlinear parity classes')
    return templates


def probe():
    started=time.monotonic(); templates=verified_templates()
    problem,source=direct_power_two_majority_dag_qubo_r12_auxfree()
    rows=[word for _semantic,word,_aux in source.zero_witnesses]
    cols=[sum(row[index]<<i for i,row in enumerate(rows)) for index in range(24)]
    existing=cols[:20]; full=(1<<len(rows))-1
    pivots=gf2_basis([*existing,full]); target=cols[20]^cols[21]^cols[22]^cols[23]
    remainder,_mask=reduce_column(target,pivots)
    scalar={}
    for size in (2,3):
        for nodes in itertools.combinations(range(20),size):
            values=[existing[i] for i in nodes]
            column=values[0]&values[1] if size==2 else (
                (values[0]&values[1])|(values[0]&values[2])|(values[1]&values[2]))
            key,_=reduce_column(column,pivots)
            if key:
                scalar.setdefault(key,(nodes,column))
    vector={}
    winner=None
    for nodes in itertools.combinations(range(20),3):
        a,b,c=(existing[i] for i in nodes)
        for nonlinear,(_value,record,formula) in templates.items():
            column=(full if formula[0] else 0)
            signals=(full,a,b,a&b,c,a&c,b&c,a&b&c)
            for word in range(1,8):
                if formula[word]:
                    column^=signals[word]
            key,_mask=reduce_column(column,pivots)
            if key:
                vector.setdefault(key,(nodes,record,column))
    if remainder in vector:
        winner=(vector[remainder],None)
    else:
        for key,cell in vector.items():
            if remainder^key in scalar:
                winner=(cell,scalar[remainder^key]); break
    report=dict(format='cryptoqubo.vector-order-two-quotient-rewrite.v1',modulus=4096,target=1,
        maximum_new_output_cost=3,old_terminal_output_cost=4,
        verified_vector_parity_nonlinear_classes=len(templates),
        vector_quotient_classes=len(vector),scalar_quotient_classes=len(scalar),
        local_cell_integer_audit_rows=32,source_semantic_rows=2048,
        scope='fixed r12 chart; one verified vector cell plus optional AND/majority, modulo20 existing coordinates',
        uniform_recurrence_proved=False,optimality_claimed=False)
    if winner is None:
        report['status']='no_rewrite_in_stated_vector_family'
    else:
        (nodes,record,column),single=winner
        total=target^column
        if single:
            total^=single[1]
        remaining,mask=reduce_column(total,pivots)
        if remaining:
            raise AssertionError('nonzero quotient after vector rewrite')
        outputs=2+int(single is not None)
        left=tuple((problem.left_basis[i]+2048*((mask>>i)&1))%4096 for i in range(20))+(2048,)*outputs
        offset=(1+2048*((mask>>20)&1))%4096
        newzeros=[]; semantics=set()
        for row in rows:
            input_word=sum(row[i]<<j for j,i in enumerate(nodes))
            code=record['output_words_lsb_first'][input_word]
            bits=(code&1,(code>>1)&1)
            if single:
                bits+= (int(sum(row[i] for i in single[0])>=2),)
            word=(*row[:20],*bits,*row[24:])
            x=(offset+sum(w*b for w,b in zip(left,word[:len(left)])))%4096
            y=(1+sum(w*b for w,b in zip(problem.right_basis,word[len(left):])))%4096
            if x*y%4096!=1:
                raise AssertionError('vector rewrite lost an inverse semantic')
            semantics.add((x,y)); newzeros.append(word)
        if semantics!={(a,pow(a,-1,4096)) for a in range(1,4096,2)}:
            raise AssertionError('vector chart incomplete')
        report.update(status='exact_decoder_rewrite',left_basis=left,left_offset=offset,
            right_basis=problem.right_basis,right_offset=1,new_affine_variables=31+outputs,
            vector_cell_inputs=nodes,vector_cell=record,
            scalar_cell_inputs=None if single is None else single[0],
            existing_parity_weight_adjustment_mask=mask,
            selected_words=[sum(bit<<i for i,bit in enumerate(row)) for row in newzeros],
            all_unit_semantics_verified=True,coefficient_polynomial_constructed=False)
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args(); atomic_json(args.output,probe())


if __name__=='__main__':
    main()
