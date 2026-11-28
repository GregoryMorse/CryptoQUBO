#!/usr/bin/env python3
"""Reuse existing vector-cell companions before charging a new output bit.

If one output of a verified two-output cell already equals an exposed state,
the entire nonnegative cell can use that state as a port. Only the other
output is new. This differs from introducing and then deleting a witness:
the complete old chart must already satisfy the companion identity.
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


def technology():
    records=json.loads((ROOT/'sat_qubo/data/qubo_zero_aux_vector_cells_unbounded.json').read_text())['records']
    mapping={}
    for record in records:
        if record['status']!='sat' or not record.get('verified'):
            continue
        truth=record['output_words_lsb_first']; q=record['coefficient_vector']
        for raw in range(8):
            for outputs in range(4):
                bits=tuple((raw>>i)&1 for i in range(3))+tuple((outputs>>i)&1 for i in range(2))
                energy=evaluate_qubo(q,bits)
                if energy<(0 if outputs==truth[raw] else 1) or (outputs==truth[raw] and energy):
                    raise AssertionError('vector-cell integer audit failed')
        for permutation in itertools.permutations(range(3)):
            truth_codes=[0,0]
            for word in range(8):
                original=sum(((word>>permutation[i])&1)<<i for i in range(3))
                for output in range(2):
                    truth_codes[output]|=((truth[original]>>output)&1)<<word
            for reused in (0,1):
                item=dict(record=record,input_permutation=permutation,reused_output=reused,
                    new_truth_code=truth_codes[1-reused])
                key=(truth_codes[reused],truth_codes[1-reused])
                value=max(map(abs,q)),sum(bool(v) for v in q),sum(map(abs,q))
                if key not in mapping or value<mapping[key][0]:
                    mapping[key]=(value,item)
    by_companion={}
    for (companion,new),(_value,item) in mapping.items():
        by_companion.setdefault(companion,[]).append(item)
    return by_companion


def truth_columns(a,b,c,full):
    patterns=[]
    for word in range(8):
        pattern=full
        for i,column in enumerate((a,b,c)):
            pattern &= column if (word>>i)&1 else full^column
        patterns.append(pattern)
    columns=[0]*256
    for code in range(1,256):
        bit=(code&-code).bit_length()-1
        columns[code]=columns[code^(1<<bit)]|patterns[bit]
    return columns


def reused_scalar_dictionary(cols,full,pivots):
    """Return exact one-new-output cells, with whole-column companion reuse."""
    cells=technology(); exposed={column:index for index,column in enumerate(cols)}
    dictionary={}
    for size in (2,3):
        for nodes in itertools.combinations(range(20),size):
            a,b=(cols[i] for i in nodes[:2])
            column=a&b if size==2 else (a&b)|(a&cols[nodes[2]])|(b&cols[nodes[2]])
            key,_=reduce_column(column,pivots)
            if key:
                dictionary.setdefault(key,dict(kind='and' if size==2 else 'majority',inputs=nodes,column=column))
    original_classes=len(dictionary); matches=0
    for nodes in itertools.combinations(range(20),3):
        local=truth_columns(*(cols[i] for i in nodes),full)
        for companion,column in enumerate(local):
            if column not in exposed:
                continue
            reused=exposed[column]
            for cell in cells.get(companion,()):
                new=local[cell['new_truth_code']]
                key,_=reduce_column(new,pivots)
                if not key:
                    continue
                matches+=1
                dictionary.setdefault(key,dict(kind='reused_vector_output',
                    inputs=tuple(nodes[i] for i in cell['input_permutation']),
                    reused_coordinate=reused,reused_output=cell['reused_output'],
                    cell=cell['record'],column=new))
    return dictionary,original_classes,matches


def probe():
    started=time.monotonic()
    problem,source=direct_power_two_majority_dag_qubo_r12_auxfree()
    rows=[word for _semantic,word,_aux in source.zero_witnesses]
    original=[sum(row[index]<<i for i,row in enumerate(rows)) for index in range(24)]
    cols=original[:20]; full=(1<<len(rows))-1
    pivots=gf2_basis([*cols,full])
    target=original[20]^original[21]^original[22]^original[23]
    remainder,_mask=reduce_column(target,pivots)
    dictionary,original_classes,matches=reused_scalar_dictionary(cols,full,pivots)
    keys=list(dictionary); winner=None
    if remainder in dictionary:
        winner=(dictionary[remainder],)
    else:
        for key in keys:
            if remainder^key in dictionary:
                winner=(dictionary[key],dictionary[remainder^key]); break
        if winner is None:
            for first_index,first in enumerate(keys):
                for second in keys[first_index+1:]:
                    if remainder^first^second in dictionary:
                        winner=(dictionary[first],dictionary[second],dictionary[remainder^first^second]); break
                if winner:
                    break
    report=dict(format='cryptoqubo.reused-output-quotient-rewrite.v1',modulus=4096,target=1,
        baseline_quotient_classes=original_classes,total_quotient_classes=len(dictionary),
        matching_reused_companion_cells=matches,maximum_new_outputs=3,
        source_semantic_rows=2048,all_vector_cells_independently_integer_audited=True,
        scope='fixed r12 chart, verified3-input two-output cells with one already-exposed companion, plus AND/majority',
        uniform_recurrence_proved=False,optimality_claimed=False)
    if not winner:
        report['status']='no_rewrite_in_stated_reused_output_family'
    else:
        combined=target
        for cell in winner:
            combined^=cell['column']
        residual,mask=reduce_column(combined,pivots)
        if residual:
            raise AssertionError('reused-output rewrite has nonzero residual')
        left=tuple((problem.left_basis[i]+2048*((mask>>i)&1))%4096 for i in range(20))+(2048,)*len(winner)
        offset=(1+2048*((mask>>20)&1))%4096
        newzeros=[]; covered=set()
        for index,row in enumerate(rows):
            new=tuple((cell['column']>>index)&1 for cell in winner)
            word=(*row[:20],*new,*row[24:])
            x=(offset+sum(w*b for w,b in zip(left,word)))%4096
            y=(1+sum(w*b for w,b in zip(problem.right_basis,word[len(left):])))%4096
            if x*y%4096!=1:
                raise AssertionError('reused-output radix lost a valid inverse')
            covered.add((x,y)); newzeros.append(word)
        if covered!={(a,pow(a,-1,4096)) for a in range(1,4096,2)}:
            raise AssertionError('reused-output chart incomplete')
        report.update(status='exact_decoder_rewrite',left_basis=left,right_basis=problem.right_basis,
            left_offset=offset,right_offset=1,new_affine_variables=31+len(winner),
            replacement_cells=[{key:value for key,value in cell.items() if key!='column'} for cell in winner],
            parity_weight_adjustment_mask=mask,all_unit_semantics_verified=True,
            selected_words=[sum(bit<<i for i,bit in enumerate(row)) for row in newzeros],
            coefficient_polynomial_constructed=False)
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args(); atomic_json(args.output,probe())


if __name__=='__main__':
    main()
