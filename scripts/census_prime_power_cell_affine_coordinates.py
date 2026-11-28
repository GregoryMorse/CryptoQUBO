#!/usr/bin/env python3
"""Exact collective affine-coordinate census of the verified twelve-port cells.

This is an ALL-source-zero-chart diagnostic, not a census of all modular
transversals. It tests dependencies before attempting coefficient synthesis.
Independent Boolean assignments on thirteen spanning rows enumerate every
integer-affine Boolean coordinate without imposing a coefficient bound.
"""
from __future__ import annotations

import argparse
import itertools
import math
from pathlib import Path
import sys
import time

import numpy as np
from sympy import Matrix

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.affine_boolean_chart import integer_affine_boolean_forms
from sat_qubo.ternary_radix_qubo import (
    TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER,
    TERNARY243_RECHARTED_CORRECTION_CELL,TERNARY243_RECHARTED_CORRECTION_DECODER,
)
from scripts.compile_ternary243_merged_leaf import verify_full_cell,compile_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


def affine_state_changes(forms,decoder,input_ports=7,modulus=9):
    """State-pivot maps with an exact modular linear decoder, no hidden states."""
    width=len(decoder)-1;result=[];seen=set()
    for form in forms:
        constant,*coefficients=form
        for node in range(input_ports,width):
            pivot=coefficients[node]
            if not pivot:continue
            if pivot<0:
                adjusted=tuple(-a for a in coefficients);offset=1-constant;pivot=-pivot
            else:adjusted=tuple(coefficients);offset=constant
            if not any(a for i,a in enumerate(adjusted) if i!=node):continue
            key=(node,offset,adjusted)
            if key in seen:continue
            seen.add(key)
            weight=decoder[node+1]
            if math.gcd(pivot,modulus)==1:
                factor=weight*pow(pivot,-1,modulus)%modulus
                method='unit modular pivot'
            elif weight%pivot==0:
                factor=weight//pivot
                method='literal integer division of decoder weight'
            else:continue
            changed=[(decoder[0]-factor*offset)%modulus]
            changed.extend((factor if i==node else decoder[i+1]-factor*adjusted[i])%modulus
                           for i in range(width))
            if any(changed[i+1]==0 for i in range(input_ports,width)):continue
            result.append(dict(node=node,constant=offset,coefficients=adjusted,pivot=pivot,
                decoder_coefficients=changed,decoder_method=method,
                changes_number_of_variables=False))
    return sorted(result,key=lambda r:(r['pivot'],r['node'],r['constant'],r['coefficients']))


def census(output):
    began=time.monotonic();rows=[]
    for name,q,decoder in (
        ('merged',TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER),
        ('recharted',TERNARY243_RECHARTED_CORRECTION_CELL,TERNARY243_RECHARTED_CORRECTION_DECODER)):
        audit,_=verify_full_cell(q,decoder);leaf=compile_leaf(q,decoder)
        words=np.asarray(audit['raw_zero_words'],dtype=np.uint64)
        bits=((words[:,None]>>np.arange(12,dtype=np.uint64))&1).astype(np.int64)
        labels=[(int(v[0]),int(v[1]+v[2]-1),int(v[3]+v[4]-1),int(v[5]+v[6]-1)) for v in bits]
        groups={label:[i for i,value in enumerate(labels) if value==label] for label in sorted(set(labels))}
        mandatory=[indices[0] for indices in groups.values() if len(indices)==1]
        augmented=Matrix(np.column_stack((np.ones(len(bits),dtype=np.int64),bits)).tolist())
        identities=augmented.nullspace()
        row=dict(name=name,source_coefficients=q,source_decoder=decoder,
            source_verification=audit,source_leaf_variables=leaf['variables'],
            exact_affine_rank=augmented.rank(),state_ports=list(range(7,12)),
            exact_affine_identities=[[str(v) for v in identity] for identity in identities])
        if not identities:
            forms,proof=integer_affine_boolean_forms(bits,maximum_width=12)
            changes=affine_state_changes(forms,decoder)
            row.update(interpolation_proof=proof,integer_affine_boolean_forms=forms,
                decoder_compatible_state_changes=changes,
                unit_pivot_changes=sum(r['pivot']==1 for r in changes),
                nonunit_pivot_changes=sum(r['pivot']!=1 for r in changes),
                pivot_alphabet=sorted({r['pivot'] for r in changes}),
                exact_affine_state_elimination_possible_on_full_source_chart=False)
            for change in changes:
                values=change['constant']+bits@np.asarray(change['coefficients'])
                if not np.all((values==0)|(values==1)):raise AssertionError('non-Boolean coordinate')
                mapped=bits.copy();mapped[:,change['node']]=values
                old=(decoder[0]+bits@np.asarray(decoder[1:]))%9
                new=(change['decoder_coefficients'][0]+mapped@np.asarray(change['decoder_coefficients'][1:]))%9
                if not np.array_equal(old,new):raise AssertionError('decoder mismatch')
                if len(np.unique(mapped,axis=0))!=len(bits):raise AssertionError('noninjective chart')
        mandatory_rank=Matrix(np.column_stack((np.ones(len(mandatory),dtype=np.int64),bits[mandatory])).tolist()).rank()
        row.update(semantic_source_groups=list(groups.values()),mandatory_source_rows=mandatory,
                   mandatory_chart_affine_rank=mandatory_rank)
        if mandatory_rank==13:
            any_forms,any_proof=integer_affine_boolean_forms(bits[mandatory],maximum_width=12)
            row.update(mandatory_integer_affine_boolean_forms=any_forms,mandatory_interpolation_proof=any_proof,
                mandatory_coordinate_warning='Boolean on mandatory unique representatives; joint alias compatibility still required')
        else:
            row['requires_affine_identity_elimination_lane']=True
        rows.append(row)
    report=dict(format='cryptoqubo.prime-power-cell-affine-census.v1',status='complete',cells=rows,
        seconds=time.monotonic()-began,coefficient_solver_used=False,public_catalog_mutated=False,
        scope='Complete integer-affine coordinates on these two verified raw-zero charts ONLY',
        all_semantic_transversals_enumerated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args();report=census(args.output)
    print(dict(status=report['status'],seconds=report['seconds'],cells=[
        {k:r.get(k) for k in ('name','exact_affine_rank','unit_pivot_changes','nonunit_pivot_changes','pivot_alphabet')}
        for r in report['cells']]))
